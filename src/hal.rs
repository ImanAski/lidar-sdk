//! Hardware abstraction layer: the [`FmcwSensor`] trait that real sensor
//! drivers implement, plus [`MockSensor`] (a simulated sensor backed by
//! [`ArraySimulator`]) for development and CI.
//!
//! The same [`DspEngine`](crate::engine::DspEngine) pipeline consumes frames
//! from simulation and hardware alike, so application code written against
//! this module runs unchanged when a real driver is plugged in.

use std::ops::Range;

use crate::arraysim::ArraySimulator;
use crate::config::SensorConfig;
use crate::error::{Result, SdkError};
use crate::frame::{FrameAcquisition, PixelAcquisition};
use crate::sim::{simulate_chirp_pair, Scene, SimOptions};

/// A coherent FMCW sensor: beam steering plus chirp-synchronous acquisition.
///
/// Implementors wrap real hardware (RFSoC + ADC/DAC, evaluation boards, ...).
/// The expected call pattern per pixel is [`FmcwSensor::steer`] followed by
/// [`FmcwSensor::acquire_chirp_pair`] on the same channel; the sensor tracks
/// which pixel each channel currently illuminates.
pub trait FmcwSensor: Send + Sync {
    /// Sensor configuration (chirp, acquisition rate, array geometry).
    fn config(&self) -> &SensorConfig;

    /// Number of parallel acquisition channels (pixel rows read at once).
    fn channel_count(&self) -> usize;

    /// Steers the optical switch tree so that `channel` illuminates pixel
    /// `(row, col)`. Implementations should block until the steer settles
    /// (the paper's thermo-optic switches settle in ~10 us).
    fn steer(&mut self, channel: usize, row: usize, col: usize) -> Result<()>;

    /// Acquires one up + down chirp pair from `channel` into the provided
    /// buffers (each of length >= [`SensorConfig::fft_size`]).
    fn acquire_chirp_pair(
        &mut self,
        channel: usize,
        up: &mut [f64],
        down: &mut [f64],
    ) -> Result<()>;
}

/// A simulated [`FmcwSensor`] rendering a [`Scene`] through an
/// [`ArraySimulator`]. Eight parallel channels, matching the paper's
/// RFSoC-based readout.
pub struct MockSensor {
    cfg: SensorConfig,
    scene: Scene,
    opts: SimOptions,
    simulator: ArraySimulator,
    steered: Vec<(usize, usize)>,
    steer_count: u64,
}

impl MockSensor {
    /// Number of simulated parallel channels.
    pub const CHANNELS: usize = 8;

    /// Creates a mock sensor rendering `scene` with simulation options
    /// `opts`.
    pub fn new(cfg: SensorConfig, scene: Scene, opts: SimOptions) -> Result<Self> {
        cfg.validate()?;
        let simulator = ArraySimulator::new(cfg.clone())?;
        Ok(Self {
            cfg,
            scene,
            opts,
            simulator,
            steered: vec![(0, 0); Self::CHANNELS],
            steer_count: 0,
        })
    }

    /// Replaces the rendered scene.
    pub fn set_scene(&mut self, scene: Scene) {
        self.scene = scene;
    }

    /// Number of [`FmcwSensor::steer`] calls so far (useful to verify
    /// sequencing in tests).
    pub fn steer_count(&self) -> u64 {
        self.steer_count
    }
}

impl FmcwSensor for MockSensor {
    fn config(&self) -> &SensorConfig {
        &self.cfg
    }

    fn channel_count(&self) -> usize {
        Self::CHANNELS
    }

    fn steer(&mut self, channel: usize, row: usize, col: usize) -> Result<()> {
        if channel >= self.steered.len() {
            return Err(SdkError::InvalidConfig(format!(
                "channel {channel} out of range (0..{})",
                self.steered.len()
            )));
        }
        if row >= self.cfg.array.rows || col >= self.cfg.array.cols {
            return Err(SdkError::InvalidConfig(format!(
                "pixel ({row}, {col}) outside array {}x{}",
                self.cfg.array.rows, self.cfg.array.cols
            )));
        }
        self.steered[channel] = (row, col);
        self.steer_count += 1;
        Ok(())
    }

    fn acquire_chirp_pair(
        &mut self,
        channel: usize,
        up: &mut [f64],
        down: &mut [f64],
    ) -> Result<()> {
        let n = self.cfg.fft_size;
        if up.len() < n || down.len() < n {
            return Err(SdkError::SampleSizeMismatch {
                expected: n,
                got: up.len().min(down.len()),
            });
        }
        let (row, col) = self.steered[channel];
        let pixel_scene = self.simulator.pixel_scene(&self.scene, row, col);
        let opts = SimOptions {
            seed: self
                .opts
                .seed
                .wrapping_add((row * self.cfg.array.cols + col) as u64),
            ..self.opts.clone()
        };
        let (u, d) = simulate_chirp_pair(&pixel_scene, &self.cfg, &opts);
        up[..n].copy_from_slice(&u[..n]);
        down[..n].copy_from_slice(&d[..n]);
        Ok(())
    }
}

/// Captures one frame from any [`FmcwSensor`]: each pixel of the
/// `rows x cols` region is steered to a channel in round-robin order, then
/// acquired synchronously.
///
/// This mirrors the paper's readout scheme (rows of 8 pixels read
/// consecutively while the switch tree steps through the array).
pub fn capture_frame(
    sensor: &mut impl FmcwSensor,
    rows: Range<usize>,
    cols: Range<usize>,
    frame: u64,
) -> Result<FrameAcquisition> {
    sensor.config().validate()?;
    let fft_size = sensor.config().fft_size;
    let n_channels = sensor.channel_count();
    if n_channels == 0 {
        return Err(SdkError::InvalidConfig(
            "sensor reports zero acquisition channels".into(),
        ));
    }
    let mut acquisitions = Vec::with_capacity(rows.clone().count() * cols.clone().count());
    let mut pixel_idx = 0usize;
    for row in rows.clone() {
        for col in cols.clone() {
            let channel = pixel_idx % n_channels;
            sensor.steer(channel, row, col)?;
            let mut up = vec![0.0; fft_size];
            let mut down = vec![0.0; fft_size];
            sensor.acquire_chirp_pair(channel, &mut up, &mut down)?;
            acquisitions.push(PixelAcquisition::new(row, col, up, down));
            pixel_idx += 1;
        }
    }
    Ok(FrameAcquisition::new(frame, 0.0, acquisitions))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dsp::WindowKind;
    use crate::engine::DspEngine;

    fn mock_with_target() -> (MockSensor, SensorConfig) {
        let cfg = SensorConfig::default();
        let mut scene = Scene::new();
        scene.add(crate::sim::Target {
            range_m: 10.0,
            radial_velocity_mps: 1.0,
            reflectivity: 0.9,
            extent_m: 1.0,
            ..Default::default()
        });
        let sensor = MockSensor::new(
            cfg.clone(),
            scene,
            SimOptions {
                noise_sigma: 0.02,
                seed: 3,
                ..Default::default()
            },
        )
        .unwrap();
        (sensor, cfg)
    }

    #[test]
    fn capture_and_process_through_hal() {
        let (mut sensor, cfg) = mock_with_target();
        let frame = capture_frame(&mut sensor, 86..90, 174..178, 5).unwrap();
        assert_eq!(frame.len(), 16);
        assert_eq!(sensor.steer_count(), 16);

        let engine = DspEngine::new(cfg, WindowKind::Hann).unwrap();
        let cloud = engine.process_frame(&frame);
        assert!(!cloud.is_empty());
        for p in &cloud.points {
            assert!((p.z_m - 10.0).abs() < 0.3);
        }
    }

    #[test]
    fn steer_bounds_are_enforced() {
        let (mut sensor, _cfg) = mock_with_target();
        assert!(sensor.steer(99, 0, 0).is_err());
        assert!(sensor.steer(0, 10_000, 0).is_err());
        assert!(sensor.steer(0, 0, 10_000).is_err());
    }

    #[test]
    fn acquire_rejects_short_buffers() {
        let (mut sensor, _cfg) = mock_with_target();
        let mut short_up = vec![0.0; 10];
        let mut short_down = vec![0.0; 10];
        assert!(matches!(
            sensor.acquire_chirp_pair(0, &mut short_up, &mut short_down),
            Err(SdkError::SampleSizeMismatch { .. })
        ));
    }
}
