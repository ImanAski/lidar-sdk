//! Reusable DSP engine: caches window coefficients and the FFT plan, and
//! processes whole frames in parallel with rayon.
//!
//! One [`DspEngine`] serves every pixel of every frame; it is `Send + Sync`
//! and can be shared across threads.
//!
//! ```
//! use fmcw_lidar_sdk::*;
//!
//! let cfg = SensorConfig::default();
//! let engine = DspEngine::new(cfg.clone(), dsp::WindowKind::Hann).unwrap();
//!
//! let mut scene = Scene::new();
//! scene.add(Target::new(12.0, 1.5, 0.4)); // 12 m, closing at 1.5 m/s
//! let (up, down) = simulate_chirp_pair(&scene, &cfg, &SimOptions::default());
//!
//! let echoes = engine.process_chirp_pair(&up, &down).unwrap();
//! assert_eq!(echoes.len(), 1);
//! assert!((echoes[0].range_m - 12.0).abs() < 0.05);
//! assert!((echoes[0].velocity_mps - 1.5).abs() < 0.05);
//! ```

use std::sync::Arc;

use rayon::prelude::*;
use rustfft::FftPlanner;

use crate::config::SensorConfig;
use crate::dsp::combine::process_chirp_pair;
use crate::dsp::spectrum::{spectrum_core, Spectrum};
use crate::dsp::WindowKind;
use crate::error::{Result, SdkError};
use crate::frame::{FrameAcquisition, PixelAcquisition};
use crate::pointcloud::{self, PointCloud};

/// Stateful, thread-safe DSP pipeline bound to one [`SensorConfig`].
pub struct DspEngine {
    cfg: SensorConfig,
    window: WindowKind,
    window_coeffs: Vec<f64>,
    fft: Arc<dyn rustfft::Fft<f64>>,
}

impl DspEngine {
    /// Builds an engine for `cfg`. Requires `fft_size <= samples_per_chirp`
    /// so every acquired chirp segment covers the FFT window.
    pub fn new(cfg: SensorConfig, window: WindowKind) -> Result<Self> {
        cfg.validate()?;
        let samples = cfg.samples_per_chirp();
        if cfg.fft_size > samples {
            return Err(SdkError::FftSizeMismatch {
                fft_size: cfg.fft_size,
                samples,
            });
        }
        let window_coeffs = window.coefficients(cfg.fft_size);
        let mut planner = FftPlanner::<f64>::new();
        let fft = planner.plan_fft_forward(cfg.fft_size);
        Ok(Self {
            cfg,
            window,
            window_coeffs,
            fft,
        })
    }

    /// The configuration this engine processes.
    pub fn config(&self) -> &SensorConfig {
        &self.cfg
    }

    /// The analysis window applied before every FFT.
    pub fn window(&self) -> WindowKind {
        self.window
    }

    /// Windowed one-sided spectrum of one chirp segment (cached plan).
    pub fn spectrum(&self, samples: &[f64]) -> Result<Spectrum> {
        spectrum_core(samples, &self.window_coeffs, &*self.fft, &self.cfg)
    }

    /// Up/down chirp pair -> echoes (range, velocity, amplitude, SNR).
    ///
    /// Returns [`SdkError::NoDetections`] when no peak pair survives the
    /// detection threshold and physical bounds — the normal case for empty
    /// pixels, so callers usually treat it as "no point here".
    pub fn process_chirp_pair(&self, up: &[f64], down: &[f64]) -> Result<Vec<crate::dsp::Echo>> {
        let up_spec = self.spectrum(up)?;
        let down_spec = self.spectrum(down)?;
        process_chirp_pair(&up_spec, &down_spec, &self.cfg)
    }

    /// Processes one pixel acquisition; `None` when it yields no echoes.
    pub fn process_acquisition(
        &self,
        acq: &PixelAcquisition,
    ) -> Option<(usize, usize, Vec<crate::dsp::Echo>)> {
        self.process_chirp_pair(&acq.up, &acq.down)
            .ok()
            .map(|echoes| (acq.row, acq.col, echoes))
    }

    /// Processes a whole frame into a point cloud, in parallel across pixels.
    pub fn process_frame(&self, frame: &FrameAcquisition) -> PointCloud {
        let measurements: Vec<(usize, usize, Vec<crate::dsp::Echo>)> = frame
            .acquisitions
            .par_iter()
            .filter_map(|acq| self.process_acquisition(acq))
            .collect();
        pointcloud::build_cloud(&measurements, &self.cfg, frame.frame)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sim::{simulate_chirp_pair, Scene, SimOptions, Target};

    #[test]
    fn engine_matches_free_functions() {
        let cfg = SensorConfig::default();
        let engine = DspEngine::new(cfg.clone(), WindowKind::Hann).unwrap();
        let mut scene = Scene::new();
        scene.add(Target::new(9.0, -0.5, 0.6));
        let (up, down) = simulate_chirp_pair(&scene, &cfg, &SimOptions::default());

        let via_engine = engine.process_chirp_pair(&up, &down).unwrap();
        let up_spec = crate::dsp::spectrum(&up, WindowKind::Hann, &cfg).unwrap();
        let down_spec = crate::dsp::spectrum(&down, WindowKind::Hann, &cfg).unwrap();
        let via_free = process_chirp_pair(&up_spec, &down_spec, &cfg).unwrap();
        assert_eq!(via_engine, via_free);
    }

    #[test]
    fn process_frame_is_parallel_and_consistent() {
        let cfg = SensorConfig::default();
        let engine = DspEngine::new(cfg.clone(), WindowKind::Hann).unwrap();
        let mut scene = Scene::new();
        scene.add(Target::new(11.0, 0.0, 1.0));
        let (up, down) = simulate_chirp_pair(
            &scene,
            &cfg,
            &SimOptions {
                noise_sigma: 0.0,
                ..Default::default()
            },
        );
        let acqs: Vec<PixelAcquisition> = (0..64)
            .map(|i| PixelAcquisition::new(80 + i / 8, 170 + i % 8, up.clone(), down.clone()))
            .collect();
        let frame = FrameAcquisition::new(0, 0.0, acqs);
        let cloud = engine.process_frame(&frame);
        assert_eq!(cloud.len(), 64);
        assert!(cloud.points.iter().all(|p| (p.z_m - 11.0).abs() < 0.05));
    }

    #[test]
    fn rejects_fft_larger_than_chirp() {
        let cfg = SensorConfig {
            fft_size: 16384,
            ..Default::default()
        };
        assert!(matches!(
            DspEngine::new(cfg, WindowKind::Hann),
            Err(SdkError::FftSizeMismatch { .. })
        ));
    }
}
