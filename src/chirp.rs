//! Chirp model: linear-FM up/down sweeps, DDS IQ drive waveforms,
//! and the range/velocity math that combines their beat frequencies.
//!
//! Sign conventions (matching the paper's monostatic heterodyne pixel):
//! - Radial velocity is positive when the target closes on the sensor.
//! - Up-chirp beat:   `f_up   = S*tau + f_d`
//! - Down-chirp beat: `f_down = S*tau - f_d` (magnitude; `S*tau > f_d` assumed)
//! - Range:   `R = c*T*(f_up + f_down) / (4B)`
//! - Velocity: `v = lambda*(f_up - f_down) / 4`

use crate::config::{SensorConfig, SPEED_OF_LIGHT};
use crate::error::{Result, SdkError};

/// Sweep direction of a linear-FM chirp.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ChirpDirection {
    /// Frequency sweeps upward (positive slope).
    Up,
    /// Frequency sweeps downward (negative slope).
    Down,
}

impl ChirpDirection {
    /// Signed slope multiplier: +1 for [`ChirpDirection::Up`], -1 for down.
    pub fn sign(self) -> f64 {
        match self {
            ChirpDirection::Up => 1.0,
            ChirpDirection::Down => -1.0,
        }
    }
}

/// A linear-FM chirp segment.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Chirp {
    /// Sweep direction.
    pub direction: ChirpDirection,
    /// Bandwidth swept in Hz.
    pub bandwidth_hz: f64,
    /// Sweep duration in seconds.
    pub duration_s: f64,
    /// DAC sample rate in Hz.
    pub sample_rate_hz: f64,
}

impl Chirp {
    /// Builds a chirp from the sensor configuration.
    pub fn from_config(direction: ChirpDirection, cfg: &SensorConfig) -> Self {
        Self {
            direction,
            bandwidth_hz: cfg.chirp_bandwidth_hz,
            duration_s: cfg.chirp_duration_s,
            sample_rate_hz: cfg.sample_rate_hz,
        }
    }

    /// Signed chirp slope `df/dt`, in Hz/s.
    pub fn slope_hz_per_s(&self) -> f64 {
        self.direction.sign() * self.bandwidth_hz / self.duration_s
    }

    /// Number of samples in one chirp segment.
    pub fn n_samples(&self) -> usize {
        (self.duration_s * self.sample_rate_hz).round() as usize
    }

    /// Instantaneous optical frequency offset from the carrier at sample `k`, in Hz.
    pub fn instantaneous_freq_hz(&self, k: usize) -> f64 {
        let t = k as f64 / self.sample_rate_hz;
        self.slope_hz_per_s() * t
    }

    /// Generates the baseband IQ drive for the modulator (DDS model).
    ///
    /// Returns `(I, Q)` with `I = cos(phi)`, `Q = sin(phi)` and
    /// `phi(t) = pi * S * t^2` the parabolic phase of a linear chirp.
    /// The single-sideband optical modulation itself happens in the IQ
    /// modulator hardware; this is the electrical drive signal.
    pub fn generate_iq_drive(&self) -> (Vec<f64>, Vec<f64>) {
        let n = self.n_samples();
        let slope = self.slope_hz_per_s();
        let fs = self.sample_rate_hz;
        let mut i = Vec::with_capacity(n);
        let mut q = Vec::with_capacity(n);
        for k in 0..n {
            let t = k as f64 / fs;
            let phase = std::f64::consts::PI * slope * t * t;
            i.push(phase.cos());
            q.push(phase.sin());
        }
        (i, q)
    }
}

/// Signed beat frequencies `(f_up, f_down)` for a target at `range_m`
/// moving at `radial_velocity_mps` (positive = closing).
///
/// `f_down` is returned as a magnitude; the combination formulas in
/// [`range_from_beats`] and [`velocity_from_beats`] expect magnitudes.
pub fn beat_frequencies(range_m: f64, radial_velocity_mps: f64, cfg: &SensorConfig) -> (f64, f64) {
    let tau = cfg.delay_s(range_m);
    let s_tau = cfg.chirp_slope_hz_per_s() * tau;
    let f_d = cfg.doppler_hz(radial_velocity_mps);
    (s_tau + f_d, (s_tau - f_d).abs())
}

/// Range from a matched up/down beat-frequency pair, in meters.
pub fn range_from_beats(f_up_hz: f64, f_down_hz: f64, cfg: &SensorConfig) -> Result<f64> {
    if f_up_hz < 0.0 || f_down_hz < 0.0 {
        return Err(SdkError::InvalidConfig(
            "beat frequencies must be non-negative magnitudes".into(),
        ));
    }
    Ok(
        SPEED_OF_LIGHT * cfg.chirp_duration_s * (f_up_hz + f_down_hz)
            / (4.0 * cfg.chirp_bandwidth_hz),
    )
}

/// Radial velocity from a matched up/down beat-frequency pair, in m/s.
/// Positive means the target is closing on the sensor.
pub fn velocity_from_beats(f_up_hz: f64, f_down_hz: f64, cfg: &SensorConfig) -> f64 {
    cfg.wavelength_m * (f_up_hz - f_down_hz) / 4.0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn slope_magnitude_matches_paper() {
        let cfg = SensorConfig::default();
        let up = Chirp::from_config(ChirpDirection::Up, &cfg);
        let down = Chirp::from_config(ChirpDirection::Down, &cfg);
        // 6 GHz / 32 us = 1.875e14 Hz/s
        assert!((up.slope_hz_per_s() - 1.875e14).abs() < 1.0);
        assert!((down.slope_hz_per_s() + 1.875e14).abs() < 1.0);
    }

    #[test]
    fn beat_frequency_round_trip() {
        let cfg = SensorConfig::default();
        let (r, v) = (12.34, 1.7);
        let (f_up, f_down) = beat_frequencies(r, v, &cfg);
        let r_hat = range_from_beats(f_up, f_down, &cfg).unwrap();
        let v_hat = velocity_from_beats(f_up, f_down, &cfg);
        assert!((r_hat - r).abs() < 1e-9);
        assert!((v_hat - v).abs() < 1e-9);
    }

    #[test]
    fn static_target_beats_are_equal() {
        let cfg = SensorConfig::default();
        let (f_up, f_down) = beat_frequencies(20.0, 0.0, &cfg);
        assert!((f_up - f_down).abs() < 1e-6);
        // f = S * tau = S * 2R/c ~ 25 MHz for the paper parameters.
        let expected = cfg.chirp_slope_hz_per_s() * cfg.delay_s(20.0);
        assert!((f_up - expected).abs() < 1.0);
        assert!((f_up - 25e6).abs() < 1e5);
    }

    #[test]
    fn closing_target_up_beat_is_higher() {
        let cfg = SensorConfig::default();
        let (f_up, f_down) = beat_frequencies(10.0, 3.0, &cfg);
        assert!(f_up > f_down);
        let v = velocity_from_beats(f_up, f_down, &cfg);
        assert!(v > 0.0);
    }

    #[test]
    fn iq_drive_has_unit_amplitude_and_correct_end_frequency() {
        let cfg = SensorConfig::default();
        let chirp = Chirp::from_config(ChirpDirection::Up, &cfg);
        let (i, q) = chirp.generate_iq_drive();
        assert_eq!(i.len(), chirp.n_samples());
        assert_eq!(q.len(), chirp.n_samples());
        for (a, b) in i.iter().zip(q.iter()) {
            assert!((a * a + b * b - 1.0).abs() < 1e-12);
        }
        // Instantaneous frequency at the end of the sweep is the full bandwidth.
        let f_end = chirp.instantaneous_freq_hz(chirp.n_samples() - 1);
        assert!((f_end - cfg.chirp_bandwidth_hz).abs() < cfg.chirp_bandwidth_hz * 1e-3);
    }

    #[test]
    fn rejects_negative_beats() {
        let cfg = SensorConfig::default();
        assert!(range_from_beats(-1.0, 1.0, &cfg).is_err());
    }
}
