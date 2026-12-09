//! Sensor configuration: chirp, acquisition, array geometry and optics.
//!
//! Defaults mirror the system demonstrated in Settembrini et al.,
//! "A large-scale coherent 4D imaging sensor", Nature 651, 364-370 (2026):
//! 1310 nm, 6 GHz chirp bandwidth, 32 us up + 32 us down chirps,
//! 256 MSPS acquisition decimated from 4096 MSPS, 8192-point FFT,
//! 352 x 176 pixel FPA at 53 um pitch, 35 mm imaging lens.
//!
//! Configurations are serializable (JSON) so calibrated sensor settings can
//! be persisted and reloaded: [`SensorConfig::save_json`] /
//! [`SensorConfig::load_json`].

use serde::{Deserialize, Serialize};

/// Speed of light in vacuum, m/s.
pub const SPEED_OF_LIGHT: f64 = 299_792_458.0;

/// Focal-plane-array geometry.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ArrayConfig {
    /// Number of pixel rows.
    pub rows: usize,
    /// Number of pixel columns.
    pub cols: usize,
    /// Pixel pitch in meters.
    pub pixel_pitch_m: f64,
}

/// Imaging lens (sets FOV and angular resolution, per the paper).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LensConfig {
    /// Focal length in meters.
    pub focal_length_m: f64,
}

/// Full sensor configuration.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SensorConfig {
    /// Center wavelength in meters (1310 nm band).
    pub wavelength_m: f64,
    /// Chirp bandwidth per direction in Hz.
    pub chirp_bandwidth_hz: f64,
    /// Chirp duration (up and down each) in seconds.
    pub chirp_duration_s: f64,
    /// Acquisition sample rate in Hz (post-decimation).
    pub sample_rate_hz: f64,
    /// FFT length in samples; one spectrum per chirp segment.
    pub fft_size: usize,
    /// Detection threshold as a multiple of the mean noise amplitude.
    pub threshold_factor: f64,
    /// Bins skipped at the low-frequency end when detecting peaks (DC/LO leakage).
    pub guard_bins: usize,
    /// Pixel array geometry.
    pub array: ArrayConfig,
    /// Imaging optics.
    pub lens: LensConfig,
}

impl Default for SensorConfig {
    fn default() -> Self {
        Self {
            wavelength_m: 1310e-9,
            chirp_bandwidth_hz: 6e9,
            chirp_duration_s: 32e-6,
            sample_rate_hz: 256e6,
            fft_size: 8192,
            threshold_factor: 4.0,
            guard_bins: 1,
            array: ArrayConfig {
                rows: 176,
                cols: 352,
                pixel_pitch_m: 53e-6,
            },
            lens: LensConfig {
                focal_length_m: 35e-3,
            },
        }
    }
}

impl SensorConfig {
    /// Loads a configuration from a JSON file.
    pub fn load_json(path: impl AsRef<std::path::Path>) -> crate::Result<Self> {
        let text = std::fs::read_to_string(path)?;
        Ok(serde_json::from_str(&text)?)
    }

    /// Writes this configuration as pretty-printed JSON.
    pub fn save_json(&self, path: impl AsRef<std::path::Path>) -> crate::Result<()> {
        let text = serde_json::to_string_pretty(self)?;
        std::fs::write(path, text)?;
        Ok(())
    }

    /// Validates parameters and checks internal consistency.
    pub fn validate(&self) -> crate::Result<()> {
        use crate::error::SdkError::InvalidConfig;
        let bad = |msg: &str| InvalidConfig(msg.to_string());
        if self.wavelength_m <= 0.0 {
            return Err(bad("wavelength must be positive"));
        }
        if self.chirp_bandwidth_hz <= 0.0 {
            return Err(bad("chirp bandwidth must be positive"));
        }
        if self.chirp_duration_s <= 0.0 {
            return Err(bad("chirp duration must be positive"));
        }
        if self.sample_rate_hz <= 0.0 {
            return Err(bad("sample rate must be positive"));
        }
        if self.fft_size == 0 || !self.fft_size.is_power_of_two() {
            return Err(bad("fft_size must be a positive power of two"));
        }
        if self.threshold_factor <= 1.0 {
            return Err(bad("threshold_factor must be greater than 1"));
        }
        if self.array.rows == 0 || self.array.cols == 0 {
            return Err(bad("array dimensions must be non-zero"));
        }
        if self.array.pixel_pitch_m <= 0.0 {
            return Err(bad("pixel pitch must be positive"));
        }
        if self.lens.focal_length_m <= 0.0 {
            return Err(bad("focal length must be positive"));
        }
        Ok(())
    }

    /// Chirp slope magnitude |df/dt| = B / T, in Hz/s.
    pub fn chirp_slope_hz_per_s(&self) -> f64 {
        self.chirp_bandwidth_hz / self.chirp_duration_s
    }

    /// Samples acquired per chirp segment.
    pub fn samples_per_chirp(&self) -> usize {
        (self.chirp_duration_s * self.sample_rate_hz).round() as usize
    }

    /// Frequency bin spacing, Hz.
    pub fn freq_resolution_hz(&self) -> f64 {
        self.sample_rate_hz / self.fft_size as f64
    }

    /// Range resolution c / (2B): 25 mm for the default configuration.
    pub fn range_resolution_m(&self) -> f64 {
        SPEED_OF_LIGHT / (2.0 * self.chirp_bandwidth_hz)
    }

    /// Range step corresponding to one FFT bin.
    ///
    /// Equals [`SensorConfig::range_resolution_m`] when `sample_rate * duration == fft_size`,
    /// which holds for the default configuration (256 MSPS x 32 us = 8192 samples).
    pub fn range_bin_m(&self) -> f64 {
        SPEED_OF_LIGHT * self.sample_rate_hz * self.chirp_duration_s
            / (2.0 * self.chirp_bandwidth_hz * self.fft_size as f64)
    }

    /// Velocity resolution lambda / (2T): ~20.5 mm/s for the default configuration.
    pub fn velocity_resolution_mps(&self) -> f64 {
        self.wavelength_m / (2.0 * self.chirp_duration_s)
    }

    /// Velocity step corresponding to one FFT bin.
    pub fn velocity_bin_mps(&self) -> f64 {
        self.wavelength_m * self.sample_rate_hz / (2.0 * self.fft_size as f64)
    }

    /// Maximum unambiguous range set by the ADC Nyquist frequency.
    pub fn max_unambiguous_range_m(&self) -> f64 {
        let f_nyquist = self.sample_rate_hz / 2.0;
        let tau_max = f_nyquist / self.chirp_slope_hz_per_s();
        SPEED_OF_LIGHT * tau_max / 2.0
    }

    /// Total field of view (H x V) in radians, from `FOV = 2 atan(s / 2f)`.
    pub fn fov_rad(&self) -> (f64, f64) {
        let span_h = self.array.cols as f64 * self.array.pixel_pitch_m;
        let span_v = self.array.rows as f64 * self.array.pixel_pitch_m;
        let f = self.lens.focal_length_m;
        (
            2.0 * (span_h / (2.0 * f)).atan(),
            2.0 * (span_v / (2.0 * f)).atan(),
        )
    }

    /// Minimum angular resolution per pixel, from `theta = 2 atan(p / 2f)`.
    pub fn angular_resolution_rad(&self) -> f64 {
        2.0 * (self.array.pixel_pitch_m / (2.0 * self.lens.focal_length_m)).atan()
    }

    /// Round-trip delay for a target at `range_m`, in seconds.
    pub fn delay_s(&self, range_m: f64) -> f64 {
        2.0 * range_m / SPEED_OF_LIGHT
    }

    /// Doppler shift for a radial velocity in m/s (positive = closing), in Hz.
    pub fn doppler_hz(&self, radial_velocity_mps: f64) -> f64 {
        2.0 * radial_velocity_mps / self.wavelength_m
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn defaults_are_valid() {
        SensorConfig::default().validate().unwrap();
    }

    #[test]
    fn paper_range_resolution() {
        // c/(2B) with the exact speed of light: 24.98 mm, quoted as 25 mm.
        let cfg = SensorConfig::default();
        assert!((cfg.range_resolution_m() - 0.025).abs() < 1e-4);
    }

    #[test]
    fn one_fft_bin_is_one_range_cell_for_paper_params() {
        let cfg = SensorConfig::default();
        assert!((cfg.range_bin_m() - cfg.range_resolution_m()).abs() < 1e-12);
    }

    #[test]
    fn samples_match_fft_size_for_paper_params() {
        let cfg = SensorConfig::default();
        assert_eq!(cfg.samples_per_chirp(), cfg.fft_size);
    }

    #[test]
    fn velocity_resolution_matches_paper_scale() {
        let cfg = SensorConfig::default();
        // lambda / 2T = 1.31um / 64us ~ 20.5 mm/s
        assert!((cfg.velocity_resolution_mps() - 0.0205).abs() < 1e-3);
    }

    #[test]
    fn max_range_exceeds_paper_65m() {
        let cfg = SensorConfig::default();
        assert!(cfg.max_unambiguous_range_m() > 65.0);
    }

    #[test]
    fn fov_is_same_order_as_paper_35mm_lens() {
        // Paper: 32.6 deg x 19.3 deg for f = 35 mm, computed from the full
        // chip span (which includes routing margins beyond the pixel array).
        // The pixel-array-extent proxy lands within ~5 deg of that.
        let cfg = SensorConfig::default();
        let (h, v) = cfg.fov_rad();
        let (hh, vv) = (h.to_degrees(), v.to_degrees());
        assert!((hh - 32.6).abs() < 5.0, "horizontal FOV {hh}");
        assert!((vv - 19.3).abs() < 5.0, "vertical FOV {vv}");
    }

    #[test]
    fn rejects_bad_config() {
        let cfg = SensorConfig {
            fft_size: 8191,
            ..Default::default()
        };
        assert!(cfg.validate().is_err());
        let cfg = SensorConfig {
            wavelength_m: 0.0,
            ..Default::default()
        };
        assert!(cfg.validate().is_err());
    }

    #[test]
    fn json_round_trip() {
        let cfg = SensorConfig::default();
        let json = serde_json::to_string(&cfg).unwrap();
        let back: SensorConfig = serde_json::from_str(&json).unwrap();
        assert_eq!(back, cfg);
    }
}
