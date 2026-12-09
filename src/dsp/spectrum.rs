//! FFT-based magnitude spectrum of an acquired beat signal.

use num_complex::Complex64;
use rustfft::FftPlanner;

use crate::config::SensorConfig;
use crate::dsp::window::WindowKind;
use crate::error::{Result, SdkError};

/// One-sided complex spectrum of a windowed beat signal.
#[derive(Debug, Clone, PartialEq)]
pub struct Spectrum {
    /// Bin center frequencies in Hz, length `fft_size / 2 + 1`.
    pub freqs_hz: Vec<f64>,
    /// Complex bins (kept for coherent averaging across chirps).
    pub bins: Vec<Complex64>,
    /// Magnitude `|bin|` per bin.
    pub magnitudes: Vec<f64>,
    /// FFT length the spectrum was computed with.
    pub fft_size: usize,
}

impl Spectrum {
    /// Number of bins in the one-sided spectrum.
    pub fn n_bins(&self) -> usize {
        self.bins.len()
    }
}

/// Windows `samples` and computes the one-sided magnitude spectrum.
///
/// `samples` must contain at least `cfg.fft_size` values; the first
/// `cfg.fft_size` are used.
pub fn spectrum(samples: &[f64], window: WindowKind, cfg: &SensorConfig) -> Result<Spectrum> {
    let n = cfg.fft_size;
    if samples.len() < n {
        return Err(SdkError::FftSizeMismatch {
            fft_size: n,
            samples: samples.len(),
        });
    }
    let w = window.coefficients(n);
    let mut buf: Vec<Complex64> = samples[..n]
        .iter()
        .zip(w.iter())
        .map(|(&x, &wi)| Complex64::new(x * wi, 0.0))
        .collect();

    let mut planner = FftPlanner::<f64>::new();
    let fft = planner.plan_fft_forward(n);
    fft.process(&mut buf);

    let n_bins = n / 2 + 1;
    let df = cfg.sample_rate_hz / n as f64;
    let freqs_hz: Vec<f64> = (0..n_bins).map(|k| k as f64 * df).collect();
    let bins: Vec<Complex64> = buf[..n_bins].to_vec();
    let magnitudes: Vec<f64> = bins.iter().map(|c| c.norm()).collect();

    Ok(Spectrum {
        freqs_hz,
        bins,
        magnitudes,
        fft_size: n,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::SensorConfig;

    fn tone(freq_hz: f64, amp: f64, n: usize, fs: f64) -> Vec<f64> {
        (0..n)
            .map(|k| {
                amp * (2.0 * std::f64::consts::PI * freq_hz * k as f64 / fs).cos() + 0.3
                // DC offset
            })
            .collect()
    }

    #[test]
    fn tone_peak_at_expected_bin() {
        let cfg = SensorConfig {
            fft_size: 1024,
            sample_rate_hz: 1024.0, // 1 sample per bin
            ..Default::default()
        };
        let sig = tone(100.0, 1.0, 1024, 1024.0);
        let spec = spectrum(&sig, WindowKind::Rectangular, &cfg).unwrap();
        let (peak_bin, _) = spec
            .magnitudes
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.partial_cmp(b.1).unwrap())
            .unwrap();
        assert_eq!(peak_bin, 100);
    }

    #[test]
    fn rejects_short_buffer() {
        let cfg = SensorConfig::default();
        let sig = vec![0.0; 100];
        assert!(matches!(
            spectrum(&sig, WindowKind::Hann, &cfg),
            Err(SdkError::FftSizeMismatch { .. })
        ));
    }

    #[test]
    fn hann_suppresses_off_bin_leakage() {
        let cfg = SensorConfig {
            fft_size: 256,
            sample_rate_hz: 256.0,
            ..Default::default()
        };
        // Tone halfway between bins 100 and 101: rectangular window leaks
        // heavily into distant bins, Hann much less.
        let sig = tone(100.5, 1.0, 256, 256.0);
        let rect = spectrum(&sig, WindowKind::Rectangular, &cfg).unwrap();
        let hann = spectrum(&sig, WindowKind::Hann, &cfg).unwrap();
        let side_lobe = |m: &[f64]| m[110..128].iter().cloned().fold(0.0f64, f64::max);
        assert!(side_lobe(&hann.magnitudes) < 0.1 * side_lobe(&rect.magnitudes));
    }
}
