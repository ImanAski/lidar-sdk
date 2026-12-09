//! Spectral peak detection with noise-floor estimation and
//! parabolic (quadratic) interpolation of the peak frequency.

use crate::config::SensorConfig;
use crate::dsp::spectrum::Spectrum;

/// A detected spectral peak.
#[derive(Debug, Clone, PartialEq)]
pub struct Peak {
    /// Index of the highest bin.
    pub bin: usize,
    /// Interpolated peak frequency in Hz.
    pub freq_hz: f64,
    /// Magnitude at the peak bin.
    pub magnitude: f64,
    /// Sub-bin offset of the true peak, in `[-0.5, 0.5]` bins.
    pub sub_bin_offset: f64,
}

/// Estimates the mean noise amplitude of a magnitude spectrum.
///
/// Mirrors the paper's approach (threshold = 4x the *mean noise* amplitude):
/// a mean over all bins is refined by excluding bins above the current
/// threshold, so sparse strong targets do not inflate the floor.
pub fn noise_floor(magnitudes: &[f64], threshold_factor: f64) -> f64 {
    if magnitudes.is_empty() {
        return 0.0;
    }
    let mut floor = magnitudes.iter().sum::<f64>() / magnitudes.len() as f64;
    for _ in 0..3 {
        let threshold = threshold_factor * floor;
        let kept: Vec<f64> = magnitudes
            .iter()
            .copied()
            .filter(|&m| m < threshold)
            .collect();
        if kept.is_empty() {
            break;
        }
        let next = kept.iter().sum::<f64>() / kept.len() as f64;
        if (next - floor).abs() < 1e-12 * floor.max(1.0) {
            floor = next;
            break;
        }
        floor = next;
    }
    floor
}

/// Finds local-maximum peaks above `threshold_factor * noise_floor`.
///
/// Skips the first `cfg.guard_bins` bins (DC / LO leakage) and refines
/// each peak frequency with parabolic interpolation on the magnitudes.
pub fn find_peaks(spectrum: &Spectrum, cfg: &SensorConfig) -> Vec<Peak> {
    let mags = &spectrum.magnitudes;
    if mags.len() < 3 {
        return Vec::new();
    }
    let floor = noise_floor(mags, cfg.threshold_factor);
    let threshold = cfg.threshold_factor * floor;
    let df = spectrum.freqs_hz[1] - spectrum.freqs_hz[0];

    let mut peaks = Vec::new();
    for i in (cfg.guard_bins + 1)..(mags.len() - 1) {
        let (a, b, c) = (mags[i - 1], mags[i], mags[i + 1]);
        if b > a && b >= c && b > threshold {
            let denom = a - 2.0 * b + c;
            let delta = if denom.abs() > f64::EPSILON {
                (0.5 * (a - c) / denom).clamp(-0.5, 0.5)
            } else {
                0.0
            };
            peaks.push(Peak {
                bin: i,
                freq_hz: (i as f64 + delta) * df,
                magnitude: b,
                sub_bin_offset: delta,
            });
        }
    }
    peaks
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dsp::spectrum::Spectrum;

    fn synthetic_spectrum(mags: &[f64]) -> Spectrum {
        let n_bins = mags.len();
        Spectrum {
            freqs_hz: (0..n_bins).map(|k| k as f64 * 1.0).collect(),
            bins: vec![num_complex::Complex64::new(0.0, 0.0); n_bins],
            magnitudes: mags.to_vec(),
            fft_size: (n_bins - 1) * 2,
        }
    }

    #[test]
    fn finds_single_peak_with_interpolation() {
        let cfg = SensorConfig {
            fft_size: 256,
            guard_bins: 1,
            ..Default::default()
        };
        // Peak at bin 50 with +0.25 bin offset: a=0.8, b=1.0, c=0.9-ish shape.
        let mut mags = vec![0.01; 129];
        mags[49] = 0.7;
        mags[50] = 1.0;
        mags[51] = 0.85;
        let spec = synthetic_spectrum(&mags);
        let peaks = find_peaks(&spec, &cfg);
        assert_eq!(peaks.len(), 1);
        let p = &peaks[0];
        assert_eq!(p.bin, 50);
        // delta = 0.5*(0.7-0.85)/(0.7-2+0.85) = 0.5*(-0.15)/(-0.45) = 0.1667
        assert!((p.sub_bin_offset - 0.166_666).abs() < 1e-3);
        assert!((p.freq_hz - 50.166_666).abs() < 1e-3);
    }

    #[test]
    fn rejects_sub_threshold_peaks() {
        let cfg = SensorConfig {
            fft_size: 256,
            ..Default::default()
        };
        let mut mags = vec![0.1; 129];
        mags[64] = 0.3; // only 3x the floor; threshold is 4x
        let spec = synthetic_spectrum(&mags);
        assert!(find_peaks(&spec, &cfg).is_empty());
    }

    #[test]
    fn noise_floor_ignores_strong_targets() {
        let mut mags = vec![1.0; 1000];
        for &i in &[100usize, 500, 900] {
            mags[i] = 1000.0;
        }
        let floor = noise_floor(&mags, 4.0);
        assert!((floor - 1.0).abs() < 0.05);
    }

    #[test]
    fn guard_bins_are_skipped() {
        let cfg = SensorConfig {
            fft_size: 256,
            guard_bins: 2,
            ..Default::default()
        };
        let mut mags = vec![0.01; 129];
        mags[1] = 50.0; // inside guard band
        mags[2] = 40.0;
        mags[3] = 30.0;
        let spec = synthetic_spectrum(&mags);
        let peaks = find_peaks(&spec, &cfg);
        assert!(peaks.iter().all(|p| p.bin > 2));
    }
}
