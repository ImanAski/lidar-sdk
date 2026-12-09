//! Averaging across repeated chirp acquisitions.
//!
//! The paper trades SNR for frame rate by coherently averaging several
//! chirps: complex spectra of a stationary target add in phase, while
//! noise averages down. [`coherent_average`] implements that;
//! [`incoherent_average`] sums magnitudes instead (robust to phase drift
//! but no SNR gain beyond sqrt(N)).

use num_complex::Complex64;

use crate::dsp::spectrum::Spectrum;
use crate::error::{Result, SdkError};

/// Averages complex bins of several spectra from the same geometry.
pub fn coherent_average(spectra: &[Spectrum]) -> Result<Spectrum> {
    let Some(first) = spectra.first() else {
        return Err(SdkError::InvalidConfig("no spectra to average".into()));
    };
    let n_bins = first.n_bins();
    if spectra
        .iter()
        .any(|s| s.n_bins() != n_bins || s.fft_size != first.fft_size)
    {
        return Err(SdkError::InvalidConfig(
            "all spectra must have identical geometry".into(),
        ));
    }
    let n = spectra.len() as f64;
    let bins: Vec<Complex64> = (0..n_bins)
        .map(|k| {
            let sum: Complex64 = spectra.iter().map(|s| s.bins[k]).sum();
            sum / n
        })
        .collect();
    let magnitudes: Vec<f64> = bins.iter().map(|c| c.norm()).collect();
    Ok(Spectrum {
        freqs_hz: first.freqs_hz.clone(),
        bins,
        magnitudes,
        fft_size: first.fft_size,
    })
}

/// Averages magnitude spectra (non-coherent).
pub fn incoherent_average(spectra: &[Spectrum]) -> Result<Spectrum> {
    let averaged = coherent_average(spectra)?;
    let n = spectra.len() as f64;
    let magnitudes: Vec<f64> = (0..averaged.n_bins())
        .map(|k| spectra.iter().map(|s| s.magnitudes[k]).sum::<f64>() / n)
        .collect();
    Ok(Spectrum {
        magnitudes,
        ..averaged
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::SensorConfig;
    use crate::dsp::spectrum::spectrum;
    use crate::dsp::window::WindowKind;

    fn identical_spectra(cfg: &SensorConfig, freq: f64, count: usize) -> Vec<Spectrum> {
        let sig = (0..cfg.fft_size)
            .map(|k| (2.0 * std::f64::consts::PI * freq * k as f64 / cfg.sample_rate_hz).cos())
            .collect::<Vec<f64>>();
        (0..count)
            .map(|_| spectrum(&sig, WindowKind::Hann, cfg).unwrap())
            .collect()
    }

    #[test]
    fn coherent_average_of_identical_spectra_is_unchanged() {
        let cfg = SensorConfig::default();
        let spectra = identical_spectra(&cfg, 5.0e6, 4);
        let avg = coherent_average(&spectra).unwrap();
        for (a, b) in avg.bins.iter().zip(spectra[0].bins.iter()) {
            assert!((a - b).norm() < 1e-9);
        }
    }

    #[test]
    fn empty_input_is_error() {
        assert!(coherent_average(&[]).is_err());
    }

    #[test]
    fn incoherent_average_keeps_magnitudes() {
        let cfg = SensorConfig::default();
        let spectra = identical_spectra(&cfg, 5.0e6, 3);
        let avg = incoherent_average(&spectra).unwrap();
        for (a, b) in avg.magnitudes.iter().zip(spectra[0].magnitudes.iter()) {
            assert!((a - b).abs() < 1e-9);
        }
    }
}
