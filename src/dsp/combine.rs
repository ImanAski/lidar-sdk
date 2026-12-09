//! Combines matched up-/down-chirp peaks into range/velocity/amplitude echoes.
//!
//! For a target at range R with radial velocity v (positive = closing):
//! `f_up = S*tau + f_d` and `f_down = |S*tau - f_d|`, so the two peaks sit
//! at *different* frequencies (separated by `2*f_d`). Matching therefore
//! cannot be by frequency proximity: a candidate up/down pair is scored by
//! amplitude similarity (the same target produces peaks of equal amplitude
//! in both spectra) and accepted only within physical bounds
//! (`0 <= R <= R_nyquist`, `|v| <= lambda*fs/8`). Pairs are consumed
//! greedily, best score first, one-to-one.

use crate::chirp::{range_from_beats, velocity_from_beats};
use crate::config::SensorConfig;
use crate::dsp::detect::{find_peaks, noise_floor};
use crate::dsp::spectrum::Spectrum;
use crate::error::{Result, SdkError};

/// A detected target echo with 4D measurements.
#[derive(Debug, Clone, PartialEq)]
pub struct Echo {
    /// Target range in meters.
    pub range_m: f64,
    /// Radial velocity in m/s (positive = closing on the sensor).
    pub velocity_mps: f64,
    /// Mean beat amplitude of the up/down pair (relative intensity).
    pub amplitude: f64,
    /// Peak signal-to-noise ratio in dB (up-chirp peak vs noise floor).
    pub snr_db: f64,
    /// Up-chirp beat frequency in Hz.
    pub beat_up_hz: f64,
    /// Down-chirp beat frequency in Hz.
    pub beat_down_hz: f64,
}

/// Maximum relative amplitude mismatch `|a-b|/(a+b)` allowed between the
/// up- and down-chirp peaks of one target. Candidates above this are
/// treated as unrelated noise peaks.
const MAX_AMPLITUDE_MISMATCH: f64 = 0.5;

/// Processes one up/down chirp pair into echoes.
///
/// Returns [`SdkError::NoDetections`] when neither spectrum has a peak
/// above threshold, or when no up/down pair survives the physical bounds.
///
/// # Ambiguity note
/// The combination assumes the standard regime `S*tau > f_d` (targets not
/// simultaneously very close and very fast); outside it the down-chirp beat
/// folds and range/velocity estimates are invalid. Targets with identical
/// range, velocity *and* reflectivity are also indistinguishable by design.
pub fn process_chirp_pair(up: &Spectrum, down: &Spectrum, cfg: &SensorConfig) -> Result<Vec<Echo>> {
    let up_peaks = find_peaks(up, cfg);
    let down_peaks = find_peaks(down, cfg);
    if up_peaks.is_empty() && down_peaks.is_empty() {
        return Err(SdkError::NoDetections);
    }
    let floor = noise_floor(&up.magnitudes, cfg.threshold_factor);
    let r_max = cfg.max_unambiguous_range_m();
    let v_bound = cfg.wavelength_m * cfg.sample_rate_hz / 8.0;

    struct Candidate {
        up_idx: usize,
        down_idx: usize,
        mismatch: f64,
        velocity_abs: f64,
        range_m: f64,
    }

    let mut candidates = Vec::new();
    for (i, u) in up_peaks.iter().enumerate() {
        for (j, d) in down_peaks.iter().enumerate() {
            let range_m = range_from_beats(u.freq_hz, d.freq_hz, cfg)?;
            if !(0.0..=r_max).contains(&range_m) {
                continue;
            }
            let velocity_mps = velocity_from_beats(u.freq_hz, d.freq_hz, cfg);
            if velocity_mps.abs() > v_bound {
                continue;
            }
            let mismatch =
                (u.magnitude - d.magnitude).abs() / (u.magnitude + d.magnitude).max(f64::EPSILON);
            if mismatch > MAX_AMPLITUDE_MISMATCH {
                continue;
            }
            candidates.push(Candidate {
                up_idx: i,
                down_idx: j,
                mismatch,
                velocity_abs: velocity_mps.abs(),
                range_m,
            });
        }
    }

    candidates.sort_by(|a, b| {
        a.mismatch
            .partial_cmp(&b.mismatch)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(
                a.velocity_abs
                    .partial_cmp(&b.velocity_abs)
                    .unwrap_or(std::cmp::Ordering::Equal),
            )
            .then(
                a.range_m
                    .partial_cmp(&b.range_m)
                    .unwrap_or(std::cmp::Ordering::Equal),
            )
    });

    let mut used_up = vec![false; up_peaks.len()];
    let mut used_down = vec![false; down_peaks.len()];
    let mut echoes = Vec::new();
    for cand in candidates {
        if used_up[cand.up_idx] || used_down[cand.down_idx] {
            continue;
        }
        used_up[cand.up_idx] = true;
        used_down[cand.down_idx] = true;
        let u = &up_peaks[cand.up_idx];
        let d = &down_peaks[cand.down_idx];
        echoes.push(Echo {
            range_m: range_from_beats(u.freq_hz, d.freq_hz, cfg)?,
            velocity_mps: velocity_from_beats(u.freq_hz, d.freq_hz, cfg),
            amplitude: 0.5 * (u.magnitude + d.magnitude),
            snr_db: if floor > 0.0 {
                20.0 * (u.magnitude / floor).log10()
            } else {
                f64::INFINITY
            },
            beat_up_hz: u.freq_hz,
            beat_down_hz: d.freq_hz,
        });
    }

    if echoes.is_empty() {
        return Err(SdkError::NoDetections);
    }
    echoes.sort_by(|a, b| a.range_m.total_cmp(&b.range_m));
    Ok(echoes)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dsp::spectrum::spectrum;
    use crate::dsp::window::WindowKind;
    use crate::sim::Rng;

    fn pair_for(range_m: f64, v: f64, cfg: &SensorConfig) -> (Vec<f64>, Vec<f64>) {
        let n = cfg.fft_size;
        let fs = cfg.sample_rate_hz;
        let (f_up, f_down) = crate::chirp::beat_frequencies(range_m, v, cfg);
        let mut rng = Rng::new(4242);
        let mut gen = |f: f64| {
            (0..n)
                .map(|k| {
                    (2.0 * std::f64::consts::PI * f * k as f64 / fs).cos()
                        + 0.05 * rng.next_gaussian()
                })
                .collect::<Vec<f64>>()
        };
        (gen(f_up), gen(f_down))
    }

    #[test]
    fn recovers_range_and_velocity() {
        let cfg = SensorConfig::default();
        let (up_sig, down_sig) = pair_for(15.0, 2.5, &cfg);
        let up = spectrum(&up_sig, WindowKind::Hann, &cfg).unwrap();
        let down = spectrum(&down_sig, WindowKind::Hann, &cfg).unwrap();
        let echoes = process_chirp_pair(&up, &down, &cfg).unwrap();
        assert_eq!(echoes.len(), 1);
        let e = &echoes[0];
        assert!((e.range_m - 15.0).abs() < cfg.range_bin_m() * 2.0);
        assert!((e.velocity_mps - 2.5).abs() < cfg.velocity_bin_mps() * 4.0);
        assert!(e.snr_db > 20.0);
    }

    #[test]
    fn no_detections_is_error() {
        let cfg = SensorConfig::default();
        let zeros = vec![0.0; cfg.fft_size];
        let up = spectrum(&zeros, WindowKind::Hann, &cfg).unwrap();
        let down = spectrum(&zeros, WindowKind::Hann, &cfg).unwrap();
        assert!(matches!(
            process_chirp_pair(&up, &down, &cfg),
            Err(SdkError::NoDetections)
        ));
    }

    #[test]
    fn two_targets_are_separated() {
        let cfg = SensorConfig::default();
        let n = cfg.fft_size;
        let fs = cfg.sample_rate_hz;
        let (f1u, f1d) = crate::chirp::beat_frequencies(10.0, 0.0, &cfg);
        let (f2u, f2d) = crate::chirp::beat_frequencies(40.0, -1.0, &cfg);
        let mut rng = Rng::new(7);
        // Up signal carries both targets' up-beats; down signal their down-beats.
        let mut gen = |fa: f64, fb: f64| {
            (0..n)
                .map(|k| {
                    let t = k as f64 / fs;
                    (2.0 * std::f64::consts::PI * fa * t).cos()
                        + 0.6 * (2.0 * std::f64::consts::PI * fb * t).cos()
                        + 0.05 * rng.next_gaussian()
                })
                .collect::<Vec<f64>>()
        };
        let up = spectrum(&gen(f1u, f2u), WindowKind::Hann, &cfg).unwrap();
        let down = spectrum(&gen(f1d, f2d), WindowKind::Hann, &cfg).unwrap();
        let echoes = process_chirp_pair(&up, &down, &cfg).unwrap();
        assert_eq!(echoes.len(), 2);
        assert!((echoes[0].range_m - 10.0).abs() < 0.1);
        assert!((echoes[1].range_m - 40.0).abs() < 0.1);
        assert!(echoes[0].velocity_mps.abs() < 0.1);
        assert!((echoes[1].velocity_mps + 1.0).abs() < 0.1);
    }

    #[test]
    fn fast_closing_target_is_matched() {
        // 20 m at 10 m/s closing: f_d = 15.3 MHz, well separated from S*tau.
        let cfg = SensorConfig::default();
        let (up_sig, down_sig) = pair_for(20.0, 10.0, &cfg);
        let up = spectrum(&up_sig, WindowKind::Hann, &cfg).unwrap();
        let down = spectrum(&down_sig, WindowKind::Hann, &cfg).unwrap();
        let echoes = process_chirp_pair(&up, &down, &cfg).unwrap();
        assert_eq!(echoes.len(), 1);
        assert!((echoes[0].range_m - 20.0).abs() < 0.1);
        assert!((echoes[0].velocity_mps - 10.0).abs() < 0.1);
    }
}
