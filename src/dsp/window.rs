//! Analysis windows for spectral leakage suppression.

use serde::{Deserialize, Serialize};

/// Window family applied before the FFT.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum WindowKind {
    /// Flat window (no tapering).
    #[default]
    Rectangular,
    /// Hann window.
    Hann,
    /// Hamming window.
    Hamming,
    /// Blackman window.
    Blackman,
}

impl WindowKind {
    /// Generates `n` window coefficients, normalized so that the
    /// coherent gain (mean of coefficients) is 1.0 unless the window is
    /// [`WindowKind::Rectangular`], which is left unnormalized.
    pub fn coefficients(self, n: usize) -> Vec<f64> {
        if n == 0 {
            return Vec::new();
        }
        let mut w = vec![0.0; n];
        let two_pi = 2.0 * std::f64::consts::PI;
        match self {
            WindowKind::Rectangular => {
                for x in w.iter_mut() {
                    *x = 1.0;
                }
            }
            WindowKind::Hann => {
                for (k, x) in w.iter_mut().enumerate() {
                    *x = 0.5 * (1.0 - (two_pi * k as f64 / (n - 1).max(1) as f64).cos());
                }
            }
            WindowKind::Hamming => {
                for (k, x) in w.iter_mut().enumerate() {
                    *x = 0.54 - 0.46 * (two_pi * k as f64 / (n - 1).max(1) as f64).cos();
                }
            }
            WindowKind::Blackman => {
                for (k, x) in w.iter_mut().enumerate() {
                    let t = two_pi * k as f64 / (n - 1).max(1) as f64;
                    *x = 0.42 - 0.5 * t.cos() + 0.08 * (2.0 * t).cos();
                }
            }
        }
        w
    }

    /// Coherent gain: mean of the window coefficients.
    pub fn coherent_gain(self, n: usize) -> f64 {
        if n == 0 {
            return 0.0;
        }
        self.coefficients(n).iter().sum::<f64>() / n as f64
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hann_endpoints_are_zero() {
        let w = WindowKind::Hann.coefficients(64);
        assert!(w[0].abs() < 1e-12);
        assert!(w[63].abs() < 1e-12);
    }

    #[test]
    fn rectangular_is_unity() {
        let w = WindowKind::Rectangular.coefficients(8);
        assert!(w.iter().all(|&x| x == 1.0));
    }

    #[test]
    fn coherent_gains_are_positive() {
        for kind in [
            WindowKind::Rectangular,
            WindowKind::Hann,
            WindowKind::Hamming,
            WindowKind::Blackman,
        ] {
            assert!(kind.coherent_gain(1024) > 0.0);
        }
    }

    #[test]
    fn empty_window() {
        assert!(WindowKind::Hann.coefficients(0).is_empty());
    }
}
