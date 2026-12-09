//! Analytical link-budget and SNR model from the paper's Methods section
//! ("SNR model", equations 1-7). Use it for range planning, lens selection
//! and sensor sizing without running a simulation.
//!
//! Model chain:
//! 1. Received power (eq. 1): `PRX = eta_p * rho(pi) * PTX * lambda^2 / (pi * w(z)^2)`
//!    with `w(z)` the Gaussian beam radius at range `z`.
//! 2. Beat current (eq. 2): `<I> = 2 * RPD * PLO * PRX`.
//! 3. Shot noise (eq. 3): `<I_shot>^2 = 2 q RPD PLO Be`.
//! 4. Shot-limited SNR (eq. 4): `SNR_SN = 2 * RPD * PRX * T / q = 2N`
//!    with `N` the detected photoelectrons.
//! 5. Total SNR with amplifier noise (eq. 5): `SNR = SNR_SN / (1 + 1/kappa^2)`.
//! 6. Noise ratio (eq. 6): `kappa^2 = <I_shot>^2 / <I_amp>^2`.
//! 7. SNR penalty (eq. 7): `10 log10(1 / (1 + 1/kappa^2))` in dB.

use serde::{Deserialize, Serialize};

/// Elementary charge, C.
pub const ELECTRON_CHARGE_C: f64 = 1.602_176_634e-19;

/// Gaussian beam propagation geometry (paper Extended Data Fig. 4 model).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct BeamGeometry {
    /// Beam waist radius `w0` in meters.
    pub waist_m: f64,
    /// Rayleigh range `zR` in meters.
    pub rayleigh_m: f64,
    /// Waist position along the optical axis, meters from the sensor
    /// (0 places the waist at the output aperture).
    pub waist_position_m: f64,
}

impl BeamGeometry {
    /// Beam radius `w(z) = w0 * sqrt(1 + ((z - z_waist) / zR)^2)`.
    pub fn radius_at(&self, z_m: f64) -> f64 {
        let rel = (z_m - self.waist_position_m) / self.rayleigh_m;
        self.waist_m * (1.0 + rel * rel).sqrt()
    }
}

/// Inverse-steradian power reflectivity of a Lambertian target with the
/// given fractional reflectivity: `rho(pi) = reflectivity / pi`.
pub fn lambertian_rho_pi(reflectivity: f64) -> f64 {
    reflectivity / std::f64::consts::PI
}

/// Full coherent-FMCW link budget.
///
/// Defaults reproduce the paper's operating point: `PTX = 178 uW`,
/// `PLO = 10.1 uW`, `eta_p = 0.23`, `RPD = 0.95 A/W`, `kappa = 0.62`,
/// `T = 32 us`, microlens-corrected beam (waist 1.31 mm at 11.1 m,
/// Rayleigh range 4.1 m).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LinkBudget {
    /// Transmitted optical power per pixel at the target, W (paper: 178 uW).
    pub p_tx_w: f64,
    /// Total optical efficiency: lens, directional and grating coupler
    /// losses (paper: 0.23).
    pub eta_p: f64,
    /// Inverse-steradian power reflectivity of the reference target;
    /// use [`lambertian_rho_pi`] for Lambertian targets.
    pub rho_pi: f64,
    /// Center wavelength, m.
    pub wavelength_m: f64,
    /// Emitted beam geometry.
    pub beam: BeamGeometry,
    /// Local-oscillator optical power per pixel, W (paper: 10.1 uW).
    pub p_lo_w: f64,
    /// Balanced photodetector responsivity, A/W (paper: 0.95).
    pub responsivity_a_per_w: f64,
    /// Integration (chirp) time, s.
    pub integration_s: f64,
    /// Noise-equivalent bandwidth of the detection chain, Hz.
    pub noise_bandwidth_hz: f64,
    /// Shot-to-amplifier noise magnitude ratio kappa (paper: 0.62).
    pub kappa: f64,
}

impl Default for LinkBudget {
    fn default() -> Self {
        Self {
            p_tx_w: 178e-6,
            eta_p: 0.23,
            rho_pi: lambertian_rho_pi(0.20),
            wavelength_m: 1310e-9,
            beam: BeamGeometry {
                waist_m: 1.31e-3,
                rayleigh_m: 4.1,
                waist_position_m: 11.1,
            },
            p_lo_w: 10.1e-6,
            responsivity_a_per_w: 0.95,
            integration_s: 32e-6,
            noise_bandwidth_hz: 128e6,
            kappa: 0.62,
        }
    }
}

impl LinkBudget {
    /// Equation 1: received target power `PRX` at range `z`, W.
    pub fn received_power(&self, z_m: f64) -> f64 {
        let w = self.beam.radius_at(z_m);
        self.eta_p * self.rho_pi * self.p_tx_w * self.wavelength_m.powi(2)
            / (std::f64::consts::PI * w * w)
    }

    /// Equation 2: mean beat (target) current `<I>`, A.
    pub fn beat_current(&self, z_m: f64) -> f64 {
        2.0 * self.responsivity_a_per_w * self.p_lo_w * self.received_power(z_m)
    }

    /// Equation 3: shot-noise current magnitude `sqrt(2 q RPD PLO Be)`, A.
    pub fn shot_noise_a(&self) -> f64 {
        (2.0 * ELECTRON_CHARGE_C
            * self.responsivity_a_per_w
            * self.p_lo_w
            * self.noise_bandwidth_hz)
            .sqrt()
    }

    /// Detected photoelectrons `N = RPD * PRX * T / q` in the integration time.
    pub fn photoelectrons(&self, z_m: f64) -> f64 {
        self.responsivity_a_per_w * self.received_power(z_m) * self.integration_s
            / ELECTRON_CHARGE_C
    }

    /// Equation 4: shot-noise-limited SNR `= 2N`.
    pub fn snr_shot_limited(&self, z_m: f64) -> f64 {
        2.0 * self.photoelectrons(z_m)
    }

    /// Equation 5: total SNR including amplifier (thermal) noise.
    pub fn snr(&self, z_m: f64) -> f64 {
        self.snr_shot_limited(z_m) / (1.0 + 1.0 / self.kappa.powi(2))
    }

    /// Equation 5 as dB: `10 log10(SNR)`.
    pub fn snr_db(&self, z_m: f64) -> f64 {
        10.0 * self.snr(z_m).log10()
    }

    /// Equation 7: SNR penalty versus the shot-noise limit, dB
    /// (paper: -5.6 dB at kappa = 0.62).
    pub fn snr_penalty_db(&self) -> f64 {
        10.0 * (1.0 / (1.0 + 1.0 / self.kappa.powi(2))).log10()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn paper_snr_penalty() {
        let lb = LinkBudget::default();
        // kappa = 0.62 -> -5.6 dB (paper Fig. 4c).
        assert!(
            (lb.snr_penalty_db() - (-5.6)).abs() < 0.1,
            "got {}",
            lb.snr_penalty_db()
        );
    }

    #[test]
    fn beam_radius_extremes() {
        let beam = BeamGeometry {
            waist_m: 1.31e-3,
            rayleigh_m: 4.1,
            waist_position_m: 11.1,
        };
        assert!((beam.radius_at(11.1) - 1.31e-3).abs() < 1e-12);
        // At one Rayleigh range from the waist: w = sqrt(2) * w0.
        assert!((beam.radius_at(11.1 + 4.1) - 1.31e-3 * 2.0f64.sqrt()).abs() < 1e-9);
        // Symmetric about the waist.
        assert!((beam.radius_at(7.0) - beam.radius_at(15.2)).abs() < 1e-9);
    }

    #[test]
    fn snr_decreases_beyond_focus() {
        let lb = LinkBudget::default();
        let at_focus = lb.snr_db(11.1);
        let near = lb.snr_db(7.0);
        let far = lb.snr_db(40.0);
        assert!(at_focus > near);
        assert!(near > far);
    }

    #[test]
    fn shot_limited_snr_equals_two_photoelectrons() {
        let lb = LinkBudget::default();
        let z = 7.2;
        assert!((lb.snr_shot_limited(z) - 2.0 * lb.photoelectrons(z)).abs() < 1e-9);
    }

    #[test]
    fn paper_scale_snr_at_7m() {
        // Order-of-magnitude sanity: the paper's Fig. ED4c shows single-shot
        // SNR of roughly 10-25 dB for 20% reflectivity targets within ~17 m.
        let lb = LinkBudget::default();
        let snr = lb.snr_db(7.2);
        assert!(snr > 5.0 && snr < 40.0, "SNR at 7.2 m = {snr} dB");
    }

    #[test]
    fn lambertian_reflectivity_mapping() {
        assert!((lambertian_rho_pi(0.20) - 0.20 / std::f64::consts::PI).abs() < 1e-15);
    }

    #[test]
    fn shot_noise_positive_and_finite() {
        let lb = LinkBudget::default();
        let i_shot = lb.shot_noise_a();
        assert!(i_shot > 0.0 && i_shot.is_finite());
    }
}
