//! Sensor and scene simulation: generates the heterodyne beat signals a
//! coherent FMCW pixel would digitize, including Doppler, multiple targets,
//! and additive receiver noise. No hardware required.
//!
//! For array-level simulation (per-pixel target incidence over a region of
//! the focal plane), see [`crate::arraysim`].

use serde::{Deserialize, Serialize};

use crate::chirp::ChirpDirection;
use crate::config::SensorConfig;

/// Deterministic 64-bit PRNG (xorshift64*), so simulations and tests
/// are reproducible without pulling in a random-number crate.
#[derive(Debug, Clone)]
pub struct Rng {
    state: u64,
}

impl Rng {
    /// Creates an RNG from a non-zero seed.
    pub fn new(seed: u64) -> Self {
        Self {
            state: if seed == 0 {
                0x9E37_79B9_7F4A_7C15
            } else {
                seed
            },
        }
    }

    /// Next raw u64.
    pub fn next_u64(&mut self) -> u64 {
        let mut x = self.state;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.state = x;
        x.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    /// Uniform float in `[0, 1)`.
    pub fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }

    /// Standard normal sample (Box-Muller).
    pub fn next_gaussian(&mut self) -> f64 {
        let u1 = self.next_f64().max(f64::EPSILON);
        let u2 = self.next_f64();
        (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
    }
}

impl Default for Rng {
    fn default() -> Self {
        Self::new(0x1DE9_B667)
    }
}

/// A single target in the simulated scene.
///
/// Pixel-level simulation only uses [`Target::range_m`],
/// [`Target::radial_velocity_mps`], [`Target::reflectivity`] and
/// [`Target::phase_rad`]. The direction and extent fields drive the
/// per-pixel incidence model in [`crate::arraysim`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Target {
    /// Range from the sensor in meters.
    pub range_m: f64,
    /// Radial velocity in m/s (positive = closing on the sensor).
    pub radial_velocity_mps: f64,
    /// Lambertian-like reflectivity in `(0, 1]`; beat amplitude scales
    /// with `sqrt(reflectivity)` per the heterodyne power law.
    pub reflectivity: f64,
    /// Azimuth of the target direction from the optical axis, radians
    /// (positive = toward increasing pixel column).
    pub az_rad: f64,
    /// Elevation of the target direction from the optical axis, radians
    /// (positive = toward increasing pixel row).
    pub el_rad: f64,
    /// Transverse physical extent in meters; 0 models a point target.
    /// Sets the angular radius `extent / (2 * range)` used for per-pixel
    /// coverage in [`crate::arraysim`].
    pub extent_m: f64,
    /// Fixed beat phase in radians. Held constant across chirps so that
    /// coherent averaging behaves as in the real system (same laser,
    /// stable phase reference).
    pub phase_rad: f64,
}

impl Target {
    /// Creates a point target at `range_m` with the given velocity and
    /// reflectivity, on the optical axis with zero phase.
    pub fn new(range_m: f64, radial_velocity_mps: f64, reflectivity: f64) -> Self {
        Self {
            range_m,
            radial_velocity_mps,
            reflectivity,
            ..Default::default()
        }
    }

    /// Angular radius subtended by the target's transverse extent, radians:
    /// `atan(extent / (2 * range))`.
    pub fn angular_radius_rad(&self) -> f64 {
        if self.range_m <= 0.0 {
            return 0.0;
        }
        (self.extent_m / (2.0 * self.range_m)).atan()
    }
}

/// A scene: a list of targets observed by one pixel (or channel).
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Scene {
    /// Targets in the field of view of the simulated pixel.
    pub targets: Vec<Target>,
}

impl Scene {
    /// Creates an empty scene.
    pub fn new() -> Self {
        Self::default()
    }

    /// Adds a target.
    pub fn add(&mut self, target: Target) -> &mut Self {
        self.targets.push(target);
        self
    }
}

/// Simulation options for signal generation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SimOptions {
    /// Beat amplitude produced by a unit-reflectivity target (before
    /// noise), in ADC full-scale-ish units.
    pub amplitude: f64,
    /// Standard deviation of additive white Gaussian receiver noise
    /// (thermal + ADC; shot noise can be folded in here).
    pub noise_sigma: f64,
    /// RNG seed for the noise realization.
    pub seed: u64,
}

impl Default for SimOptions {
    fn default() -> Self {
        Self {
            amplitude: 1.0,
            noise_sigma: 0.1,
            seed: 42,
        }
    }
}

/// Simulates the digitized beat signal for one chirp direction.
///
/// For each target the heterodyne tone
/// `A * cos(2*pi*f_beat*t + phase)` is summed, with
/// `f_beat = S*tau + f_d` (up) or `f_d - S*tau` (down, signed; the
/// magnitude spectrum is unaffected by the sign), then Gaussian noise
/// of sigma `SimOptions::noise_sigma` is added.
pub fn simulate_beat_signal(
    scene: &Scene,
    direction: ChirpDirection,
    cfg: &SensorConfig,
    opts: &SimOptions,
) -> Vec<f64> {
    cfg.validate()
        .expect("sensor config must be valid to simulate");
    let n = cfg.fft_size;
    let fs = cfg.sample_rate_hz;
    let s = cfg.chirp_slope_hz_per_s();
    let mut rng = Rng::new(opts.seed ^ (direction.sign() as u64));
    let mut out = vec![0.0; n];

    for target in &scene.targets {
        let tau = cfg.delay_s(target.range_m);
        let f_d = cfg.doppler_hz(target.radial_velocity_mps);
        let f_beat = match direction {
            ChirpDirection::Up => s * tau + f_d,
            ChirpDirection::Down => f_d - s * tau,
        };
        let amp = opts.amplitude * target.reflectivity.sqrt();
        for (k, sample) in out.iter_mut().enumerate() {
            let t = k as f64 / fs;
            *sample += amp * (2.0 * std::f64::consts::PI * f_beat * t + target.phase_rad).cos();
        }
    }

    if opts.noise_sigma > 0.0 {
        for sample in out.iter_mut() {
            *sample += opts.noise_sigma * rng.next_gaussian();
        }
    }
    out
}

/// Simulates a full up + down chirp pair for one pixel.
pub fn simulate_chirp_pair(
    scene: &Scene,
    cfg: &SensorConfig,
    opts: &SimOptions,
) -> (Vec<f64>, Vec<f64>) {
    let up = simulate_beat_signal(scene, ChirpDirection::Up, cfg, opts);
    let down = simulate_beat_signal(scene, ChirpDirection::Down, cfg, opts);
    (up, down)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rng_is_deterministic() {
        let mut a = Rng::new(1234);
        let mut b = Rng::new(1234);
        for _ in 0..100 {
            assert_eq!(a.next_u64(), b.next_u64());
        }
        assert_ne!(Rng::new(1).next_u64(), Rng::new(2).next_u64());
    }

    #[test]
    fn gaussian_moments() {
        let mut rng = Rng::new(7);
        let n = 100_000;
        let samples: Vec<f64> = (0..n).map(|_| rng.next_gaussian()).collect();
        let mean = samples.iter().sum::<f64>() / n as f64;
        let var = samples.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (n - 1) as f64;
        assert!(mean.abs() < 0.02);
        assert!((var - 1.0).abs() < 0.05);
    }

    #[test]
    fn simulated_tone_matches_beat_model() {
        let cfg = SensorConfig::default();
        let mut scene = Scene::new();
        scene.add(Target {
            range_m: 20.0,
            radial_velocity_mps: 0.0,
            reflectivity: 1.0,
            ..Default::default()
        });
        let opts = SimOptions {
            noise_sigma: 0.0,
            ..Default::default()
        };
        let sig = simulate_beat_signal(&scene, ChirpDirection::Up, &cfg, &opts);
        // 20 m static -> 25 MHz beat; first samples of a cosine start at 1.
        assert!((sig[0] - 1.0).abs() < 1e-12);
        // Peak of the magnitude spectrum lands near the model frequency.
        let spec = crate::dsp::spectrum(&sig, crate::dsp::WindowKind::Hann, &cfg).unwrap();
        let (peak_bin, _) = spec
            .magnitudes
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.partial_cmp(b.1).unwrap())
            .unwrap();
        let expected_bin = 25e6 / cfg.freq_resolution_hz();
        assert!((peak_bin as f64 - expected_bin).abs() < 2.0);
    }

    #[test]
    fn reflectivity_scales_amplitude_as_sqrt() {
        let cfg = SensorConfig::default();
        let opts = SimOptions {
            noise_sigma: 0.0,
            amplitude: 2.0,
            seed: 1,
        };
        let mut bright = Scene::new();
        bright.add(Target {
            range_m: 10.0,
            radial_velocity_mps: 0.0,
            reflectivity: 1.0,
            ..Default::default()
        });
        let mut dim = Scene::new();
        dim.add(Target {
            range_m: 10.0,
            radial_velocity_mps: 0.0,
            reflectivity: 0.25,
            ..Default::default()
        });
        let a = simulate_beat_signal(&bright, ChirpDirection::Up, &cfg, &opts);
        let b = simulate_beat_signal(&dim, ChirpDirection::Up, &cfg, &opts);
        assert!((a[0] / b[0] - 2.0).abs() < 1e-9); // sqrt(1)/sqrt(0.25) = 2
    }
}
