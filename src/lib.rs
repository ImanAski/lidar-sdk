//! # fmcw_lidar_sdk
//!
//! DSP core and sensor simulation for Frequency-Modulated Continuous-Wave
//! (FMCW) coherent LiDAR, modeled on the large-scale 4D imaging focal-plane
//! array sensor of Settembrini et al., *Nature* **651**, 364-370 (2026).
//!
//! ## Pipeline
//!
//! ```text
//! Scene + targets ──> simulate_chirp_pair ──> up/down beat signals
//!                        (sim.rs)                 │
//!                                                  v
//!   window ──> FFT ──> find_peaks ──> process_chirp_pair ──> Echo
//!  (dsp)      (dsp)     (dsp/detect)      (dsp/combine)   range, velocity,
//!                                                  │       amplitude, SNR
//!                                                  v
//!                                    echo_to_point / build_cloud
//!                                         (pointcloud.rs)
//! ```
//!
//! ## Key physics (default config = paper parameters)
//!
//! - Chirp: 6 GHz bandwidth over 32 us up + 32 us down, slope
//!   `S = B/T = 1.875e14 Hz/s`.
//! - Beat frequencies: `f_up = S*tau + f_d`, `f_down = S*tau - f_d` with
//!   `tau = 2R/c` and Doppler `f_d = 2v/lambda`.
//! - Range `R = c*T*(f_up + f_down)/(4B)`; resolution `c/(2B) = 25 mm`.
//! - Velocity `v = lambda*(f_up - f_down)/4`; resolution `lambda/(2T)`.
//! - 256 MSPS acquisition, 8192-point FFT: one bin = one range cell.

#![warn(missing_docs)]
#![warn(clippy::all)]

pub mod chirp;
pub mod config;
pub mod dsp;
pub mod error;
pub mod pointcloud;
pub mod sim;

pub use chirp::{beat_frequencies, range_from_beats, velocity_from_beats, Chirp, ChirpDirection};
pub use config::{ArrayConfig, LensConfig, SensorConfig, SPEED_OF_LIGHT};
pub use dsp::Echo;
pub use error::{Result, SdkError};
pub use pointcloud::{build_cloud, echo_to_point, pixel_direction, Point, PointCloud};
pub use sim::{simulate_beat_signal, simulate_chirp_pair, Rng, Scene, SimOptions, Target};
