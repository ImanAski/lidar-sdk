//! # fmcw_lidar_sdk
//!
//! Commercial-grade DSP core, sensor simulation and hardware-abstraction
//! layer for Frequency-Modulated Continuous-Wave (FMCW) coherent LiDAR,
//! modeled on the large-scale 4D imaging focal-plane array sensor of
//! Settembrini et al., *Nature* **651**, 364-370 (2026).
//!
//! ## Pipeline
//!
//! ```text
//!  Scene + targets ──> ArraySimulator / MockSensor ──> FrameAcquisition
//!  (sim.rs,             (arraysim.rs, hal.rs)            (frame.rs)
//!   arraysim.rs)                    │
//!                                   v
//!                     DspEngine::process_frame  (rayon-parallel)
//!                       (engine.rs: window -> FFT -> peaks -> echoes)
//!                                   │
//!                                   v
//!                          PointCloud (pointcloud.rs)
//!                                   │
//!                                   v
//!                     export: PLY ascii/binary, CSV (export.rs)
//! ```
//!
//! Real hardware plugs in at the [`hal::FmcwSensor`] trait; everything
//! downstream of [`frame::FrameAcquisition`] is identical for simulation
//! and measurement.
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
//! - Analytical link budget / SNR model: [`snr`].
//!
//! ## Quick start
//!
//! ```
//! use fmcw_lidar_sdk::*;
//!
//! let cfg = SensorConfig::default();
//! let engine = DspEngine::new(cfg.clone(), dsp::WindowKind::Hann).unwrap();
//!
//! let mut scene = Scene::new();
//! scene.add(Target::new(12.0, 1.5, 0.4)); // 12 m, closing at 1.5 m/s, 40% reflectivity
//!
//! let sim = arraysim::ArraySimulator::new(cfg.clone()).unwrap();
//! let frame = sim.simulate_frame(
//!     &scene,
//!     &SimOptions::default(),
//!     86..90,
//!     174..178,
//!     0,
//! );
//! let cloud = engine.process_frame(&frame);
//! assert!(!cloud.is_empty());
//! for p in &cloud.points {
//!     assert!((p.z_m - 12.0).abs() < 0.2);
//! }
//! ```

#![warn(missing_docs)]
#![warn(clippy::all)]
#![forbid(unsafe_code)]

pub mod arraysim;
pub mod chirp;
pub mod config;
pub mod dsp;
pub mod engine;
pub mod error;
pub mod export;
pub mod frame;
pub mod hal;
pub mod pointcloud;
pub mod sim;
pub mod snr;

pub use arraysim::ArraySimulator;
pub use chirp::{beat_frequencies, range_from_beats, velocity_from_beats, Chirp, ChirpDirection};
pub use config::{ArrayConfig, LensConfig, SensorConfig, SPEED_OF_LIGHT};
pub use dsp::Echo;
pub use engine::DspEngine;
pub use error::{Result, SdkError};
pub use frame::{FrameAcquisition, PixelAcquisition};
pub use hal::{capture_frame, FmcwSensor, MockSensor};
pub use pointcloud::{build_cloud, echo_to_point, pixel_direction, Point, PointCloud};
pub use sim::{simulate_beat_signal, simulate_chirp_pair, Rng, Scene, SimOptions, Target};
pub use snr::{BeamGeometry, LinkBudget};
