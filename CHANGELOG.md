# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.2.0]

### Added

- `DspEngine`: reusable, `Send + Sync` DSP pipeline caching window
  coefficients and FFT plan; `process_frame` parallelizes across pixels
  with rayon (src/engine.rs).
- `frame` module: `PixelAcquisition` / `FrameAcquisition` data contract
  between acquisition sources and the engine.
- `hal` module: `FmcwSensor` trait (steer + chirp-synchronous acquire),
  `MockSensor` (8 simulated channels), and `capture_frame` driver loop.
- `arraysim` module: array-level simulation with per-pixel target
  incidence (direction + transverse extent → coverage model) and
  `simulate_frame`.
- `Target` extended with `az_rad`, `el_rad`, `extent_m` and `Default`;
  `Target::new` constructor.
- `snr` module: analytical link-budget / SNR model implementing the
  paper's Methods equations (1)–(7), including `BeamGeometry`,
  `lambertian_rho_pi`, and the −5.6 dB penalty at κ = 0.62.
- `export` module: ASCII PLY, binary little-endian PLY, and CSV writers
  with pixel provenance.
- serde serialization for `SensorConfig`, `ArrayConfig`, `LensConfig`,
  `WindowKind`, `Target`, `Scene`, `SimOptions`, `LinkBudget`; JSON
  load/save helpers on `SensorConfig`.
- Examples: `single_pixel`, `array_frame`, `snr_budget`.
- Criterion benchmarks: `benches/dsp.rs` (spectrum, chirp pair, 16/128/512
  pixel frames).
- `thiserror`-based `SdkError` with `Io` and `Json` variants.
- README, CHANGELOG, MIT/Apache-2.0 dual license, GitHub Actions CI
  (fmt + clippy + test + doc on Ubuntu and Windows), `rust-toolchain.toml`.
- `#![forbid(unsafe_code)]`.

### Changed

- **Breaking**: `process_chirp_pair` no longer takes a
  `match_tolerance_bins` argument. Up/down peak pairing now matches on
  amplitude similarity with physical bounds (Nyquist range,
  `|v| <= λ·fs/8`) because the up/down beat peaks sit at `Sτ ± f_d`,
  i.e. at different frequencies.
- **Breaking**: `pointcloud::process_pixel` and `MockSensor`/`capture_frame`
  signatures adjusted for the new pairing and the `FrameAcquisition`
  contract.
- `spectrum_core` (crate-internal) reuses thread-local scratch buffers,
  enabling zero-reallocation parallel spectra.

## [0.1.0]

### Added

- Initial DSP core and sensor simulation for FMCW coherent LiDAR, modeled
  on Settembrini et al., Nature 651, 364–370 (2026):
  - `config`: paper-default sensor parameters with derived resolution,
    FOV and max-range helpers.
  - `chirp`: linear-FM up/down chirp model, DDS IQ drive generation,
    beat-frequency / range / velocity math.
  - `dsp`: windowing, FFT spectra, noise-floor peak detection with
    parabolic interpolation, up/down combination into echoes, coherent
    and incoherent averaging.
  - `sim`: deterministic scene and beat-signal simulation (Doppler,
    multi-target, Gaussian receiver noise).
  - `pointcloud`: pinhole lens model mapping pixels to 3D positions with
    velocity and intensity.
  - `simulate_scene` example writing an ASCII PLY.
- 44 unit and integration tests.