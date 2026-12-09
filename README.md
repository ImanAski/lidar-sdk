# fmcw_lidar_sdk

A Rust SDK for **Frequency-Modulated Continuous-Wave (FMCW) coherent LiDAR**:
DSP core, sensor simulation, and a hardware-abstraction layer, modeled on the
large-scale coherent 4D imaging focal-plane-array (FPA) sensor of
Settembrini et al., *"A large-scale coherent 4D imaging sensor"*,
**Nature 651, 364–370 (2026)** (Pointcloud GmbH).

The SDK implements the full measurement chain of the paper's system —
chirp generation model, heterodyne beat-signal simulation, windowed-FFT
detection, up/down-chirp combination into **range, radial velocity,
amplitude and SNR per pixel**, point-cloud assembly through the imaging
optics, and an analytical link-budget model for range planning.

```
Scene + targets ──> ArraySimulator / MockSensor ──> FrameAcquisition
                       (sim / HAL)                     │
                                                      v
                          DspEngine::process_frame  (rayon-parallel)
                            window -> FFT -> peaks -> echoes
                                                      │
                                                      v
                                      PointCloud (x, y, z, v, intensity)
                                                      │
                                                      v
                                  export: PLY (ascii/binary), CSV
```

## Features

- **DSP core** (`dsp`): Hann/Hamming/Blackman windowing, one-sided FFT
  spectra (rustfft), robust noise-floor estimation, peak detection with
  parabolic sub-bin interpolation, amplitude-matched up/down pairing,
  coherent & incoherent chirp averaging.
- **Reusable engine** (`engine`): `DspEngine` caches window coefficients and
  FFT plans; `process_frame` parallelizes across pixels with rayon.
- **Sensor simulation** (`sim`, `arraysim`): deterministic (seeded) beat-signal
  simulation with Doppler, multi-target scenes, and per-pixel target incidence
  (direction + transverse extent → coverage) over array regions.
- **Hardware abstraction** (`hal`): `FmcwSensor` trait (steer + acquire) with a
  `MockSensor` implementation; `capture_frame` drives any sensor through the
  same pipeline used for simulation, so application code is hardware-agnostic.
- **Link budget / SNR model** (`snr`): the paper's Methods equations (1)–(7) —
  received power, beat current, shot noise, shot-limited and amplifier-limited
  SNR, and the SNR penalty from the shot-to-amplifier noise ratio κ.
- **Configuration persistence** (`config`): serde-JSON sensor configurations
  for calibrated settings; validated derived quantities (range/velocity
  resolution, FOV, angular resolution, max unambiguous range).
- **Export** (`export`): ASCII PLY, binary little-endian PLY, CSV with pixel
  provenance.
- **Zero `unsafe`** (`#![forbid(unsafe_code)]`), documented public API,
  unit/integration/doc tests, criterion benchmarks, CI on Linux and Windows.

## Installation

```toml
[dependencies]
fmcw_lidar_sdk = "0.2"
```

Requires Rust 1.80+. Only runtime dependencies: `rustfft`, `num-complex`,
`thiserror`, `serde`, `serde_json`, `rayon`.

## Quick start

```rust
use fmcw_lidar_sdk::*;

let cfg = SensorConfig::default(); // paper parameters (see below)
let engine = DspEngine::new(cfg.clone(), dsp::WindowKind::Hann).unwrap();

// One pixel, one target: 12 m, closing at 1.5 m/s, 40% reflectivity.
let mut scene = Scene::new();
scene.add(Target::new(12.0, 1.5, 0.4));
let (up, down) = simulate_chirp_pair(&scene, &cfg, &SimOptions::default());

let echoes = engine.process_chirp_pair(&up, &down).unwrap();
println!("{:.3} m @ {:+.3} m/s", echoes[0].range_m, echoes[0].velocity_mps);
```

Array-level capture and point-cloud export:

```rust
use fmcw_lidar_sdk::*;

let cfg = SensorConfig::default();
let mut scene = Scene::new();
scene.add(Target { range_m: 15.0, extent_m: 2.0, reflectivity: 0.5, ..Default::default() });

let mut sensor = MockSensor::new(cfg.clone(), scene, SimOptions::default()).unwrap();
let frame = capture_frame(&mut sensor, 72..104, 144..208, 0).unwrap();

let engine = DspEngine::new(cfg, dsp::WindowKind::Hann).unwrap();
let cloud = engine.process_frame(&frame);
export::write_ply_binary(&cloud, "frame.ply").unwrap();
```

Run the bundled examples:

```
cargo run --example single_pixel   # minimal one-pixel chain
cargo run --example array_frame    # 2048-pixel frame via HAL -> PLY + CSV
cargo run --example snr_budget     # analytical range planning (paper model)
```

## Default sensor parameters (paper operating point)

| Parameter | Value | Parameter | Value |
|---|---|---|---|
| Wavelength | 1310 nm | Array | 352 × 176 pixels |
| Chirp bandwidth | 6 GHz | Pixel pitch | 53 µm |
| Chirp duration | 32 µs up + 32 µs down | Lens focal length | 35 mm |
| Sample rate | 256 MSPS | FOV (H × V) | ≈ 29.9° × 15.2° |
| FFT size | 8192 | Angular resolution | ≈ 0.087° |
| Range resolution | c/2B ≈ 25 mm | Velocity resolution | λ/2T ≈ 20.5 mm/s |
| Max unambiguous range | ≈ 102 m | Detection threshold | 4× mean noise |

With these parameters one FFT bin equals exactly one range-resolution cell
(256 MSPS × 32 µs = 8192 samples).

## Physics

For a target at range `R` with radial velocity `v` (positive = closing),
round-trip delay `τ = 2R/c` and Doppler `f_d = 2v/λ`:

- Up-chirp beat: `f_up = S·τ + f_d`, down-chirp beat: `f_down = S·τ − f_d`
  with chirp slope `S = B/T`.
- Range: `R = c·T·(f_up + f_down) / (4B)`.
- Velocity: `v = λ·(f_up − f_down) / 4`.

Because the up/down beats sit at *different* frequencies (separated by
`2·f_d`), peak pairing uses amplitude similarity plus physical bounds
(Nyquist range, `|v| ≤ λ·fs/8`) rather than frequency proximity — see
`src/dsp/combine.rs`. The standard-regime assumption `S·τ > f_d` applies
(targets not simultaneously very close and very fast); it is documented and
enforced by the velocity bound.

## Simulation vs. hardware

Everything downstream of `FrameAcquisition` is identical for simulated and
real data. To support a physical sensor, implement `hal::FmcwSensor`
(`config`, `channel_count`, `steer`, `acquire_chirp_pair`) around your DAC /
ADC / switch-tree driver; `capture_frame` + `DspEngine` then work unchanged.
`MockSensor` (8 channels, as in the paper's RFSoC readout) is the reference
implementation and keeps CI hardware-free.

## Link-budget model

`snr::LinkBudget` implements the paper's SNR model (Methods, eqs. 1–7) with
defaults at the paper's operating point (P_TX 178 µW, P_LO 10.1 µW,
η_p 0.23, R_PD 0.95 A/W, κ 0.62). It reproduces the paper's −5.6 dB SNR
penalty at κ = 0.62 and supports range planning:

```rust
use fmcw_lidar_sdk::snr::LinkBudget;
let lb = LinkBudget::default();
println!("SNR at 25 m: {:.1} dB", lb.snr_db(25.0));
```

Note: the ρ(π) target-reflectivity convention follows
`snr::lambertian_rho_pi`; absolute detection-range predictions are planning
estimates, not guarantees (the paper's 65 m figure used coherent averaging of
multiple chirps and specialized targets).

## Performance

`cargo bench` runs criterion benchmarks for the hot paths (8192-point
spectrum, chirp-pair processing, 16/128/512-pixel parallel frames).
`DspEngine` reuses FFT plans and thread-local scratch buffers; frames are
processed in parallel via rayon.

## Repository layout

```
src/
  lib.rs        crate docs + re-exports
  config.rs     SensorConfig / ArrayConfig / LensConfig + JSON persistence
  chirp.rs      chirp model, DDS IQ drive, beat/range/velocity math
  dsp/          window, spectrum, detect, combine (Echo), averaging
  engine.rs     DspEngine (cached plans, rayon process_frame)
  frame.rs      PixelAcquisition / FrameAcquisition data contract
  sim.rs        Scene/Target/Rng + beat-signal simulation
  arraysim.rs   per-pixel incidence + frame simulation
  hal.rs        FmcwSensor trait, MockSensor, capture_frame
  pointcloud.rs pixel -> (az, el) -> XYZ + velocity + intensity
  export.rs     PLY ascii/binary, CSV
  snr.rs        link-budget / SNR model (paper eqs. 1-7)
  error.rs      SdkError (thiserror)
examples/       single_pixel, array_frame, snr_budget
benches/        criterion DSP benchmarks
tests/          end-to-end pipeline tests
research/       reference paper (PDF)
```

## Development

```
cargo fmt --all --check
cargo clippy --all-targets -- -D warnings
cargo test --all-targets
cargo test --doc
cargo bench
```

CI (GitHub Actions) runs all of the above on Ubuntu and Windows.

## Roadmap

- [ ] f32 fast path / SIMD spectrum kernels
- [ ] Chirp nonlinearity and laser phase-noise models in simulation
- [ ] Per-pixel calibration (range/velocity offsets, I/Q imbalance) API
- [ ] Multi-frame tracking and motion-compensated averaging
- [ ] PCD export, ROS 2 message bridge
- [ ] Real-hardware drivers behind `hal::FmcwSensor` (RFSoC, eval boards)
- [ ] `no_std`-compatible DSP subset for firmware targets

## License

Licensed under either of [MIT](LICENSE-MIT) or [Apache-2.0](LICENSE-APACHE)
at your option.

### Reference

F. F. Settembrini, A. C. Gungor, A. Forrer, S. A. Fortune, et al.,
"A large-scale coherent 4D imaging sensor", *Nature* **651**, 364–370 (2026).
https://doi.org/10.1038/s41586-026-10183-6