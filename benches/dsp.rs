//! Criterion benchmarks for the DSP hot paths.
//!
//! Run with: `cargo bench`

use criterion::{black_box, criterion_group, criterion_main, BenchmarkId, Criterion};
use fmcw_lidar_sdk::*;

fn tone(freq_hz: f64, n: usize, fs: f64, noise: f64, seed: u64) -> Vec<f64> {
    let mut rng = Rng::new(seed);
    (0..n)
        .map(|k| {
            (2.0 * std::f64::consts::PI * freq_hz * k as f64 / fs).cos()
                + noise * rng.next_gaussian()
        })
        .collect()
}

fn dsp_benchmarks(c: &mut Criterion) {
    let cfg = SensorConfig::default();
    let engine = DspEngine::new(cfg.clone(), dsp::WindowKind::Hann).unwrap();
    let sig = tone(25e6, cfg.fft_size, cfg.sample_rate_hz, 0.05, 1);

    let mut group = c.benchmark_group("dsp");
    group.bench_function("spectrum_8192", |b| {
        b.iter(|| engine.spectrum(black_box(&sig)).unwrap())
    });
    let down = tone(24e6, cfg.fft_size, cfg.sample_rate_hz, 0.05, 2);
    group.bench_function("process_chirp_pair", |b| {
        b.iter(|| {
            engine
                .process_chirp_pair(black_box(&sig), black_box(&down))
                .unwrap()
        })
    });
    group.finish();
}

fn frame_benchmarks(c: &mut Criterion) {
    let cfg = SensorConfig::default();
    let engine = DspEngine::new(cfg.clone(), dsp::WindowKind::Hann).unwrap();
    let mut scene = Scene::new();
    scene.add(Target {
        range_m: 15.0,
        reflectivity: 0.5,
        extent_m: 2.0,
        ..Default::default()
    });
    let sim = ArraySimulator::new(cfg.clone()).unwrap();

    for &n_pixels in &[16usize, 128, 512] {
        let side = (n_pixels as f64).sqrt().ceil() as usize;
        let rows = 88 - side / 2..88 - side / 2 + side;
        let cols = 176 - side / 2..176 - side / 2 + side;
        let frame = sim.simulate_frame(
            &scene,
            &SimOptions {
                noise_sigma: 0.05,
                seed: 7,
                ..Default::default()
            },
            rows,
            cols,
            0,
        );
        c.bench_with_input(
            BenchmarkId::new("process_frame", n_pixels),
            &frame,
            |b, frame| b.iter(|| engine.process_frame(black_box(frame))),
        );
    }
}

criterion_group!(benches, dsp_benchmarks, frame_benchmarks);
criterion_main!(benches);
