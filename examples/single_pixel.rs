//! Minimal quickstart: one pixel, one target, full DSP chain.
//!
//! Run with: `cargo run --example single_pixel`

use fmcw_lidar_sdk::*;

fn main() {
    let cfg = SensorConfig::default();
    let engine = DspEngine::new(cfg.clone(), dsp::WindowKind::Hann).unwrap();

    // A target at 12 m closing at 1.5 m/s with 40% reflectivity.
    let mut scene = Scene::new();
    scene.add(Target::new(12.0, 1.5, 0.4));

    let (up, down) = simulate_chirp_pair(&scene, &cfg, &SimOptions::default());
    let echoes = engine
        .process_chirp_pair(&up, &down)
        .expect("target should be detected");

    println!("Detected {} echo(es):", echoes.len());
    for e in &echoes {
        println!(
            "  range {:.3} m | velocity {:+.3} m/s | amplitude {:.1} | SNR {:.1} dB",
            e.range_m, e.velocity_mps, e.amplitude, e.snr_db
        );
    }
}
