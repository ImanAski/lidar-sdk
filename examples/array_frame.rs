//! Array-level frame capture through the hardware abstraction layer:
//! a MockSensor (simulated 8-channel FMCW sensor) is steered across a
//! pixel region, frames are captured via `capture_frame`, processed by the
//! parallel `DspEngine`, and exported as binary PLY + CSV.
//!
//! Run with: `cargo run --example array_frame`

use fmcw_lidar_sdk::*;

fn main() {
    let cfg = SensorConfig::default();

    // A small street scene: a building facade, two vehicles (one closing),
    // and a roadside pole. Directions are offsets from the optical axis;
    // the capture region below spans roughly az +/-0.048 rad, el +/-0.024 rad.
    let mut scene = Scene::new();
    scene.add(Target {
        range_m: 25.0,
        reflectivity: 0.35,
        extent_m: 8.0,
        az_rad: 0.03,
        ..Default::default()
    });
    scene.add(Target {
        range_m: 14.0,
        radial_velocity_mps: 3.0, // closing vehicle
        reflectivity: 0.6,
        extent_m: 1.8,
        az_rad: -0.035,
        el_rad: -0.015,
        ..Default::default()
    });
    scene.add(Target {
        range_m: 18.0,
        radial_velocity_mps: -1.2, // receding vehicle
        reflectivity: 0.5,
        extent_m: 1.8,
        az_rad: 0.04,
        el_rad: -0.015,
        ..Default::default()
    });
    scene.add(Target {
        range_m: 9.0,
        reflectivity: 0.8,
        extent_m: 0.3,
        az_rad: -0.015,
        ..Default::default()
    });

    let opts = SimOptions {
        amplitude: 1.0,
        noise_sigma: 0.05,
        seed: 2026,
    };

    // The same code path runs against real hardware once a FmcwSensor
    // driver is implemented; here the sensor is simulated.
    let mut sensor = MockSensor::new(cfg.clone(), scene, opts).unwrap();

    // A 32x64 pixel patch around the optical axis (rows 72..104, cols 144..208).
    let rows = 72..104;
    let cols = 144..208;
    let frame = capture_frame(&mut sensor, rows.clone(), cols.clone(), 0).unwrap();
    println!(
        "Captured {} pixels over {} steer operations ({} channels)",
        frame.len(),
        sensor.steer_count(),
        sensor.channel_count()
    );

    let engine = DspEngine::new(cfg.clone(), dsp::WindowKind::Hann).unwrap();
    let cloud = engine.process_frame(&frame);
    println!("Processed frame 0 -> {} points", cloud.len());

    export::write_ply_binary(&cloud, "array_frame.ply").unwrap();
    export::write_csv(&cloud, "array_frame.csv").unwrap();
    println!("Wrote array_frame.ply and array_frame.csv");

    // Summarize by velocity sign.
    let closing = cloud.points.iter().filter(|p| p.velocity_mps > 0.5).count();
    let receding = cloud
        .points
        .iter()
        .filter(|p| p.velocity_mps < -0.5)
        .count();
    let static_pts = cloud.points.len() - closing - receding;
    println!("  closing: {closing} | receding: {receding} | static/low-|v|: {static_pts}");
    if let Some(p) = cloud
        .points
        .iter()
        .max_by(|a, b| a.intensity.partial_cmp(&b.intensity).unwrap())
    {
        println!(
            "  strongest point: ({:.2}, {:.2}, {:.2}) m, v {:+.2} m/s, intensity {:.1}, pixel ({}, {})",
            p.x_m, p.y_m, p.z_m, p.velocity_mps, p.intensity, p.row, p.col
        );
    }
}
