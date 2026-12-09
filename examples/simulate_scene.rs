//! Simulates a small FPA region (one 4x8 pixel patch, mirroring the paper's
//! 8-parallel-channel readout), processes it through the full DSP chain and
//! writes an ASCII PLY point cloud with velocity and intensity.
//!
//! Run with: `cargo run --example simulate_scene`

use std::fmt::Write as _;

use fmcw_lidar_sdk::*;

/// Target placed at one pixel: (row, col, range, velocity, reflectivity).
struct PatchTarget {
    row: usize,
    col: usize,
    range_m: f64,
    velocity_mps: f64,
    reflectivity: f64,
}

fn main() {
    let cfg = SensorConfig::default();
    cfg.validate().unwrap();

    println!("FMCW LiDAR SDK - simulated 4D acquisition");
    println!(
        "  wavelength {:.0} nm | B {:.1} GHz | T {:.0} us | fs {:.0} MSPS | FFT {}",
        cfg.wavelength_m * 1e9,
        cfg.chirp_bandwidth_hz / 1e9,
        cfg.chirp_duration_s * 1e6,
        cfg.sample_rate_hz / 1e6,
        cfg.fft_size,
    );
    println!(
        "  range res {:.1} mm | velocity res {:.1} mm/s | max range {:.0} m",
        cfg.range_resolution_m() * 1e3,
        cfg.velocity_resolution_mps() * 1e3,
        cfg.max_unambiguous_range_m(),
    );
    let (fov_h, fov_v) = cfg.fov_rad();
    println!(
        "  FOV {:.1} deg x {:.1} deg | angular res {:.3} deg\n",
        fov_h.to_degrees(),
        fov_v.to_degrees(),
        cfg.angular_resolution_rad().to_degrees(),
    );

    // A patch of the array near the optical axis (rows 84..88, cols 170..178).
    let rows = 84..88;
    let cols = 170..178;

    // Scene: calibrated-looking targets at ~7.2 m (paper Fig. 4d), a moving
    // retroreflector at 6 m (spinning disc), a closing target at 12 m and a
    // far building at 40 m.
    let patch_targets = [
        PatchTarget {
            row: 84,
            col: 172,
            range_m: 7.2,
            velocity_mps: 0.0,
            reflectivity: 0.50,
        },
        PatchTarget {
            row: 85,
            col: 173,
            range_m: 7.2,
            velocity_mps: 0.0,
            reflectivity: 0.10,
        },
        PatchTarget {
            row: 86,
            col: 174,
            range_m: 6.0,
            velocity_mps: 1.5,
            reflectivity: 0.90,
        },
        PatchTarget {
            row: 85,
            col: 175,
            range_m: 12.0,
            velocity_mps: 2.0,
            reflectivity: 0.30,
        },
        PatchTarget {
            row: 87,
            col: 176,
            range_m: 40.0,
            velocity_mps: -1.0,
            reflectivity: 0.20,
        },
    ];

    let opts = SimOptions {
        amplitude: 1.0,
        noise_sigma: 0.05,
        seed: 2026,
    };

    let mut measurements = Vec::new();
    let mut n_with_echo = 0;
    let n_pixels = rows.clone().count() * cols.clone().count();
    for row in rows.clone() {
        for col in cols.clone() {
            let mut scene = Scene::new();
            for t in patch_targets
                .iter()
                .filter(|t| t.row == row && t.col == col)
            {
                scene.add(Target {
                    range_m: t.range_m,
                    radial_velocity_mps: t.velocity_mps,
                    reflectivity: t.reflectivity,
                    phase_rad: ((row * 31 + col * 17) % 628) as f64 / 100.0,
                });
            }
            let (up, down) = simulate_chirp_pair(&scene, &cfg, &opts);
            match pointcloud::process_pixel(&up, &down, &cfg, dsp::WindowKind::Hann) {
                Ok(echoes) if !echoes.is_empty() => {
                    n_with_echo += 1;
                    measurements.push((row, col, echoes));
                }
                _ => {}
            }
        }
    }

    let cloud = build_cloud(&measurements, &cfg, 0);

    println!(
        "Acquired {} pixels, {} with echoes, {} points",
        n_pixels,
        n_with_echo,
        cloud.len()
    );
    println!(
        "\n{:<6} {:<5} {:>10} {:>10} {:>8} {:>8}",
        "row", "col", "range[m]", "vel[m/s]", "SNR[dB]", "amp"
    );
    for (row, col, echoes) in &measurements {
        for e in echoes {
            println!(
                "{:<6} {:<5} {:>10.3} {:>10.3} {:>8.1} {:>8.3}",
                row, col, e.range_m, e.velocity_mps, e.snr_db, e.amplitude
            );
        }
    }

    let mut ply = format!(
        "ply\nformat ascii 1.0\nelement vertex {}\nproperty float x\nproperty float y\nproperty float z\nproperty float velocity\nproperty float intensity\nend_header\n",
        cloud.len()
    );
    for p in &cloud.points {
        let _ = writeln!(
            ply,
            "{:.4} {:.4} {:.4} {:.4} {:.4}",
            p.x_m, p.y_m, p.z_m, p.velocity_mps, p.intensity
        );
    }
    std::fs::write("point_cloud.ply", ply).expect("write point_cloud.ply");
    println!("\nWrote point_cloud.ply (open in MeshLab/CloudCompare)");
}
