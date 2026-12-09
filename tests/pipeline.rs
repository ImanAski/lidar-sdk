//! End-to-end pipeline tests: simulated scene -> beat signals -> spectra
//! -> echoes -> point cloud, with known ground truth.

use fmcw_lidar_sdk::*;

fn noisy_scene() -> Scene {
    let mut scene = Scene::new();
    // Paper-like calibrated targets near 7.2 m plus a moving target and a far one.
    scene.add(Target {
        range_m: 7.2,
        radial_velocity_mps: 0.0,
        reflectivity: 0.5,
        phase_rad: 0.3,
        ..Default::default()
    });
    scene.add(Target {
        range_m: 7.9,
        radial_velocity_mps: 0.0,
        reflectivity: 0.1,
        phase_rad: 1.1,
        ..Default::default()
    });
    scene.add(Target {
        range_m: 12.0,
        radial_velocity_mps: 2.0, // closing
        reflectivity: 0.3,
        phase_rad: 2.0,
        ..Default::default()
    });
    scene.add(Target {
        range_m: 40.0,
        radial_velocity_mps: -1.0, // receding
        reflectivity: 0.2,
        phase_rad: 0.7,
        ..Default::default()
    });
    scene
}

#[test]
fn full_pipeline_recovers_known_targets() {
    let cfg = SensorConfig::default();
    cfg.validate().unwrap();
    let scene = noisy_scene();
    let opts = SimOptions {
        amplitude: 1.0,
        noise_sigma: 0.05,
        seed: 1234,
    };

    let (up, down) = simulate_chirp_pair(&scene, &cfg, &opts);
    let echoes = pointcloud::process_pixel(&up, &down, &cfg, dsp::WindowKind::Hann)
        .expect("detections expected");

    assert_eq!(echoes.len(), 4, "expected 4 echoes, got {echoes:?}");

    let expected = [(7.2, 0.0), (7.9, 0.0), (12.0, 2.0), (40.0, -1.0)];
    for (echo, &(r, v)) in echoes.iter().zip(expected.iter()) {
        assert!(
            (echo.range_m - r).abs() < 4.0 * cfg.range_bin_m(),
            "range {} vs expected {r} (bin {})",
            echo.range_m,
            cfg.range_bin_m()
        );
        assert!(
            (echo.velocity_mps - v).abs() < 8.0 * cfg.velocity_bin_mps(),
            "velocity {} vs expected {v}",
            echo.velocity_mps
        );
        assert!(echo.snr_db > 20.0, "SNR too low: {}", echo.snr_db);
    }
}

#[test]
fn point_cloud_geometry_is_consistent() {
    let cfg = SensorConfig::default();
    let mut scene = Scene::new();
    scene.add(Target {
        range_m: 10.0,
        radial_velocity_mps: 0.0,
        reflectivity: 1.0,
        ..Default::default()
    });
    let opts = SimOptions {
        noise_sigma: 0.0,
        ..Default::default()
    };
    let (up, down) = simulate_chirp_pair(&scene, &cfg, &opts);
    let echoes = pointcloud::process_pixel(&up, &down, &cfg, dsp::WindowKind::Hann).unwrap();

    let row = 80;
    let col = 150;
    let cloud = build_cloud(&[(row, col, echoes)], &cfg, 0);
    assert_eq!(cloud.len(), 1);
    let p = &cloud.points[0];
    let r = (p.x_m.powi(2) + p.y_m.powi(2) + p.z_m.powi(2)).sqrt();
    assert!((r - 10.0).abs() < 0.1);
    // Off-center pixel: point must be offset from the optical axis.
    assert!(p.x_m.abs() > 0.1 || p.y_m.abs() > 0.1);
    assert_eq!(p.row, row);
    assert_eq!(p.col, col);
}

#[test]
fn coherent_average_improves_snr_on_noisy_scene() {
    let cfg = SensorConfig::default();
    let mut scene = Scene::new();
    scene.add(Target {
        range_m: 15.0,
        radial_velocity_mps: 0.0,
        reflectivity: 0.05, // dim target
        ..Default::default()
    });
    let opts = SimOptions {
        amplitude: 1.0,
        noise_sigma: 1.0, // heavy noise
        seed: 99,
    };

    let snr_of = |spectra: Vec<dsp::Spectrum>| {
        let avg = dsp::coherent_average(&spectra).unwrap();
        let peaks = dsp::find_peaks(&avg, &cfg);
        let floor = dsp::noise_floor(&avg.magnitudes, cfg.threshold_factor);
        peaks
            .iter()
            .map(|p| p.magnitude / floor)
            .fold(0.0f64, f64::max)
    };

    let mut spectra = Vec::new();
    for i in 0..8 {
        let sig = sim::simulate_beat_signal(
            &scene,
            ChirpDirection::Up,
            &cfg,
            &SimOptions {
                seed: opts.seed + i as u64,
                ..opts.clone()
            },
        );
        spectra.push(dsp::spectrum(&sig, dsp::WindowKind::Hann, &cfg).unwrap());
    }
    let snr_single = snr_of(spectra[..1].to_vec());
    let snr_avg = snr_of(spectra.clone());
    // Coherent averaging of N chirps improves peak-to-noise by ~sqrt(N) on average.
    assert!(
        snr_avg > snr_single,
        "avg SNR {snr_avg} vs single {snr_single}"
    );
}

#[test]
fn empty_scene_yields_no_detections() {
    let cfg = SensorConfig::default();
    let scene = Scene::new();
    let opts = SimOptions {
        noise_sigma: 0.01,
        seed: 5,
        ..Default::default()
    };
    let (up, down) = simulate_chirp_pair(&scene, &cfg, &opts);
    let res = pointcloud::process_pixel(&up, &down, &cfg, dsp::WindowKind::Hann);
    assert!(matches!(res, Err(SdkError::NoDetections)));
}
