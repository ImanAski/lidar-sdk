//! Array-level simulation: projects scene targets onto the pixel grid with
//! per-pixel coverage and produces whole-frame acquisitions that feed
//! [`DspEngine::process_frame`](crate::engine::DspEngine::process_frame).
//!
//! Coverage model (approximation of the paper's monostatic pixel optics):
//! a pixel sees a target when its line of sight falls within the target's
//! angular radius `extent / (2 * range)`; coverage ramps linearly to zero
//! over one pixel's angular resolution at the rim, so point targets fully
//! cover a single pixel and extended targets produce soft-edged footprints.
//! Per-pixel beat amplitude scales with `sqrt(coverage * reflectivity)`,
//! consistent with the heterodyne power law.

use std::ops::Range;

use crate::config::SensorConfig;
use crate::error::Result;
use crate::frame::{FrameAcquisition, PixelAcquisition};
use crate::pointcloud::pixel_direction;
use crate::sim::{simulate_chirp_pair, Scene, SimOptions, Target};

/// Projects scenes onto pixel regions and simulates frame acquisitions.
#[derive(Debug, Clone)]
pub struct ArraySimulator {
    cfg: SensorConfig,
}

impl ArraySimulator {
    /// Creates a simulator for `cfg` (validated).
    pub fn new(cfg: SensorConfig) -> Result<Self> {
        cfg.validate()?;
        Ok(Self { cfg })
    }

    /// The sensor configuration this simulator renders.
    pub fn config(&self) -> &SensorConfig {
        &self.cfg
    }

    /// Per-pixel coverage of `target` in `[0, 1]`.
    pub fn coverage(&self, target: &Target, row: usize, col: usize) -> f64 {
        let (az, el) = pixel_direction(row, col, &self.cfg);
        let d_az = az - target.az_rad;
        let d_el = el - target.el_rad;
        let d = (d_az * d_az + d_el * d_el).sqrt();
        let r_target = target.angular_radius_rad();
        let spot = self.cfg.angular_resolution_rad();
        if d <= r_target {
            1.0
        } else if d >= r_target + spot {
            0.0
        } else {
            (r_target + spot - d) / spot
        }
    }

    /// The scene as seen by pixel `(row, col)`: each target's reflectivity
    /// scaled by its coverage. Targets outside the pixel are dropped.
    pub fn pixel_scene(&self, scene: &Scene, row: usize, col: usize) -> Scene {
        let mut out = Scene::new();
        for target in &scene.targets {
            let cov = self.coverage(target, row, col);
            if cov > 0.0 {
                let mut scaled = target.clone();
                scaled.reflectivity *= cov;
                out.targets.push(scaled);
            }
        }
        out
    }

    /// Simulates one frame over the pixel region `rows x cols`.
    ///
    /// Noise seeds vary per pixel so receiver noise is independent across
    /// the array. Each pixel's scene is rendered through
    /// [`ArraySimulator::pixel_scene`].
    pub fn simulate_frame(
        &self,
        scene: &Scene,
        opts: &SimOptions,
        rows: Range<usize>,
        cols: Range<usize>,
        frame: u64,
    ) -> FrameAcquisition {
        let acquisitions = rows
            .clone()
            .flat_map(|row| {
                cols.clone().map(move |col| {
                    let pixel_scene = self.pixel_scene(scene, row, col);
                    let pixel_opts = SimOptions {
                        seed: opts
                            .seed
                            .wrapping_add((row * self.cfg.array.cols + col) as u64),
                        ..opts.clone()
                    };
                    let (up, down) = simulate_chirp_pair(&pixel_scene, &self.cfg, &pixel_opts);
                    PixelAcquisition::new(row, col, up, down)
                })
            })
            .collect();
        FrameAcquisition::new(frame, 0.0, acquisitions)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dsp::WindowKind;
    use crate::engine::DspEngine;
    use crate::error::SdkError;

    fn test_sim() -> (ArraySimulator, SensorConfig) {
        let cfg = SensorConfig::default();
        (ArraySimulator::new(cfg.clone()).unwrap(), cfg)
    }

    #[test]
    fn point_target_covers_one_pixel() {
        let (sim, cfg) = test_sim();
        let row = 88;
        let col = 176;
        // Aim the target at the center of pixel (row, col). An on-axis point
        // target would instead fall between the four center pixels of the
        // even-sized array.
        let (az, el) = pixel_direction(row, col, &cfg);
        let t = Target {
            range_m: 10.0,
            reflectivity: 1.0,
            az_rad: az,
            el_rad: el,
            ..Default::default()
        };
        assert_eq!(sim.coverage(&t, row, col), 1.0);
        // One pixel-resolution away: coverage is negligible (atan mapping is
        // not exactly linear, so allow a tiny residual).
        assert!(sim.coverage(&t, row, col + 1) < 1e-3);
        assert!(sim.coverage(&t, row + 1, col) < 1e-3);
    }

    #[test]
    fn extended_target_covers_multiple_pixels() {
        let (sim, cfg) = test_sim();
        // 3 m wide target at 20 m: angular radius atan(3/40) = 0.075 rad,
        // i.e. ~50 pixel spots (pixel angular resolution ~ p/f = 1.5e-3 rad).
        let t = Target {
            range_m: 20.0,
            reflectivity: 1.0,
            extent_m: 3.0,
            ..Default::default()
        };
        let row = cfg.array.rows / 2;
        let col = cfg.array.cols / 2;
        assert!(sim.coverage(&t, row, col) > 0.99);
        let mut covered = 0;
        for r in row.saturating_sub(60)..row + 60 {
            for c in col.saturating_sub(60)..col + 60 {
                if sim.coverage(&t, r, c) > 0.0 {
                    covered += 1;
                }
            }
        }
        // Disk of ~50 pixel radius: expect several thousand covered pixels.
        assert!(
            covered > 5000,
            "extended target should cover many pixels: {covered}"
        );
        // Coverage decreases toward and past the rim.
        let mid = sim.coverage(&t, row, col + 50);
        let edge = sim.coverage(&t, row, col + 55);
        assert!(mid < 1.0 && mid > edge);
        assert!(edge < 0.01);
    }

    #[test]
    fn pixel_scene_scales_reflectivity() {
        let (sim, cfg) = test_sim();
        let mut scene = Scene::new();
        scene.add(Target {
            range_m: 10.0,
            reflectivity: 0.5,
            extent_m: 1.0,
            ..Default::default()
        });
        let row = cfg.array.rows / 2;
        let col = cfg.array.cols / 2;
        let pixel = sim.pixel_scene(&scene, row, col);
        assert_eq!(pixel.targets.len(), 1);
        assert!(pixel.targets[0].reflectivity <= 0.5);
        assert!(pixel.targets[0].reflectivity > 0.4); // near center: ~full coverage
                                                      // Far pixel sees nothing.
        let empty = sim.pixel_scene(&scene, 0, 0);
        assert!(empty.targets.is_empty());
    }

    #[test]
    fn simulate_frame_end_to_end() {
        let (sim, cfg) = test_sim();
        let mut scene = Scene::new();
        scene.add(Target {
            range_m: 15.0,
            radial_velocity_mps: 0.5,
            reflectivity: 0.8,
            extent_m: 1.5,
            ..Default::default()
        });
        let opts = SimOptions {
            noise_sigma: 0.05,
            seed: 11,
            ..Default::default()
        };
        let rows = 84..88;
        let cols = 174..178;
        let frame = sim.simulate_frame(&scene, &opts, rows.clone(), cols.clone(), 1);
        assert_eq!(frame.len(), rows.clone().count() * cols.clone().count());

        let engine = DspEngine::new(cfg.clone(), WindowKind::Hann).unwrap();
        let cloud = engine.process_frame(&frame);
        assert!(!cloud.is_empty(), "extended target should produce points");
        assert_eq!(cloud.frame, 1);
        for p in &cloud.points {
            assert!(rows.contains(&p.row) && cols.contains(&p.col));
            assert!((p.z_m - 15.0).abs() < 0.5, "range {}", p.z_m);
        }
    }

    #[test]
    fn rejects_invalid_config() {
        let cfg = SensorConfig {
            wavelength_m: -1.0,
            ..Default::default()
        };
        assert!(matches!(
            ArraySimulator::new(cfg),
            Err(SdkError::InvalidConfig(_))
        ));
    }
}
