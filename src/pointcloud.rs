//! Point cloud assembly: maps processed pixels to 3D positions with
//! velocity and intensity, using the lens-imaged pinhole model of the FPA.

use crate::config::SensorConfig;
use crate::dsp::{process_chirp_pair, Echo, WindowKind};
use crate::error::Result;

/// One measured point: 3D position, radial velocity, intensity, source pixel.
#[derive(Debug, Clone, PartialEq)]
pub struct Point {
    /// X position in meters (horizontal, along pixel columns).
    pub x_m: f64,
    /// Y position in meters (vertical, along pixel rows).
    pub y_m: f64,
    /// Z position in meters (optical axis, forward from the sensor).
    pub z_m: f64,
    /// Radial velocity in m/s (positive = closing).
    pub velocity_mps: f64,
    /// Beat amplitude (relative intensity / reflectivity proxy).
    pub intensity: f64,
    /// Source pixel row.
    pub row: usize,
    /// Source pixel column.
    pub col: usize,
}

/// A frame of measured points.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct PointCloud {
    /// Points in the frame.
    pub points: Vec<Point>,
    /// Frame index (monotonically increasing across frames).
    pub frame: u64,
    /// Integration (chirp) timestamp in seconds, relative to frame start.
    pub timestamp_s: f64,
}

impl PointCloud {
    /// Number of points.
    pub fn len(&self) -> usize {
        self.points.len()
    }

    /// Whether the cloud is empty.
    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }
}

/// Azimuth/elevation (radians) of a pixel's line of sight under the
/// pinhole lens model: `az = atan(x_off / f)`, `el = atan(y_off / f)`,
/// with the pixel offset from the optical axis at the array center.
pub fn pixel_direction(row: usize, col: usize, cfg: &SensorConfig) -> (f64, f64) {
    let x_off = (col as f64 + 0.5 - cfg.array.cols as f64 / 2.0) * cfg.array.pixel_pitch_m;
    let y_off = (row as f64 + 0.5 - cfg.array.rows as f64 / 2.0) * cfg.array.pixel_pitch_m;
    let f = cfg.lens.focal_length_m;
    (x_off.atan2(f), y_off.atan2(f))
}

/// Converts one echo measured at pixel `(row, col)` into a 3D point.
pub fn echo_to_point(row: usize, col: usize, echo: &Echo, cfg: &SensorConfig) -> Point {
    let (az, el) = pixel_direction(row, col, cfg);
    let r = echo.range_m;
    Point {
        x_m: r * az.sin() * el.cos(),
        y_m: r * el.sin(),
        z_m: r * az.cos() * el.cos(),
        velocity_mps: echo.velocity_mps,
        intensity: echo.amplitude,
        row,
        col,
    }
}

/// Runs the full per-pixel pipeline on an up/down chirp pair:
/// windowed spectra -> peak detection -> combination into echoes.
///
/// Returns an empty Vec (instead of an error) when no echo exceeds the
/// detection threshold, which is the normal case for most pixels of a
/// scene.
pub fn process_pixel(
    up_samples: &[f64],
    down_samples: &[f64],
    cfg: &SensorConfig,
    window: WindowKind,
) -> Result<Vec<Echo>> {
    let up = crate::dsp::spectrum(up_samples, window, cfg)?;
    let down = crate::dsp::spectrum(down_samples, window, cfg)?;
    process_chirp_pair(&up, &down, cfg)
}

/// Builds a point cloud from per-pixel echoes.
pub fn build_cloud(
    measurements: &[(usize, usize, Vec<Echo>)],
    cfg: &SensorConfig,
    frame: u64,
) -> PointCloud {
    let mut points = Vec::new();
    for &(row, col, ref echoes) in measurements {
        for echo in echoes {
            points.push(echo_to_point(row, col, echo, cfg));
        }
    }
    PointCloud {
        points,
        frame,
        timestamp_s: 0.0,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn center_pixel_points_down_the_axis() {
        let cfg = SensorConfig::default();
        let row = cfg.array.rows / 2;
        let col = cfg.array.cols / 2;
        let (az, el) = pixel_direction(row, col, &cfg);
        // Even-sized arrays have no pixel exactly on axis; half a pitch off.
        assert!(az.abs() < 1e-3);
        assert!(el.abs() < 1e-3);
    }

    #[test]
    fn corner_pixel_has_expected_angle() {
        let cfg = SensorConfig::default();
        let (az, el) = pixel_direction(0, 0, &cfg);
        // Half-extents: 176 cols * 53um / 2 = 9.33mm -> ~14.9 deg horizontal,
        // 88 rows * 53um / 2 = 4.66mm -> ~7.6 deg vertical (f = 35 mm).
        assert!(az.to_degrees() < -14.0 && az.to_degrees() > -16.0);
        assert!(el.to_degrees() < -7.0 && el.to_degrees() > -8.5);
    }

    #[test]
    fn echo_to_point_preserves_range() {
        let cfg = SensorConfig::default();
        let echo = Echo {
            range_m: 10.0,
            velocity_mps: 1.0,
            amplitude: 0.5,
            snr_db: 30.0,
            beat_up_hz: 12.5e6,
            beat_down_hz: 12.5e6,
        };
        let p = echo_to_point(cfg.array.rows / 2, cfg.array.cols / 2, &echo, &cfg);
        let r = (p.x_m.powi(2) + p.y_m.powi(2) + p.z_m.powi(2)).sqrt();
        assert!((r - 10.0).abs() < 1e-9);
    }

    #[test]
    fn build_cloud_counts_points() {
        let cfg = SensorConfig::default();
        let echo = Echo {
            range_m: 5.0,
            velocity_mps: 0.0,
            amplitude: 1.0,
            snr_db: 40.0,
            beat_up_hz: 6.25e6,
            beat_down_hz: 6.25e6,
        };
        let cloud = build_cloud(&[(1, 2, vec![echo.clone(), echo])], &cfg, 7);
        assert_eq!(cloud.len(), 2);
        assert_eq!(cloud.frame, 7);
    }
}
