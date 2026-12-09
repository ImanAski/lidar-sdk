//! Point-cloud and configuration export: PLY (ASCII and binary
//! little-endian) and CSV.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use crate::error::Result;
use crate::pointcloud::PointCloud;

fn header(n_points: usize, format: &str) -> String {
    format!(
        "ply\nformat {format} 1.0\nelement vertex {n_points}\n\
         property float x\nproperty float y\nproperty float z\n\
         property float velocity\nproperty float intensity\nend_header\n"
    )
}

/// Writes an ASCII PLY file with `x, y, z, velocity, intensity` properties.
pub fn write_ply_ascii(cloud: &PointCloud, path: impl AsRef<Path>) -> Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    write!(w, "{}", header(cloud.points.len(), "ascii"))?;
    for p in &cloud.points {
        writeln!(
            w,
            "{:.6} {:.6} {:.6} {:.6} {:.6}",
            p.x_m, p.y_m, p.z_m, p.velocity_mps, p.intensity
        )?;
    }
    Ok(())
}

/// Writes a binary little-endian PLY file (float32 vertices) — same layout
/// as [`write_ply_ascii`] but much smaller for dense clouds.
pub fn write_ply_binary(cloud: &PointCloud, path: impl AsRef<Path>) -> Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    write!(w, "{}", header(cloud.points.len(), "binary_little_endian"))?;
    let mut buf = Vec::with_capacity(cloud.points.len() * 5 * 4);
    for p in &cloud.points {
        for v in [
            p.x_m as f32,
            p.y_m as f32,
            p.z_m as f32,
            p.velocity_mps as f32,
            p.intensity as f32,
        ] {
            buf.extend_from_slice(&v.to_le_bytes());
        }
    }
    w.write_all(&buf)?;
    Ok(())
}

/// Writes a CSV file with position, velocity, intensity and pixel provenance.
pub fn write_csv(cloud: &PointCloud, path: impl AsRef<Path>) -> Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(w, "x,y,z,velocity_mps,intensity,row,col,frame")?;
    for p in &cloud.points {
        writeln!(
            w,
            "{:.6},{:.6},{:.6},{:.6},{:.6},{},{},{}",
            p.x_m, p.y_m, p.z_m, p.velocity_mps, p.intensity, p.row, p.col, cloud.frame
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pointcloud::Point;

    fn sample_cloud() -> PointCloud {
        PointCloud {
            points: vec![
                Point {
                    x_m: 1.5,
                    y_m: -0.25,
                    z_m: 12.0,
                    velocity_mps: 0.75,
                    intensity: 42.0,
                    row: 10,
                    col: 20,
                },
                Point {
                    x_m: -3.0,
                    y_m: 0.5,
                    z_m: 40.25,
                    velocity_mps: -1.5,
                    intensity: 7.5,
                    row: 11,
                    col: 21,
                },
            ],
            frame: 3,
            timestamp_s: 0.0,
        }
    }

    #[test]
    fn ascii_ply_round_trips_header_and_vertices() {
        let dir = std::env::temp_dir().join("fmcw_sdk_test_ascii.ply");
        let cloud = sample_cloud();
        write_ply_ascii(&cloud, &dir).unwrap();
        let text = std::fs::read_to_string(&dir).unwrap();
        std::fs::remove_file(&dir).unwrap();
        assert!(text.starts_with("ply\nformat ascii 1.0\nelement vertex 2\n"));
        assert!(text.contains("1.500000 -0.250000 12.000000"));
        // 9 header lines + 2 vertex lines.
        assert_eq!(text.lines().count(), 11);
    }

    #[test]
    fn binary_ply_has_expected_size() {
        let dir = std::env::temp_dir().join("fmcw_sdk_test_binary.ply");
        let cloud = sample_cloud();
        write_ply_binary(&cloud, &dir).unwrap();
        let bytes = std::fs::read(&dir).unwrap();
        std::fs::remove_file(&dir).unwrap();
        let text = String::from_utf8_lossy(&bytes).to_string();
        let end = text.find("end_header\n").unwrap() + "end_header\n".len();
        assert_eq!(bytes.len(), end + 2 * 5 * 4);
        // First vertex x = 1.5 as f32 little-endian.
        assert_eq!(&bytes[end..end + 4], &1.5f32.to_le_bytes());
    }

    #[test]
    fn csv_contains_provenance() {
        let dir = std::env::temp_dir().join("fmcw_sdk_test.csv");
        let cloud = sample_cloud();
        write_csv(&cloud, &dir).unwrap();
        let text = std::fs::read_to_string(&dir).unwrap();
        std::fs::remove_file(&dir).unwrap();
        assert!(text.starts_with("x,y,z,velocity_mps,intensity,row,col,frame\n"));
        assert!(text.contains("1.500000,-0.250000,12.000000,0.750000,42.000000,10,20,3"));
    }
}
