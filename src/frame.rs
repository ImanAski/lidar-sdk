//! Data contract between acquisition sources (simulated or hardware) and
//! the DSP engine.

/// Raw up- and down-chirp samples acquired from one pixel.
#[derive(Debug, Clone)]
pub struct PixelAcquisition {
    /// Pixel row in the focal-plane array.
    pub row: usize,
    /// Pixel column in the focal-plane array.
    pub col: usize,
    /// Up-chirp beat samples (length >= `SensorConfig::fft_size`).
    pub up: Vec<f64>,
    /// Down-chirp beat samples (length >= `SensorConfig::fft_size`).
    pub down: Vec<f64>,
}

impl PixelAcquisition {
    /// Packages one pixel's chirp pair.
    pub fn new(row: usize, col: usize, up: Vec<f64>, down: Vec<f64>) -> Self {
        Self { row, col, up, down }
    }
}

/// One frame: every pixel acquisition captured with the same frame index.
#[derive(Debug, Clone, Default)]
pub struct FrameAcquisition {
    /// Frame index (monotonically increasing across frames).
    pub frame: u64,
    /// Acquisition start timestamp in seconds, relative to SDK start.
    pub timestamp_s: f64,
    /// Per-pixel chirp-pair acquisitions.
    pub acquisitions: Vec<PixelAcquisition>,
}

impl FrameAcquisition {
    /// Creates a frame from a list of pixel acquisitions.
    pub fn new(frame: u64, timestamp_s: f64, acquisitions: Vec<PixelAcquisition>) -> Self {
        Self {
            frame,
            timestamp_s,
            acquisitions,
        }
    }

    /// Number of pixel acquisitions in the frame.
    pub fn len(&self) -> usize {
        self.acquisitions.len()
    }

    /// Whether the frame contains no acquisitions.
    pub fn is_empty(&self) -> bool {
        self.acquisitions.is_empty()
    }
}
