//! Error types for the SDK.

use std::fmt;

/// Errors returned by SDK operations.
#[derive(Debug, Clone, PartialEq)]
pub enum SdkError {
    /// A configuration parameter is invalid (non-positive, inconsistent, ...).
    InvalidConfig(String),
    /// A signal buffer does not have the expected length.
    SampleSizeMismatch {
        /// Required number of samples.
        expected: usize,
        /// Number of samples actually supplied.
        got: usize,
    },
    /// The FFT size does not match the available sample count.
    FftSizeMismatch {
        /// Requested FFT length.
        fft_size: usize,
        /// Samples available in the buffer.
        samples: usize,
    },
    /// No spectral peaks exceeded the detection threshold.
    NoDetections,
    /// Up- and down-chirp peak counts disagree beyond the matching tolerance.
    PeakMismatch {
        /// Number of up-chirp peaks.
        up: usize,
        /// Number of down-chirp peaks.
        down: usize,
    },
}

impl fmt::Display for SdkError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            SdkError::InvalidConfig(msg) => write!(f, "invalid configuration: {msg}"),
            SdkError::SampleSizeMismatch { expected, got } => {
                write!(f, "sample size mismatch: expected {expected}, got {got}")
            }
            SdkError::FftSizeMismatch { fft_size, samples } => {
                write!(f, "fft size {fft_size} exceeds sample count {samples}")
            }
            SdkError::NoDetections => write!(f, "no detections above threshold"),
            SdkError::PeakMismatch { up, down } => {
                write!(f, "peak mismatch: {up} up-chirp vs {down} down-chirp peaks")
            }
        }
    }
}

impl std::error::Error for SdkError {}

/// Result alias used across the SDK.
pub type Result<T> = std::result::Result<T, SdkError>;
