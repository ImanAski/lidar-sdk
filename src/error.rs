//! Error types for the SDK.

use thiserror::Error;

/// Errors returned by SDK operations.
#[derive(Debug, Error)]
pub enum SdkError {
    /// A configuration parameter is invalid (non-positive, inconsistent, ...).
    #[error("invalid configuration: {0}")]
    InvalidConfig(String),
    /// A signal buffer does not have the expected length.
    #[error("sample size mismatch: expected {expected}, got {got}")]
    SampleSizeMismatch {
        /// Required number of samples.
        expected: usize,
        /// Number of samples actually supplied.
        got: usize,
    },
    /// The FFT size does not match the available sample count.
    #[error("fft size {fft_size} exceeds sample count {samples}")]
    FftSizeMismatch {
        /// Requested FFT length.
        fft_size: usize,
        /// Samples available in the buffer.
        samples: usize,
    },
    /// No spectral peaks exceeded the detection threshold.
    #[error("no detections above threshold")]
    NoDetections,
    /// An I/O operation failed (config or point-cloud export).
    #[error(transparent)]
    Io(#[from] std::io::Error),
    /// A JSON (de)serialization operation failed.
    #[error(transparent)]
    Json(#[from] serde_json::Error),
}

/// Result alias used across the SDK.
pub type Result<T> = std::result::Result<T, SdkError>;
