//! Digital signal processing chain: windowing, spectra, peak detection,
//! up/down combination and chirp averaging.

pub mod averaging;
pub mod combine;
pub mod detect;
pub mod spectrum;
pub mod window;

pub use averaging::{coherent_average, incoherent_average};
pub use combine::{process_chirp_pair, Echo};
pub use detect::{find_peaks, noise_floor, Peak};
pub use spectrum::{spectrum, Spectrum};
pub use window::WindowKind;
