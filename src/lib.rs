//! Laminar Hull SDM: stereo PCM to 1-bit sigma-delta modulation, without a first pass over
//! the track and with a loop that stays bounded for any input.
//!
//! - [`Feedback`] is a sparse error feedback filter. It is designed for the least noise in a
//!   band, under a limit that keeps the loop bounded for inputs of a given size.
//! - [`Hull`] is a set of them. The loop moves between them, and every mix is bounded too.
//!   Layers of IIR noise shapers ([`Shaper`]) can take over for small inputs.
//! - [`Interpolator`] raises the sample rate: any number of FIR [`Stage`]s, then a fixed
//!   spline that covers the last and largest step.
//! - [`Converter`] runs everything and packs the bits. It looks a few milliseconds ahead to
//!   choose the gain and the mix. The delay is removed, so bit 0 belongs to the first input
//!   sample.
//!
//! No FIR filter is built in: the caller supplies the stages.
//!
//! For the same coefficients, the bits do not depend on the CPU or on how the input is split
//! into blocks.
#![forbid(unsafe_code)]

mod design;
mod dither;
mod envelope;
mod feedback;
mod fir;
mod follow;
mod guard;
mod hull;
mod modulator;
mod shaper;
mod spline;
mod stream;

pub use feedback::Feedback;
pub use fir::Stage;
pub use follow::Pace;
pub use hull::Hull;
pub use shaper::Shaper;
pub use spline::spline_gain;
pub use stream::{Converter, Interpolator, Report, Settings};

/// Why a setup or an input was refused. Nothing is consumed or written on an error.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Error {
    /// The delays, weights, band, amplitude or dither do not describe a usable filter.
    Feedback,
    /// The order, coefficients, band or gain limit do not describe a stable loop.
    Shaper,
    /// The filters or layers are not in ascending order, or a filter cannot take its
    /// amplitude.
    Hull,
    /// A stage has no taps, a zero or too large factor, or a tap that is not finite.
    Stage,
    /// The spline ratio must be between 1 and 256.
    SplineRatio,
    /// The sample rate, gain, ceiling or a pace is out of range.
    Settings,
    /// An input sample is not finite.
    Sample,
    /// The stream has already been finished.
    Finished,
    /// The number of bits no longer fits in 64 bits.
    TooLong,
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::Feedback => "the feedback filter cannot be built from these values",
            Self::Shaper => "the noise shaper cannot be built from these values",
            Self::Hull => "the filters are out of order or too strong for their amplitudes",
            Self::Stage => "a filter stage has unusable factors or taps",
            Self::SplineRatio => "the spline ratio must be between 1 and 256",
            Self::Settings => "the rate, gain, ceiling or pace is out of range",
            Self::Sample => "the input contains a sample that is not finite",
            Self::Finished => "the stream has already been finished",
            Self::TooLong => "the stream is too long",
        })
    }
}

impl std::error::Error for Error {}

/// Runs the example in the README as a test.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct Readme;
