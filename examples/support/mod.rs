//! Textbook filters and a set of loops, so that there is something to run and measure.
#![allow(dead_code)] // Not every program needs all of it.

use laminar_hull_sdm::{Error, Hull, Interpolator, Shaper, Stage, spline_gain};
use std::f64::consts::TAU;

/// Peak of the triangular dither in the examples and most measurements.
pub const DITHER: f64 = 0.05;

/// Interpolation from 44,100 or 48,000 Hz to `multiple` times 44,100 bit/s, for audio up to 20 kHz.
pub fn interpolator(input_rate: u32, multiple: usize) -> Result<Interpolator, Error> {
    let (rate, up, down) = match input_rate {
        44_100 => (44.1, 2, 1),
        48_000 => (48.0, 147, 80),
        _ => return Err(Error::Stage),
    };
    let spline = multiple / 8;
    // The first filter, the steepest, also makes up for the slight loss of the spline.
    let lift = |f: f64| 1.0 / spline_gain(f * rate / 352.8, spline);
    let first = lowpass(up, 20.0 / rate, (rate - 20.0) / rate, lift);
    let second = lowpass(2, 20.0 / 88.2, 68.2 / 88.2, |_| 1.0);
    let third = lowpass(2, 20.0 / 176.4, 156.4 / 176.4, |_| 1.0);
    Interpolator::new(
        vec![
            Stage::new(up, down, &first)?,
            Stage::new(2, 1, &second)?,
            Stage::new(2, 1, &third)?,
        ],
        spline,
    )
}

/// Five feedback filters that look back at most 256 bits, quiet up to 20 kHz.
pub fn filters(multiple: usize, dither: f64) -> Result<Hull, Error> {
    let band = 20.0 / (44.1 * multiple as f64);
    Hull::design(band, &[0.2, 0.4, 0.6, 0.8, 0.9], dither, 256)
}

/// The same filters, with two IIR shapers of seventh order layered on top at 2.8224 Mbit/s. At
/// higher rates the filters alone are quiet enough.
pub fn hull(multiple: usize, dither: f64) -> Result<Hull, Error> {
    let filters = filters(multiple, dither)?;
    if multiple > 64 {
        return Ok(filters);
    }
    let shaper = |max_gain| Shaper::design(7, 20.0 / (44.1 * multiple as f64), max_gain);
    filters.with_layers(vec![(0.4, shaper(1.5)?), (0.65, shaper(1.3)?)], 0.75)
}

/// A Kaiser-window lowpass of 170 dB. `pass` and `stop` are fractions of the input rate, and
/// `shape` is the gain to follow below the cutoff.
fn lowpass(up: usize, pass: f64, stop: f64, shape: impl Fn(f64) -> f64) -> Vec<f64> {
    const ATTENUATION_DB: f64 = 170.0;
    const STEPS: usize = 4096;
    let beta = 0.1102 * (ATTENUATION_DB - 8.7);
    let width = (ATTENUATION_DB - 7.95) / (2.285 * TAU * (stop - pass)) * up as f64;
    let half = (width / 2.0).ceil() as usize;
    let step = (pass + stop) / 2.0 / STEPS as f64;
    // Simpson's rule for the inverse Fourier transform.
    let gains: Vec<f64> = (0..=STEPS)
        .map(|i| {
            let weight = match i {
                0 | STEPS => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * step / 3.0 * 2.0 * shape(i as f64 * step)
        })
        .collect();
    let side: Vec<f64> = (0..=half)
        .map(|n| {
            let angle = TAU * n as f64 / up as f64 * step;
            let sum: f64 = (gains.iter().enumerate())
                .map(|(i, g)| g * (angle * i as f64).cos())
                .sum();
            let x = n as f64 / half as f64;
            sum * bessel_i0(beta * (1.0 - x * x).sqrt()) / bessel_i0(beta)
        })
        .collect();
    side[1..].iter().rev().chain(&side).copied().collect()
}

fn bessel_i0(x: f64) -> f64 {
    let (mut term, mut sum) = (1.0, 1.0);
    for k in 1..200 {
        term *= x * x / 4.0 / f64::from(k * k);
        sum += term;
    }
    sum
}
