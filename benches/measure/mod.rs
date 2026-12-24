//! Reads a sine and the noise around it back from the bits. The tests use it as well.
#![allow(dead_code)] // Not every bench needs all of it.

use laminar_hull_sdm::{Converter, Error, Hull, Interpolator, Settings};
use std::f64::consts::{PI, TAU};

/// Power per frequency bin of one channel, from `n` bits after `start`, and the complex bins.
///
/// A Hann window keeps the strong noise above the audio band out of the low bins. The powers
/// add up to the mean square of the signal, and a tone on bin `k` covers `k - 1` to `k + 1`.
pub fn spectrum(bytes: &[[u8; 2]], channel: usize, start: usize, n: usize) -> Vec<Bin> {
    let samples = (0..n).map(|i| {
        let at = start + i;
        let bit = bytes[at / 8][channel] >> (7 - at % 8) & 1;
        let window = 0.5 - 0.5 * (TAU * i as f64 / n as f64).cos();
        [(2.0 * f64::from(bit) - 1.0) * window, 0.0]
    });
    let mut x: Vec<[f64; 2]> = samples.collect();
    fft(&mut x);
    x.truncate(n / 2);
    let scale = 2.0 / (0.375 * (n as f64).powi(2));
    x.iter()
        .map(|c| Bin {
            power: scale * (c[0] * c[0] + c[1] * c[1]),
            phase: c[1].atan2(c[0]),
        })
        .collect()
}

pub struct Bin {
    pub power: f64,
    pub phase: f64,
}

/// In-place radix-2 transform. The length must be a power of two.
fn fft(x: &mut [[f64; 2]]) {
    let n = x.len();
    assert!(n.is_power_of_two());
    for i in 0..n {
        let j = i.reverse_bits() >> (usize::BITS - n.trailing_zeros());
        if i < j {
            x.swap(i, j);
        }
    }
    let mut size = 2;
    while size <= n {
        let turns: Vec<[f64; 2]> = (0..size / 2)
            .map(|k| {
                let (sin, cos) = (-TAU * k as f64 / size as f64).sin_cos();
                [cos, sin]
            })
            .collect();
        for block in x.chunks_exact_mut(size) {
            let (low, high) = block.split_at_mut(size / 2);
            for ((a, b), w) in low.iter_mut().zip(high).zip(&turns) {
                let t = [b[0] * w[0] - b[1] * w[1], b[0] * w[1] + b[1] * w[0]];
                *b = [a[0] - t[0], a[1] - t[1]];
                *a = [a[0] + t[0], a[1] + t[1]];
            }
        }
        size *= 2;
    }
}

/// What became of a sine, measured over the first 20 kHz of the output.
pub struct Reading {
    /// Output level over input level, in dB.
    pub gain_db: f64,
    /// Everything but the sine, relative to a full-scale sine, in dB.
    pub noise_db: f64,
    /// How late the sine is, in bits.
    pub delay: f64,
}

/// Reads bin `k` of `n` bits after `start`, where a sine of this `level` and of `k / n` cycles
/// per bit started at bit 0 with phase 0. `k` must be at least 3.
pub fn read_sine(bins: &[Bin], start: usize, k: usize, level: f64, bit_rate: f64) -> Reading {
    let n = 2 * bins.len();
    let sum = |bins: &[Bin]| bins.iter().map(|b| b.power).sum::<f64>();
    let last = (20_000.0 / bit_rate * n as f64) as usize;
    // Bins 0 and 1 hold the constant part.
    let noise = sum(&bins[2..k - 1]) + sum(&bins[k + 2..=last]);
    let cycles = k as f64 / n as f64;
    // The phase of a sine is -90 degrees where that of a cosine is 0.
    let turn = TAU * (cycles * start as f64).fract() - PI / 2.0 - bins[k].phase;
    Reading {
        gain_db: 10.0 * (sum(&bins[k - 1..=k + 1]) / (level * level / 2.0)).log10(),
        noise_db: 10.0 * (noise / 0.5).log10(),
        delay: (turn + PI).rem_euclid(TAU) - PI,
    }
    .per_bit(cycles)
}

impl Reading {
    fn per_bit(mut self, cycles: f64) -> Self {
        self.delay /= TAU * cycles;
        self
    }
}

/// The noise from 0 to 20 kHz next to a 1 kHz sine that drives the loop directly, in dB.
pub fn noise_at(hull: &Hull, level: f64, bit_rate: f64) -> Result<f64, Error> {
    const N: usize = 1 << 20;
    const START: usize = 1 << 15;
    let k = (1000.0 / bit_rate * N as f64).round() as usize;
    let turn = k as f64 / N as f64;
    let sine: Vec<[f64; 2]> = (0..N + 2 * START)
        .map(|n| [level * (TAU * (turn * n as f64).fract()).sin(); 2])
        .collect();
    let direct = Interpolator::new(Vec::new(), 1)?;
    let settings = Settings {
        gain: 1.0,
        ceiling: None,
        ..Settings::default()
    };
    let mut converter = Converter::new(&direct, hull, bit_rate, &settings)?;
    let mut bytes = Vec::new();
    converter.push(&sine, &mut bytes)?;
    assert_eq!(converter.report().pulls, [0, 0]);
    let bins = spectrum(&bytes, 0, START, N);
    Ok(read_sine(&bins, START, k, level, bit_rate).noise_db)
}
