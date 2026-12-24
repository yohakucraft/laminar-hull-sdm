//! Converts sines and measures their level, their time and the noise in the audio band.
mod measure;
#[path = "../examples/support/mod.rs"]
mod support;

use laminar_hull_sdm::{Converter, Settings};
use std::f64::consts::TAU;

const N: usize = 1 << 20;
const START: usize = 1 << 15;
const LEVEL: f64 = 0.5;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    println!("| Input | Output | Level error | Delay | Noise, 0 to 20 kHz |");
    println!("|---:|---:|---:|---:|---:|");
    for (input_rate, multiple) in [
        (44_100, 64),
        (48_000, 64),
        (44_100, 128),
        (48_000, 128),
        (44_100, 256),
        (48_000, 256),
    ] {
        let interpolator = support::interpolator(input_rate, multiple)?;
        let hull = support::hull(multiple, support::DITHER)?;
        let bit_rate = multiple as f64 * 44_100.0;
        let ratio = bit_rate / f64::from(input_rate);
        let settings = Settings {
            gain: 1.0,
            ..Settings::default()
        };
        let mut converter = Converter::new(&interpolator, &hull, f64::from(input_rate), &settings)?;
        let (mut level_error, mut delay, mut noise) = (0.0_f64, 0.0_f64, f64::NEG_INFINITY);
        for hz in [50.0, 1000.0, 5000.0, 10_000.0, 15_000.0, 19_900.0] {
            // A whole number of cycles within the measured span.
            let k = (hz / bit_rate * N as f64).round() as usize;
            let cycles = k as f64 / N as f64 * ratio;
            let input: Vec<[f64; 2]> = (0..((N + 2 * START) as f64 / ratio) as usize)
                .map(|n| [LEVEL * (TAU * (cycles * n as f64).fract()).sin(); 2])
                .collect();
            let mut bytes = Vec::new();
            converter.restart();
            converter.push(&input, &mut bytes)?;
            converter.finish(&mut bytes)?;
            let report = converter.report();
            assert_eq!((report.lowest_gain, report.pulls), (1.0, [0, 0]));
            for channel in 0..2 {
                let bins = measure::spectrum(&bytes, channel, START, N);
                let is = measure::read_sine(&bins, START, k, LEVEL, bit_rate);
                level_error = level_error.max(is.gain_db.abs());
                noise = noise.max(is.noise_db);
                if is.delay.abs() > delay.abs() {
                    delay = is.delay;
                }
            }
        }
        println!(
            "| {input_rate} Hz | {:.4} Mbit/s | {level_error:.5} dB | {delay:+.2} bit | {noise:.1} dB |",
            bit_rate / 1e6
        );
    }
    Ok(())
}
