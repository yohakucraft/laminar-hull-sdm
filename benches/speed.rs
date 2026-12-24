//! Measures the speed of one thread. Close other programs before you trust the numbers.
#[path = "../examples/support/mod.rs"]
mod support;

use laminar_hull_sdm::{Converter, Settings};
use std::{hint::black_box, time::Instant};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    println!("| Input | Output | Seconds of audio per second |");
    println!("|---:|---:|---:|");
    for (input_rate, multiple) in [(44_100, 64), (48_000, 64), (44_100, 128), (44_100, 256)] {
        let interpolator = support::interpolator(input_rate, multiple)?;
        let hull = support::hull(multiple, support::DITHER)?;
        let rate = f64::from(input_rate);
        let mut converter = Converter::new(&interpolator, &hull, rate, &Settings::default())?;
        let input: Vec<[f64; 2]> = (0..input_rate)
            .map(|n| {
                [
                    0.4 * (0.05 * f64::from(n)).sin(),
                    0.4 * (0.07 * f64::from(n)).cos(),
                ]
            })
            .collect();
        let mut out = Vec::new();
        let mut seconds: Vec<f64> = Vec::new();
        for _ in 0..15 {
            converter.restart();
            out.clear();
            let start = Instant::now();
            for block in input.chunks(1024) {
                converter.push(black_box(block), &mut out)?;
            }
            seconds.push(start.elapsed().as_secs_f64());
            black_box(&out);
        }
        seconds.sort_by(f64::total_cmp);
        println!(
            "| {input_rate} Hz | {:.4} Mbit/s | {:.0} |",
            f64::from(multiple as u32) * 0.0441,
            1.0 / seconds[seconds.len() / 2]
        );
    }
    Ok(())
}
