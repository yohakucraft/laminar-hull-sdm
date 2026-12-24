//! Looks for tones in the output of constant inputs, for different amounts of dither, at
//! 2.8224 Mbit/s. Counts as well how often the filters have to pull the IIR shapers back.
mod measure;
#[path = "../examples/support/mod.rs"]
mod support;

use laminar_hull_sdm::{Converter, Error, Hull, Interpolator, Settings};

const BIT_RATE: f64 = 2_822_400.0;
const N: usize = 1 << 21;
const START: usize = 1 << 16;
/// Bins on each side that a bin is compared with.
const AROUND: usize = 40;

fn main() -> Result<(), Error> {
    // Silence, 15 levels from 0.0001 to 0.1 in equal ratios, and 16 simple fractions, which
    // are the likeliest to repeat a short pattern.
    let steps = (0..15).map(|i| 1e-4 * 1000_f64.powf(f64::from(i) / 14.0));
    let fractions = [
        1024, 768, 512, 384, 256, 192, 128, 96, 64, 48, 32, 24, 16, 12, 10, 8,
    ];
    let inputs: Vec<f64> = std::iter::once(0.0)
        .chain(steps)
        .chain(fractions.map(|n| 1.0 / f64::from(n)))
        .collect();

    println!(
        "| Loops | Dither | Noise, 0 to 20 kHz | Inputs with a tone | Loudest tone | Pulls at larger inputs |"
    );
    println!("|---|---:|---:|---:|---:|---:|");
    std::thread::scope(|scope| {
        let inputs = &inputs;
        let rows = ["Layers and filters", "Filters alone"].map(|name| {
            [0.0, 0.05, 0.1, 0.2, 0.3].map(|dither| {
                scope.spawn(move || {
                    let hull = match name {
                        "Filters alone" => support::filters(64, dither)?,
                        _ => support::hull(64, dither)?,
                    };
                    Ok::<_, Error>(format!("| {name} | {dither} | {} |", row(&hull, inputs)?))
                })
            })
        });
        for row in rows.into_iter().flatten() {
            println!("{}", row.join().expect("a measurement failed")?);
        }
        Ok(())
    })
}

fn row(hull: &Hull, inputs: &[f64]) -> Result<String, Error> {
    let direct = Interpolator::new(Vec::new(), 1)?;
    let settings = Settings {
        gain: 1.0,
        ceiling: None,
        ..Settings::default()
    };
    let mut converter = Converter::new(&direct, hull, BIT_RATE, &settings)?;
    let mut convert = |left: f64, right: f64| {
        let mut bytes = Vec::new();
        converter.restart();
        converter.push(&vec![[left, right]; N + 2 * START], &mut bytes)?;
        Ok::<_, Error>((bytes, converter.report().pulls))
    };
    let (mut lowest, mut highest) = (f64::INFINITY, 0.0_f64);
    let (mut count, mut loudest) = (0, 0.0_f64);
    for pair in inputs.chunks_exact(2) {
        let (bytes, pulls) = convert(pair[0], pair[1])?;
        assert_eq!(pulls, [0, 0]);
        for channel in 0..2 {
            let bins = measure::spectrum(&bytes, channel, START, N);
            let last = (20_000.0 / BIT_RATE * N as f64) as usize;
            // Bins 0 and 1 hold the constant itself.
            let noise = bins[2..=last].iter().map(|b| b.power).sum();
            (lowest, highest) = (lowest.min(noise), highest.max(noise));
            let tone = tone(&bins[..last + 1 + AROUND], last);
            count += usize::from(tone > 0.0);
            loudest = loudest.max(tone);
        }
    }
    // 0.15 to 0.9 in steps of 0.05, two at a time.
    let mut pulls = 0;
    for i in (3..19).step_by(2) {
        let (_, more) = convert(f64::from(i) / 20.0, f64::from(i + 1) / 20.0)?;
        pulls += more[0] + more[1];
    }
    // Relative to a full-scale sine.
    let db = |power: f64| format!("{:.1}", 10.0 * (power / 0.5).log10());
    let loudest = if count == 0 {
        "none found".into()
    } else {
        format!("{} dB", db(loudest))
    };
    Ok(format!(
        "{} to {} dB | {count} of {} | {loudest} | {pulls}",
        db(lowest),
        db(highest),
        inputs.len()
    ))
}

/// Power of the largest tone from 20 Hz up to bin `last`, or 0.
///
/// A bin counts as a tone if it stands 20 dB above the median of the bins around it, which noise
/// alone practically never does.
fn tone(bins: &[measure::Bin], last: usize) -> f64 {
    let first = (20.0 / BIT_RATE * N as f64).ceil() as usize;
    let mut largest = 0.0_f64;
    for i in first..=last {
        let near = (i.saturating_sub(AROUND).max(2)..=i + AROUND).filter(|j| j.abs_diff(i) > 3);
        let mut near: Vec<f64> = near.map(|j| bins[j].power).collect();
        near.sort_by(f64::total_cmp);
        if bins[i].power > 100.0 * near[near.len() / 2] {
            let power = bins[i - 1..=i + 1].iter().map(|b| b.power).sum();
            largest = largest.max(power);
        }
    }
    largest
}
