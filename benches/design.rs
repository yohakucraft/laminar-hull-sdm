//! Compares feedback filters for different inputs and longest delays at 2.8224 Mbit/s.
mod measure;

use laminar_hull_sdm::{Error, Feedback, Hull};

const BIT_RATE: f64 = 2_822_400.0;
const DITHER: f64 = 0.05;

fn main() -> Result<(), Error> {
    println!("| Largest input | Delays up to 64 | Up to 256 | Up to 1024 |");
    println!("|---:|---:|---:|---:|");
    std::thread::scope(|scope| {
        let rows: Vec<_> = (1..=9)
            .map(|tenths| scope.spawn(move || row(f64::from(tenths) / 10.0)))
            .collect();
        for row in rows {
            println!("{}", row.join().expect("a measurement failed")?);
        }
        Ok(())
    })
}

fn row(amplitude: f64) -> Result<String, Error> {
    let mut row = format!("| {amplitude} |");
    for longest in [64, 256, 1024] {
        let filter = Feedback::design(20_000.0 / BIT_RATE, amplitude, DITHER, longest)?;
        let weights = filter.taps().len();
        let hull = Hull::new(DITHER, vec![(amplitude, filter)])?;
        let noise = measure::noise_at(&hull, amplitude, BIT_RATE)?;
        row += &format!(" {noise:.1} dB, {weights} weights |");
    }
    Ok(row)
}
