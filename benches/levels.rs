//! Prints the noise next to sines of different levels at 2.8224 Mbit/s, once with the two
//! IIR shapers of the example and once with its feedback filters alone.
mod measure;
#[path = "../examples/support/mod.rs"]
mod support;

const BIT_RATE: f64 = 2_822_400.0;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let hulls = [
        support::hull(64, support::DITHER)?,
        support::filters(64, support::DITHER)?,
    ];
    println!("level,layers_and_filters_db,filters_alone_db");
    std::thread::scope(|scope| {
        let rows: Vec<_> = (1..=40)
            .map(|i| {
                let (level, hulls) = (f64::from(i) / 40.0, &hulls);
                scope.spawn(move || {
                    let noise = |hull| measure::noise_at(hull, level, BIT_RATE);
                    Ok::<_, laminar_hull_sdm::Error>((level, noise(&hulls[0])?, noise(&hulls[1])?))
                })
            })
            .collect();
        for row in rows {
            let (level, layers, filters) = row.join().expect("a measurement failed")?;
            println!("{level},{layers:.1},{filters:.1}");
        }
        Ok(())
    })
}
