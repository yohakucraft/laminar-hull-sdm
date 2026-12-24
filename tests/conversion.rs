//! The behaviour of the public interface, with the filters of the examples.
#[path = "../benches/measure/mod.rs"]
mod measure;
#[path = "../examples/support/mod.rs"]
mod support;

use laminar_hull_sdm::{
    Converter, Error, Feedback, Hull, Interpolator, Pace, Settings, Shaper, Stage, spline_gain,
};
use std::f64::consts::TAU;

/// The largest error the filters allow.
const BOUND: f64 = 1.0 + support::DITHER + 1e-12;

fn sine(frames: usize, cycles: f64, level: f64) -> Vec<[f64; 2]> {
    let value = |n: usize| level * (TAU * (cycles * n as f64).fract()).sin();
    (0..frames).map(|n| [value(n), value(n)]).collect()
}

/// White noise that covers `-level..level`.
fn noise(frames: usize, level: f64) -> Vec<[f64; 2]> {
    let mut state = 1_u32;
    let mut next = || {
        state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        f64::from(state as i32) / 2_147_483_648.0 * level
    };
    (0..frames).map(|_| [next(), next()]).collect()
}

fn convert(converter: &mut Converter, input: &[[f64; 2]]) -> (Vec<[u8; 2]>, u64) {
    let mut out = Vec::new();
    converter.push(input, &mut out).unwrap();
    let bits = converter.finish(&mut out).unwrap();
    assert_eq!(out.len() as u64, bits.div_ceil(8));
    (out, bits)
}

fn converter(rate: u32, multiple: usize, settings: &Settings) -> Converter {
    let interpolator = support::interpolator(rate, multiple).unwrap();
    let hull = support::hull(multiple, support::DITHER).unwrap();
    Converter::new(&interpolator, &hull, f64::from(rate), settings).unwrap()
}

/// A sine keeps its level and its time, and the noise in the audio band stays low.
#[test]
fn a_sine_arrives_unchanged_and_on_time() {
    const N: usize = 1 << 18;
    const START: usize = 1 << 15;
    for (rate, multiple, limit_db) in [
        (44_100, 64, -110.0),
        (48_000, 64, -110.0),
        (44_100, 128, -130.0),
    ] {
        let bit_rate = multiple as f64 * 44_100.0;
        let ratio = bit_rate / f64::from(rate);
        for hz in [1000.0, 19_000.0] {
            let k = (hz / bit_rate * N as f64).round() as usize;
            let frames = ((N + 2 * START) as f64 / ratio) as usize;
            let input = sine(frames, k as f64 / N as f64 * ratio, 1.0);
            let mut converter = converter(rate, multiple, &Settings::default());
            let (bytes, _) = convert(&mut converter, &input);
            assert_eq!(converter.report().lowest_gain, 1.0);
            for ch in 0..2 {
                let bins = measure::spectrum(&bytes, ch, START, N);
                let is = measure::read_sine(&bins, START, k, 0.5, bit_rate);
                let name = format!(
                    "{rate} x{multiple} {hz} Hz: {} {} {}",
                    is.gain_db, is.noise_db, is.delay
                );
                assert!(is.gain_db.abs() < 1e-3, "{name}");
                assert!(is.noise_db < limit_db, "{name}");
                assert!(is.delay.abs() <= 0.51, "{name}");
            }
        }
    }
}

#[test]
fn blocks_and_restarts_do_not_change_the_bits() {
    let input = noise(3001, 1.5);
    for rate in [44_100, 48_000] {
        let mut converter = converter(rate, 64, &Settings::default());
        let whole = convert(&mut converter, &input);
        let report = converter.report();
        assert!(report.lowest_gain < 1.0);
        for size in [1, 7, 64, 1000] {
            converter.restart();
            let mut out = Vec::new();
            for block in input.chunks(size) {
                converter.push(block, &mut out).unwrap();
            }
            let bits = converter.finish(&mut out).unwrap();
            assert!((out, bits) == whole, "{rate}, blocks of {size}");
            assert_eq!(converter.report(), report);
        }
    }
}

/// Noise, square waves and silence at any level, with and without the guard.
#[test]
fn no_input_takes_the_loop_out_of_bounds() {
    let square = |frames: usize, half: usize, level: f64| -> Vec<[f64; 2]> {
        let sign = |n: usize| if n / half % 2 == 0 { level } else { -level };
        (0..frames).map(|n| [sign(n), sign(n + half / 2)]).collect()
    };
    let mut inputs = vec![vec![[0.0; 2]; 2000], vec![[1.0, -1.0]; 2000]];
    for level in [0.5, 1.0, 2.0, 1e6, 1e300] {
        inputs.push(noise(3000, level));
        inputs.push(square(3000, 100, level));
    }
    for ceiling in [Some(0.8), Some(1.0), None] {
        for gain in [0.5, 1.0] {
            let settings = Settings {
                gain,
                ceiling,
                ..Settings::default()
            };
            for multiple in [64, 128] {
                let mut converter = converter(44_100, multiple, &settings);
                for (i, input) in inputs.iter().enumerate() {
                    converter.restart();
                    convert(&mut converter, input);
                    let report = converter.report();
                    let name = format!("{settings:?}, x{multiple}, input {i}: {report:?}");
                    assert!(report.largest_error.iter().all(|e| *e <= BOUND), "{name}");
                    assert!(report.cut_off == [0, 0] || ceiling.is_none(), "{name}");
                }
            }
        }
    }
}

/// The samples of the largest finite size overflow in the filters. The next track does not
/// notice.
#[test]
fn an_overflow_does_not_outlast_its_stream() {
    let input = noise(1000, 0.5);
    let mut converter = converter(44_100, 64, &Settings::default());
    let wanted = convert(&mut converter, &input);
    converter.restart();
    convert(&mut converter, &[[f64::MAX, -f64::MAX]; 1000]);
    assert!(converter.report().largest_error.iter().all(|e| *e <= BOUND));
    converter.restart();
    assert!(convert(&mut converter, &input) == wanted);
}

/// A short burst of 12 dB above full scale in the middle of a quiet sine.
#[test]
fn a_burst_lowers_the_gain_only_around_itself() {
    const N: usize = 1 << 17;
    let quiet = |n: usize| 0.2 * (TAU * (n as f64 / 32.0).fract()).sin();
    let input: Vec<[f64; 2]> = (0..20_000)
        .map(|n| {
            [
                quiet(n) * if (9000..9032).contains(&n) { 20.0 } else { 1.0 },
                0.0,
            ]
        })
        .collect();
    for linked in [true, false] {
        let settings = Settings {
            linked,
            ..Settings::default()
        };
        let mut converter = converter(44_100, 64, &settings);
        let (bytes, _) = convert(&mut converter, &input);
        let report = converter.report();
        assert!(report.lowest_gain > 0.3 && report.lowest_gain < 0.5);
        for start in [4000 * 64, 17_000 * 64] {
            let bins = measure::spectrum(&bytes, 0, start, N);
            let is = measure::read_sine(&bins, start, N / 64 / 32, 0.1, 64.0 * 44_100.0);
            assert!(
                is.gain_db.abs() < 1e-3 && is.noise_db < -120.0,
                "{start} {}",
                is.gain_db
            );
        }
    }
}

#[test]
fn the_unused_low_bits_are_zero() {
    let mut converter = converter(48_000, 64, &Settings::default());
    for frames in [0, 1, 2, 3, 79, 80, 81, 500] {
        converter.restart();
        let (bytes, bits) = convert(&mut converter, &sine(frames, 0.01, 0.5));
        assert_eq!(bits, (frames as u64 * 294).div_ceil(5));
        if bits % 8 != 0 {
            let rest = bytes.last().unwrap().map(|b| b << (bits % 8));
            assert_eq!(rest, [0, 0]);
        }
    }
}

#[test]
fn refused_calls_change_nothing() {
    let input = sine(500, 0.01, 0.5);
    let mut converter = converter(44_100, 64, &Settings::default());
    let whole = convert(&mut converter, &input);
    let mut more = vec![[1, 2]];
    assert_eq!(converter.push(&input, &mut more), Err(Error::Finished));
    assert_eq!(converter.finish(&mut more), Err(Error::Finished));
    assert_eq!(more, [[1, 2]]);

    converter.restart();
    let mut out = Vec::new();
    converter.push(&input[..300], &mut out).unwrap();
    let before = out.clone();
    for bad in [f64::NAN, f64::INFINITY] {
        let broken = [[0.1, 0.1], [0.1, bad]];
        assert_eq!(converter.push(&broken, &mut out), Err(Error::Sample));
    }
    assert!(out == before);
    converter.push(&input[300..], &mut out).unwrap();
    let bits = converter.finish(&mut out).unwrap();
    assert!((out, bits) == whole);
}

#[test]
fn unusable_setups_are_refused() {
    assert_eq!(Stage::new(0, 1, &[1.0]), Err(Error::Stage));
    assert_eq!(Stage::new(1, 5000, &[1.0]), Err(Error::Stage));
    assert_eq!(Stage::new(2, 1, &[]), Err(Error::Stage));
    assert_eq!(Stage::new(2, 1, &[f64::NAN]), Err(Error::Stage));
    for ratio in [0, 257] {
        let interpolator = Interpolator::new(vec![], ratio);
        assert_eq!(interpolator.unwrap_err(), Error::SplineRatio);
    }
    let huge = vec![Stage::new(4096, 1, &[1.0]).unwrap(); 12];
    assert_eq!(Interpolator::new(huge, 1).unwrap_err(), Error::Stage);

    let interpolator = support::interpolator(44_100, 64).unwrap();
    assert_eq!(interpolator.bits(u64::MAX), Err(Error::TooLong));
    let hull = support::hull(64, support::DITHER).unwrap();
    let refused = |rate: f64, settings: Settings| {
        let converter = Converter::new(&interpolator, &hull, rate, &settings);
        assert_eq!(
            converter.unwrap_err(),
            Error::Settings,
            "{rate} {settings:?}"
        );
    };
    let usual = Settings::default();
    for rate in [0.0, -44_100.0, f64::NAN, f64::INFINITY] {
        refused(rate, usual);
    }
    for bad in [-0.1, f64::NAN, f64::INFINITY] {
        refused(44_100.0, Settings { gain: bad, ..usual });
        let ceiling = Some(bad);
        refused(44_100.0, Settings { ceiling, ..usual });
        for pace in [
            Pace {
                tile: bad,
                ..usual.guard
            },
            Pace {
                rise: bad,
                ..usual.guard
            },
            Pace {
                fall: bad,
                ..usual.guard
            },
        ] {
            refused(
                44_100.0,
                Settings {
                    guard: pace,
                    ..usual
                },
            );
            refused(
                44_100.0,
                Settings {
                    envelope: pace,
                    ..usual
                },
            );
        }
    }
}

/// The other tests compare a machine with itself. Nothing here depends on the sine function of
/// the platform, so every machine has to give the recorded bits.
#[test]
fn the_bits_match_a_recording() {
    let stages = vec![
        Stage::new(2, 1, &[-0.0625, 0.0, 0.5625, 1.0, 0.5625, 0.0, -0.0625]).unwrap(),
        Stage::new(3, 2, &[0.1, 0.3, 0.7, 0.9, 0.7, 0.3]).unwrap(),
    ];
    let interpolator = Interpolator::new(stages, 24).unwrap();
    let filter = |taps| Feedback::new(taps).unwrap();
    let levels = vec![
        (0.4, filter(&[(1, 1.125), (9, -0.25), (40, 0.125)])),
        (0.7, filter(&[(1, 1.0625), (12, -0.125), (50, 0.0625)])),
    ];
    let shaper = Shaper::new(&[0.54, 0.13, 0.017, 0.0012, 0.00004], &[0.0002, 0.0005]).unwrap();
    let hull = Hull::new(0.05, levels).unwrap();
    let hull = hull.with_layers(vec![(0.3, shaper)], 0.5).unwrap();
    let settings = Settings {
        gain: 0.9,
        ..Settings::default()
    };
    let mut converter = Converter::new(&interpolator, &hull, 44_100.0, &settings).unwrap();
    // Quiet at first, then louder than full scale.
    let mut input = noise(4000, 1.2);
    for frame in &mut input[..2500] {
        *frame = frame.map(|v| v * 0.25);
    }
    let (bytes, bits) = convert(&mut converter, &input);
    assert_eq!(bits, 4000 * 72);
    assert!(converter.report().lowest_gain < 1.0);
    // FNV-1a
    let hash = bytes
        .as_flattened()
        .iter()
        .fold(0xCBF2_9CE4_8422_2325, |h: u64, &byte| {
            (h ^ u64::from(byte)).wrapping_mul(0x0100_0000_01B3)
        });
    assert_eq!(hash, 0x017F_2A08_7574_5FD9);
}

#[test]
fn the_spline_loses_little_at_the_top_of_the_band() {
    assert_eq!(spline_gain(0.0, 8), 1.0);
    assert!(spline_gain(20.0 / 352.8, 8) > 0.97);
}
