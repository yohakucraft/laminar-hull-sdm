# Laminar Hull SDM

[日本語](README.ja.md)

Stereo PCM to 1-bit sigma-delta modulation (DSD) in Rust, using only the standard library.

High-order 1-bit loops can overload on loud passages, so offline converters typically scan the whole track first and lower the gain. This crate converts in a single streaming pass without pre-scanning:

- The loop stays bounded for any input up to full scale and never has to be reset.
- Looking about 5 ms ahead, it uses low-noise shaping on quiet passages, trades in-band noise for headroom as the level rises, and reduces the gain only around peaks that would exceed a ceiling.
- For the same coefficients, output is bit-identical across CPUs and independent of how the input is split into blocks.

No interpolation filter presets are bundled; you pass in your own FIR stages.

## Use

Add this to `Cargo.toml` (Rust 1.85 or later):

```toml
[dependencies]
laminar-hull-sdm = { git = "https://github.com/yohakucraft/laminar-hull-sdm", tag = "v0.1.0" }
```

```rust
use laminar_hull_sdm::{Converter, Error, Hull, Interpolator, Settings, Shaper, Stage};

fn main() -> Result<(), Error> {
    // Placeholder 3-tap stage; pass your own FIR lowpass stages in real use.
    let double = Stage::new(2, 1, &[0.5, 1.0, 0.5])?;
    // 44.1 kHz × 2 × 2 × 2 × 8 = 2.8224 Mbit/s
    let interpolator = Interpolator::new(vec![double.clone(), double.clone(), double], 8)?;

    // Target passband up to 20 kHz. Design one error-feedback filter per input level,
    // with peak dither 0.05 and tap delays up to 256 bits.
    let band = 20_000.0 / 2_822_400.0;
    let hull = Hull::design(band, &[0.2, 0.4, 0.6, 0.8, 0.9], 0.05, 256)?;
    // Optional: layer two 7th-order IIR shapers for quiet inputs (up to 0.4 and 0.65),
    // handing off completely to the bounded feedback filters by 0.75.
    let quiet = Shaper::design(7, band, 1.5)?;
    let medium = Shaper::design(7, band, 1.3)?;
    let hull = hull.with_layers(vec![(0.4, quiet), (0.65, medium)], 0.75)?;

    // Default settings: gain 0.5, peak ceiling 0.8.
    let mut converter = Converter::new(&interpolator, &hull, 44_100.0, &Settings::default())?;
    let input = vec![[0.1, -0.1]; 4410]; // stereo frames [left, right]
    let mut bytes = Vec::new(); // [left, right] byte pairs (8 bits per byte)
    converter.push(&input, &mut bytes)?; // feed one block at a time
    let bits = converter.finish(&mut bytes)?;
    assert_eq!(bits, 64 * 4410);
    assert_eq!(converter.report().lowest_gain, 1.0); // no peak crossed the ceiling
    Ok(())
}
```

The `wav_to_dsf` example uses a small Kaiser-windowed FIR builder in [examples/support/mod.rs](examples/support/mod.rs) to convert a WAV file into DSF:

```sh
cargo run --release --example wav_to_dsf -- input.wav output.dsf
```

## How it works

### Keeping the loop bounded

Quantizing to 1 bit leaves an error $e_n$ at every step. An error-feedback loop adds weighted past errors to the next input $u_n$ and takes the sign, with triangular dither $d_n$ added just before the quantizer:

$$v_n = u_n + \sum_k h_k e_{n-k}, \qquad b_n = \mathrm{sign}(v_n + d_n), \qquad e_n = v_n - b_n$$

If peak dither is at most $D$ and every past error satisfied $|e_{n-k}| \le 1+D$, then

$$|v_n| \le |u_n| + (1+D)\sum_k |h_k|.$$

Whenever the right-hand side stays within $2+D$, the new error $|e_n|$ is again at most $1+D$, so the bound holds for every sample that follows. A filter's weights alone therefore fix the largest input amplitude it can safely accept.

### Sparse filters for each input level

In-band output noise is the error sequence shaped by $1-H(z)$. Given an input amplitude bound and a maximum tap delay, `Feedback::design` solves a convex optimization problem for the weights with the lowest in-band noise power. Only a small subset of delays end up non-zero: 4 to 26 taps in these results of `cargo bench --bench design` at 2.8224 Mbit/s:

| Largest input | Delays up to 64 | Up to 256 | Up to 1024 |
|---:|---:|---:|---:|
| 0.1 | −126.8 dB, 6 weights | −150.9 dB, 12 weights | −166.7 dB, 26 weights |
| 0.2 | −119.7 dB, 6 weights | −143.6 dB, 12 weights | −156.6 dB, 26 weights |
| 0.3 | −114.8 dB, 6 weights | −133.9 dB, 11 weights | −145.9 dB, 25 weights |
| 0.4 | −110.3 dB, 6 weights | −125.7 dB, 10 weights | −134.7 dB, 24 weights |
| 0.5 | −101.0 dB, 5 weights | −115.7 dB, 10 weights | −123.1 dB, 22 weights |
| 0.6 | −92.9 dB, 5 weights | −105.4 dB, 10 weights | −111.3 dB, 22 weights |
| 0.7 | −87.8 dB, 5 weights | −95.7 dB, 9 weights | −98.8 dB, 20 weights |
| 0.8 | −78.1 dB, 4 weights | −83.7 dB, 7 weights | −85.3 dB, 18 weights |
| 0.9 | −69.6 dB, 4 weights | −70.8 dB, 6 weights | −71.2 dB, 13 weights |

Noise from 0 to 20 kHz is measured alongside a 1 kHz sine at each row's amplitude limit and reported relative to a full-scale sine.

### Blending across the hull

Because the bound is linear in both $|u_n|$ and $|h_k|$, any convex blend of two filters satisfies the bound for the same blend of their input limits. A `Hull` holds an ordered set of such filters, tracks the upcoming input level a short distance ahead, and crossfades between the two filters bracketing that level.

At full scale (1.0), `Hull` always appends the single-tap filter $h_1 = 1$, which handles any input up to 1 at a higher noise floor.

### Layering IIR shapers for quiet inputs

At low amplitudes, a standard high-order IIR noise shaper (`Shaper`) achieves lower noise than these bounded FIR feedback filters, though it carries no worst-case bound of its own. `Hull::with_layers` runs one or more IIR shapers alongside the feedback filters on the shared error history, so they stay warm and hand off smoothly without fades or resets. If an IIR layer ever threatens to push the quantizer past $2+D$, the hull temporarily mixes in just enough of the bounded filter to keep the bound and lets that mix decay; `Report::pulls` counts how often the bounded filters had to step in.

![Noise next to a 1 kHz sine at 2.8224 Mbit/s, by the level of the sine, with and without the IIR layers](figures/noise-by-level.svg)

### Dither

On a constant input, a 1-bit loop can settle into short repeating patterns that add faint idle tones. Dither breaks up those patterns, at a cost: a larger $D$ tightens the weight budget in the bound, leaving more noise in the feedback filters and causing the IIR layers to be pulled back at lower input levels.

`cargo bench --bench dither` measures this trade-off at 2.8224 Mbit/s, redesigning the feedback filters for each dither value alongside the two IIR layers from the example above. Tones and noise are measured across silence and 31 constant DC inputs from 0.0001 to 0.125 (0.74 s each), while `Report::pulls` is summed across 16 higher DC levels from 0.15 to 0.9. Dither is specified by its peak amplitude, where full scale is 1.

| Loops | Dither | Noise, 0 to 20 kHz | Inputs with a tone | Loudest tone | Pulls at larger inputs |
|---|---:|---:|---:|---:|---:|
| Layers and filters | 0 | −155.0 to −148.5 dB | 15 of 32 | −161.8 dB | 0 |
| Layers and filters | 0.05 | −154.3 to −148.8 dB | 15 of 32 | −163.8 dB | 0 |
| Layers and filters | 0.1 | −151.9 to −148.7 dB | 5 of 32 | −170.2 dB | 0 |
| Layers and filters | 0.2 | −148.9 to −148.1 dB | 0 of 32 | none found | 2 |
| Layers and filters | 0.3 | −147.6 to −147.1 dB | 0 of 32 | none found | 514 |
| Filters alone | 0 | −148.6 to −146.2 dB | 15 of 32 | −157.5 dB | 0 |
| Filters alone | 0.05 | −146.4 to −142.8 dB | 13 of 32 | −159.4 dB | 0 |
| Filters alone | 0.1 | −143.7 to −136.2 dB | 15 of 32 | −140.1 dB | 0 |
| Filters alone | 0.2 | −137.1 to −129.8 dB | 15 of 32 | −132.7 dB | 0 |
| Filters alone | 0.3 | −131.4 to −127.6 dB | 15 of 32 | −133.1 dB | 0 |

The noise column gives the range from the least to the most noise found across the 32 inputs. With the IIR layers active, a dither of 0.2 clears every tone detected in the undithered run, whereas raising dither to 0.3 causes repeated pull-backs that add broadband noise.

With the feedback filters alone, extra dither does not clear the DC tones at this bit rate: from 0.1 upward, roughly as many inputs retain a tone as without dither, and both tone level and broadband noise rise.

The benchmark flags a tone when a bin stands at least 20 dB above its local noise floor, so weaker spikes can go uncounted, and only constant DC inputs were tested. All other benchmarks in this README use a dither of 0.05.

### Look-ahead peak ceiling

Upsampling can reconstruct inter-sample peaks higher than the PCM samples, including above full scale. Over short look-ahead blocks, a gain stage computes the highest gain guaranteed to keep the spline output below `Settings::ceiling`, ramping down smoothly ahead of a peak and recovering afterwards. Under the default settings, a 0.5× gain dip recovers in about 125 ms.

Further design notes and trade-offs are in [docs/design.md](docs/design.md).

## Accuracy

`cargo bench --bench accuracy` converts six sine tones between 50 Hz and 19.9 kHz at half full scale (0.5) and reads them back from the 1-bit stream. It uses the example filters and loops: the layered setup above at 2.8224 Mbit/s, and the bounded feedback filters alone at the higher bit rates. Each value is the worst case across the six frequencies and both channels.

| Input | Output | Level error | Delay | Noise, 0 to 20 kHz |
|---:|---:|---:|---:|---:|
| 44.1 kHz | 2.8224 Mbit/s | 0.00014 dB | −0.50 bit | −131.8 dB |
| 48 kHz | 2.8224 Mbit/s | 0.00052 dB | −0.30 bit | −131.8 dB |
| 44.1 kHz | 5.6448 Mbit/s | 0.00014 dB | −0.50 bit | −151.3 dB |
| 48 kHz | 5.6448 Mbit/s | 0.00053 dB | −0.10 bit | −151.3 dB |
| 44.1 kHz | 11.2896 Mbit/s | 0.00014 dB | −0.50 bit | −183.4 dB |
| 48 kHz | 11.2896 Mbit/s | 0.00053 dB | +0.30 bit | −183.8 dB |

The noise figure includes harmonic distortion and is relative to a full-scale sine. These numbers are computed directly from the bit stream; playback through a real DAC adds its own analog noise.

`cargo bench --bench speed` measures throughput on your machine.

### Reproduce

```sh
cargo bench --bench accuracy > results/accuracy.md
cargo bench --bench design > results/design.md
cargo bench --bench dither > results/dither.md
cargo bench --bench levels > results/levels.csv
python scripts/plot.py   # draws figures/noise-by-level.svg, standard library only
```

The files in [results](results) were generated with Rust 1.95.0 on Windows 11 (x86-64). Other platforms may round standard-library trig functions slightly differently during filter design, shifting the last digits.

## Limitations

- Stereo only, with `f64` samples normalized to `±1` full scale.
- Staying bounded does not keep the output quiet near full scale: in-band noise rises with level, reaching −45 dB for a full-scale sine. The default gain (0.5) and ceiling (0.8) stay clear of that range.
- After a loud passage, the envelope decays gradually back toward its low-level mix rather than switching at once (taking about 80 ms to fall from 0.8 to 0.4 by default), so the noise floor takes the same time to settle.
- Lowering the gain around inter-sample peaks alters dynamics locally. Setting `ceiling: None` disables gain riding, clips anything exceeding `±1`, and records the clipped sample count in `Report::cut_off`.
- A 1-bit stream carries strong ultrasonic quantization noise above the audio band; whatever plays or decodes it must lowpass-filter that noise out.
- Steady or near-silent inputs can produce faint idle tones depending on the [dither](#dither) and loop setup; our tone check only tested constant DC inputs.

## Background

Laminar Hull SDM was developed alongside a desktop audio player that is still in progress. The name combines laminar flow with two senses of hull: the convex hull spanned by the feedback filters, and the hull of a ship.

Yohaku Craft ([@yohakucraft](https://x.com/yohakucraft)) set the scope, decided what to test and publish, and takes responsibility for this repository. AI tools (Claude, ChatGPT, and Gemini) were used for research, implementation, tests, and drafting.

## License

Licensed under either of the [Apache License, Version 2.0](LICENSE-APACHE) or the [MIT license](LICENSE-MIT), at your option. This covers the code, text, figures and data alike.

Unless you explicitly state otherwise, any contribution intentionally submitted for inclusion in the work by you, as defined in the Apache-2.0 license, shall be dual licensed as above, without any additional terms or conditions.
