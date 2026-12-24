//! Turns a stereo WAV file (44.1 or 48 kHz; 16, 24 or 32-bit integers) into a DSF file at
//! 2.8224 Mbit/s: `cargo run --release --example wav_to_dsf -- input.wav output.dsf`
mod support;

use laminar_hull_sdm::{Converter, Settings};
use std::{env, error::Error, fs};

const BIT_RATE: u32 = 2_822_400;
const BLOCK: usize = 4096;

fn main() -> Result<(), Box<dyn Error>> {
    let paths: Vec<_> = env::args_os().skip(1).collect();
    let [source, target] = &paths[..] else {
        return Err("usage: wav_to_dsf input.wav output.dsf".into());
    };
    let (rate, input) =
        read_wav(&fs::read(source)?).ok_or("not a stereo WAV file of 16, 24 or 32 bits")?;
    let interpolator = support::interpolator(rate, 64)?;

    let hull = support::hull(64, support::DITHER)?;
    let settings = Settings::default();
    let mut converter = Converter::new(&interpolator, &hull, f64::from(rate), &settings)?;
    let mut bytes = Vec::new();
    converter.push(&input, &mut bytes)?;
    let bits = converter.finish(&mut bytes)?;
    // An existing file is not overwritten.
    let mut file = fs::File::create_new(target)?;
    std::io::Write::write_all(&mut file, &dsf(&bytes, bits))?;
    println!(
        "{bits} bits per channel, gain at its lowest {:.2} dB",
        20.0 * converter.report().lowest_gain.log10()
    );
    Ok(())
}

fn read_wav(file: &[u8]) -> Option<(u32, Vec<[f64; 2]>)> {
    if file.get(..4)? != b"RIFF" || file.get(8..12)? != b"WAVE" {
        return None;
    }
    let (mut rest, mut format) = (&file[12..], None);
    loop {
        let size = u32::from_le_bytes(rest.get(4..8)?.try_into().ok()?) as usize;
        let body = &rest[8..];
        let body = &body[..size.min(body.len())];
        match &rest[..4] {
            b"fmt " => {
                let u16_at =
                    |i: usize| Some(u16::from_le_bytes(body.get(i..i + 2)?.try_into().ok()?));
                // 0xFFFE keeps the actual format in a longer header.
                let kind = if u16_at(0)? == 0xFFFE {
                    u16_at(24)?
                } else {
                    u16_at(0)?
                };
                let rate = u32::from_le_bytes(body.get(4..8)?.try_into().ok()?);
                if kind != 1 || u16_at(2)? != 2 {
                    return None;
                }
                format = Some((rate, usize::from(u16_at(14)?)));
            }
            b"data" => {
                let (rate, bits) = format?;
                if !matches!(bits, 16 | 24 | 32) {
                    return None;
                }
                let sample = |b: &[u8]| {
                    let mut word = [0; 4];
                    word[4 - b.len()..].copy_from_slice(b);
                    f64::from(i32::from_le_bytes(word)) / 2_147_483_648.0
                };
                let frames = body.chunks_exact(bits / 4);
                let pair = |f: &[u8]| [sample(&f[..bits / 8]), sample(&f[bits / 8..])];
                return Some((rate, frames.map(pair).collect()));
            }
            _ => {}
        }
        rest = rest.get(8 + size.next_multiple_of(2)..)?;
    }
}

fn dsf(bytes: &[[u8; 2]], bits: u64) -> Vec<u8> {
    let blocks = bytes.len().div_ceil(BLOCK);
    let data = (2 * BLOCK * blocks) as u64;
    let mut out = Vec::new();
    out.extend_from_slice(b"DSD ");
    for v in [28, 28 + 52 + 12 + data, 0] {
        out.extend_from_slice(&u64::to_le_bytes(v));
    }
    out.extend_from_slice(b"fmt ");
    out.extend_from_slice(&52_u64.to_le_bytes());
    // Version, format (raw), channel type (stereo), channels, rate, bits per sample.
    for v in [1, 0, 2, 2, BIT_RATE, 1] {
        out.extend_from_slice(&u32::to_le_bytes(v));
    }
    out.extend_from_slice(&bits.to_le_bytes());
    out.extend_from_slice(&(BLOCK as u32).to_le_bytes());
    out.extend_from_slice(&[0; 4]);
    out.extend_from_slice(b"data");
    out.extend_from_slice(&(12 + data).to_le_bytes());
    // Blocks of one channel at a time, with the earliest bit at the bottom of each byte.
    for block in bytes.chunks(BLOCK) {
        for channel in 0..2 {
            out.extend(block.iter().map(|b| b[channel].reverse_bits()));
            out.resize(out.len() + BLOCK - block.len(), 0);
        }
    }
    out
}
