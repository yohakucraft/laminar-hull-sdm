//! The amplitude that the loop has to be ready for, seen a little ahead.

use crate::follow::{Follower, Pace, curve};

#[derive(Debug, Clone)]
pub(crate) struct Envelope {
    curve: Vec<f64>,
    followers: [Follower; 2],
    /// Samples not released yet. The last, incomplete tile starts at `current`.
    samples: [Vec<f64>; 2],
    current: usize,
    peaks: [f64; 2],
    levels: [Vec<f64>; 2],
}

impl Envelope {
    pub fn new(pace: &Pace, tile: usize) -> Self {
        let mut envelope = Self {
            curve: curve(tile),
            followers: [Follower::new(pace), Follower::new(pace)],
            samples: [Vec::new(), Vec::new()],
            current: 0,
            peaks: [0.0; 2],
            levels: [vec![0.0; tile], vec![0.0; tile]],
        };
        envelope.restart();
        envelope
    }

    pub fn restart(&mut self) {
        for follower in &mut self.followers {
            follower.restart();
            follower.push(0.0);
        }
        self.samples.iter_mut().for_each(Vec::clear);
        self.current = 0;
        self.peaks = [0.0; 2];
    }

    /// Hands every tile whose level has become certain to `sink`: the samples of both
    /// channels, and a level for each sample that is no smaller than its magnitude.
    pub fn process(
        &mut self,
        mut input: [&[f64]; 2],
        mut sink: impl FnMut([&[f64]; 2], [&[f64]; 2]),
    ) {
        let tile = self.curve.len();
        while !input[0].is_empty() {
            let missing = self.current + tile - self.samples[0].len();
            let count = missing.min(input[0].len());
            for (ch, input) in input.iter_mut().enumerate() {
                let (part, rest) = input.split_at(count);
                self.samples[ch].extend_from_slice(part);
                self.peaks[ch] = self.peaks[ch].max(largest(part));
                *input = rest;
            }
            if count < missing {
                return;
            }
            self.current += tile;
            let ends = [0, 1].map(|ch| self.followers[ch].push(self.peaks[ch]));
            self.peaks = [0.0; 2];
            let [Some(left), Some(right)] = ends else {
                continue;
            };
            for (ch, [start, end]) in [left, right].into_iter().enumerate() {
                let samples = self.samples[ch].iter().zip(&self.curve);
                for (level, (v, c)) in self.levels[ch].iter_mut().zip(samples) {
                    *level = (start + (end - start) * c).max(v.abs());
                }
            }
            let [left, right] = &self.samples;
            sink(
                [&left[..tile], &right[..tile]],
                [&self.levels[0], &self.levels[1]],
            );
            for samples in &mut self.samples {
                samples.drain(..tile);
            }
            self.current -= tile;
        }
    }
}

/// The largest magnitude, found in eight lanes at once.
fn largest(samples: &[f64]) -> f64 {
    let mut lanes = [0.0_f64; 8];
    for samples in samples.chunks(8) {
        for (lane, v) in lanes.iter_mut().zip(samples) {
            let v = v.abs();
            *lane = if v > *lane { v } else { *lane };
        }
    }
    lanes.into_iter().fold(0.0, f64::max)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn levels_cover_the_samples_whatever_the_blocks() {
        let pace = Pace {
            tile: 1.0,
            rise: 0.3,
            fall: 0.05,
        };
        let mut state = 5_u32;
        let mut channel = |loud: u32| -> Vec<f64> {
            let value = |i: u32| {
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                let v = f64::from(state as i32) / 2_147_483_648.0;
                if i % 1000 < loud { v } else { v * 0.1 }
            };
            (0..5000).map(value).collect()
        };
        let input = [channel(30), channel(300)];
        let run = |size: usize| {
            let mut envelope = Envelope::new(&pace, 20);
            let mut all = Vec::new();
            for (left, right) in input[0].chunks(size).zip(input[1].chunks(size)) {
                envelope.process([left, right], |samples, levels| {
                    for i in 0..samples[0].len() {
                        all.push([0, 1].map(|ch| (samples[ch][i], levels[ch][i])));
                    }
                });
            }
            all
        };
        let whole = run(5000);
        assert!(whole.len() > 4800);
        for (i, pair) in whole.iter().enumerate() {
            for (ch, (v, level)) in pair.iter().enumerate() {
                assert_eq!(*v, input[ch][i]);
                assert!(v.abs() <= *level && *level <= 1.0);
            }
        }
        assert!(whole.iter().any(|pair| pair[0].1 < 0.2));
        for size in [1, 19, 333] {
            assert!(run(size) == whole, "blocks of {size}");
        }
    }

    #[test]
    fn the_largest_magnitude_is_found_in_any_place() {
        for place in 0..19 {
            let mut samples = [0.25; 19];
            samples[place] = -0.5;
            assert_eq!(largest(&samples), 0.5);
        }
        assert_eq!(largest(&[]), 0.0);
    }
}
