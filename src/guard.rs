//! Lowers the gain ahead of peaks, so that the output of the spline stays below a ceiling.
//!
//! Every output of the spline is a weighted mean of five frames, and the gain may differ
//! between them. The positive and the negative terms are therefore added up separately:
//! while no gain in the window exceeds `ceiling / max(positive sum, negative sum)`, the
//! output cannot exceed the ceiling, whatever the individual gains are.

use crate::follow::{Follower, Pace, curve};

#[derive(Debug, Clone)]
pub(crate) struct Guard {
    ceiling: f64,
    linked: bool,
    weights: Vec<[f64; 5]>,
    curve: Vec<f64>,
    /// These follow the negative gain, because a peak asks for a low gain.
    followers: [Follower; 2],
    /// Frames not released yet. The last, incomplete tile starts at `current`.
    frames: Vec<[f64; 2]>,
    current: usize,
    /// The highest gain that the current tile and the one before it allow.
    allowed: [[f64; 2]; 2],
    /// The last five frames, the newest first.
    window: [[f64; 2]; 5],
    /// The lowest gain so far.
    pub lowest: f64,
}

impl Guard {
    /// `tile` is at least 4 frames, so that a window touches no more than two tiles.
    pub fn new(ceiling: f64, linked: bool, weights: &[[f64; 5]], pace: &Pace, tile: usize) -> Self {
        Self {
            ceiling,
            linked,
            weights: weights.to_vec(),
            curve: curve(tile),
            followers: [Follower::new(pace), Follower::new(pace)],
            frames: Vec::new(),
            current: 0,
            allowed: [[1.0; 2]; 2],
            window: [[0.0; 2]; 5],
            lowest: 1.0,
        }
    }

    pub fn restart(&mut self) {
        self.followers.iter_mut().for_each(Follower::restart);
        self.frames.clear();
        self.current = 0;
        self.allowed = [[1.0; 2]; 2];
        self.window = [[0.0; 2]; 5];
        self.lowest = 1.0;
    }

    /// Appends the frames whose gain has become certain to `out`.
    pub fn process(&mut self, input: &[[f64; 2]], out: &mut Vec<[f64; 2]>) {
        for &frame in input {
            self.window.copy_within(..4, 1);
            self.window[0] = frame;
            let place = self.frames.len() - self.current;
            self.frames.push(frame);
            // The first windows of a tile still reach into the tile before it.
            let touched = if place < 4 { 2 } else { 1 };
            for ch in 0..2 {
                if let Some(limit) = self.limit(ch) {
                    for allowed in &mut self.allowed[..touched] {
                        allowed[ch] = allowed[ch].min(limit);
                    }
                }
            }
            if place + 1 == self.curve.len() {
                self.end_tile(out);
            }
        }
    }

    /// The highest gain for the frames of the window, if it is below 1.
    fn limit(&self, ch: usize) -> Option<f64> {
        if self.window.iter().all(|v| v[ch].abs() <= self.ceiling) {
            return None;
        }
        let largest = (self.weights.iter())
            .map(|weights| {
                let (mut above, mut below) = (0.0_f64, 0.0_f64);
                for (w, v) in weights.iter().zip(&self.window) {
                    above += (w * v[ch]).max(0.0);
                    below += (-w * v[ch]).max(0.0);
                }
                above.max(below)
            })
            .fold(0.0, f64::max);
        (largest > self.ceiling).then_some(self.ceiling / largest)
    }

    fn end_tile(&mut self, out: &mut Vec<[f64; 2]>) {
        // What the tile before allows has only become certain now.
        let [now, mut before] = self.allowed;
        self.allowed = [[1.0; 2], now];
        self.current = self.frames.len();
        if self.linked {
            before = [before[0].min(before[1]); 2];
        }
        let levels = [0, 1].map(|ch| self.followers[ch].push(-before[ch]));
        let [Some(left), Some(right)] = levels else {
            return;
        };
        let gains = [left, right].map(|ends| ends.map(|v| -v));
        self.lowest = gains
            .as_flattened()
            .iter()
            .fold(self.lowest, |a, &b| a.min(b));
        let tile = self.curve.len();
        let frames = self.frames.drain(..tile).zip(&self.curve);
        out.extend(frames.map(|(frame, c)| {
            std::array::from_fn(|ch| {
                let [start, end] = gains[ch];
                frame[ch] * (start + (end - start) * c)
            })
        }));
        self.current -= tile;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::spline;

    const PACE: Pace = Pace {
        tile: 1.0,
        rise: 0.2,
        fall: 0.01,
    };

    /// Quiet noise with a loud frame now and then, up to 8 times full scale.
    fn frames(count: usize) -> Vec<[f64; 2]> {
        let mut state = 3_u32;
        let mut next = || {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            f64::from(state as i32) / 2_147_483_648.0
        };
        (0..count)
            .map(|_| {
                let gain = if next() > 0.97 { 8.0 } else { 0.5 };
                [next() * gain, next() * gain]
            })
            .collect()
    }

    #[test]
    fn the_spline_stays_below_the_ceiling() {
        for (ratio, linked) in [(1, false), (8, true), (32, false)] {
            let weights = spline::weights(ratio);
            let mut guard = Guard::new(0.8, linked, &weights, &PACE, 16);
            let mut out = Vec::new();
            let input = frames(20_000);
            for part in input.chunks(77) {
                guard.process(part, &mut out);
            }
            assert!(out.len() > 19_000 && guard.lowest < 0.3);
            let mut largest = 0.0_f64;
            for window in out.windows(5) {
                for (weights, ch) in weights.iter().flat_map(|w| [(w, 0), (w, 1)]) {
                    let newest_first = window.iter().rev().zip(weights);
                    let v: f64 = newest_first.map(|(v, w)| v[ch] * w).sum();
                    largest = largest.max(v.abs());
                }
            }
            assert!(largest <= 0.8 + 1e-12 && largest > 0.6, "{largest}");
            // Both channels move together if they are linked.
            let apart =
                (out.iter().zip(&input)).any(|(o, i)| (o[0] / i[0] - o[1] / i[1]).abs() > 1e-9);
            assert_eq!(apart, !linked);
        }
    }

    #[test]
    fn quiet_input_passes_unchanged() {
        let mut guard = Guard::new(0.8, true, &spline::weights(8), &PACE, 16);
        let input: Vec<[f64; 2]> = frames(500).iter().map(|v| v.map(|v| v * 0.1)).collect();
        let mut out = Vec::new();
        guard.process(&input, &mut out);
        assert!(!out.is_empty() && out[..] == input[..out.len()]);
        assert_eq!(guard.lowest, 1.0);
    }
}
