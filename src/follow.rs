//! The rule behind both controls: follow a demand that is known a little ahead.
//!
//! Time is cut into tiles, and each tile has a demand `t[k]`. The level at the border
//! between two tiles has to meet both of them, `r[k] = max(t[k-1], t[k])`, and is
//!
//! ```text
//! level[k] = max(level[k-1] - fall, r[k], r[k+1] - rise, r[k+2] - 2 rise, ...)
//! ```
//!
//! From border to border the level moves along a smooth curve that stays between its two
//! ends. So it meets the demand everywhere, starts to rise before a demand arrives, and
//! never rises by more than `rise` or falls by more than `fall` per tile.

use std::collections::VecDeque;

/// How a control moves over time.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pace {
    /// Length of a tile in seconds.
    pub tile: f64,
    /// The largest rise per tile, as a share of the full range. The control looks far enough
    /// ahead to cross the full range at this speed.
    pub rise: f64,
    /// The largest fall per tile, as a share of the full range.
    pub fall: f64,
}

#[derive(Debug, Clone)]
pub(crate) struct Follower {
    rise: f64,
    fall: f64,
    /// Borders to look at after the next one.
    ahead: usize,
    /// Demands, from the tile before the next one to be released.
    demands: VecDeque<f64>,
    level: Option<f64>,
}

impl Follower {
    pub fn new(pace: &Pace) -> Self {
        Self {
            rise: pace.rise,
            fall: pace.fall,
            ahead: (1.0 / pace.rise).ceil() as usize - 1,
            demands: VecDeque::new(),
            level: None,
        }
    }

    pub fn restart(&mut self) {
        self.demands.clear();
        self.level = None;
    }

    /// Takes the demand of the next tile. The very first one stands for the time before the
    /// first tile.
    ///
    /// Returns the levels at both ends of the oldest tile that has not been released, as soon
    /// as they are certain.
    pub fn push(&mut self, demand: f64) -> Option<[f64; 2]> {
        self.demands.push_back(demand);
        if self.demands.len() < self.ahead + 3 {
            return None;
        }
        let border = |k: usize| {
            (0..=self.ahead)
                .map(|d| self.demands[k + d].max(self.demands[k + d + 1]) - d as f64 * self.rise)
                .fold(f64::NEG_INFINITY, f64::max)
        };
        let start = self.level.unwrap_or_else(|| border(0));
        let end = border(1).max(start - self.fall);
        self.level = Some(end);
        self.demands.pop_front();
        Some([start, end])
    }
}

/// The curve from 0 to 1 across a tile, level at both ends.
pub(crate) fn curve(tile: usize) -> Vec<f64> {
    let step = 1.0 / tile as f64;
    (0..tile)
        .map(|i| {
            let t = i as f64 * step;
            t * t * (3.0 - 2.0 * t)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Follows a list of demands and returns the level at every border.
    fn follow(pace: &Pace, demands: &[f64]) -> Vec<f64> {
        let mut follower = Follower::new(pace);
        assert_eq!(follower.push(0.0), None);
        let idle = follower.ahead + 2;
        let later = std::iter::repeat_n(&0.0, idle);
        let ends: Vec<_> = (demands.iter().chain(later))
            .map(|d| follower.push(*d))
            .collect();
        assert!(ends[..idle - 1].iter().all(Option::is_none));
        let ends: Vec<_> = ends[idle - 1..].iter().map(|e| e.unwrap()).collect();
        assert!(ends.windows(2).all(|e| e[0][1] == e[1][0]));
        [ends[0][0]]
            .into_iter()
            .chain(ends.iter().map(|e| e[1]))
            .collect()
    }

    const PACE: Pace = Pace {
        tile: 1.0,
        rise: 0.25,
        fall: 0.125,
    };

    #[test]
    fn a_step_is_met_in_time_and_left_slowly() {
        let demands = [0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0];
        let wanted = [0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 0.875, 0.75, 0.625];
        assert_eq!(follow(&PACE, &demands)[..10], wanted);
    }

    #[test]
    fn levels_meet_every_demand_within_the_pace() {
        let mut state = 7_u32;
        let demands: Vec<f64> = (0..500)
            .map(|i| {
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                let v = f64::from(state >> 16) / 65_536.0;
                if i % 7 == 0 { v } else { v * 0.2 }
            })
            .collect();
        let levels = follow(&PACE, &demands);
        for (i, demand) in demands.iter().enumerate() {
            let [start, end] = [levels[i], levels[i + 1]];
            assert!(start.min(end) >= *demand);
            if i > 0 {
                assert!(end - start <= PACE.rise + 1e-15 && start - end <= PACE.fall + 1e-15);
            }
        }
        // No higher than some demand asks for.
        for (k, level) in levels.iter().enumerate().skip(1) {
            let asked = demands.iter().enumerate().map(|(i, demand)| {
                let before = (i as f64 - k as f64).max(0.0) * PACE.rise;
                let after = (k as f64 - i as f64 - 1.0).max(0.0) * PACE.fall;
                demand - before - after
            });
            assert!(*level <= asked.fold(0.0, f64::max) + 1e-12, "border {k}");
        }
    }

    #[test]
    fn the_curve_stays_between_its_ends() {
        let curve = curve(100);
        assert_eq!((curve[0], curve[50]), (0.0, 0.5));
        assert!(curve.windows(2).all(|c| c[0] < c[1]) && curve[99] < 1.0);
    }
}
