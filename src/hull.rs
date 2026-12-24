//! A set of feedback filters, any mix of which keeps the loop bounded.
//!
//! Suppose that every earlier error is at most `1 + dither`. For an input of up to `p`, the
//! sum in front of the quantizer is then at most `p + sum(|h|) (1 + dither)`. While that is no
//! more than `2 + dither`, the next error is at most `1 + dither` again, so this holds for
//! ever. The condition is linear in both `p` and `|h|`. A mix of two filters therefore takes
//! the input that lies between theirs in the same proportion.

use crate::{Error, Feedback, Shaper};

/// Feedback filters in ascending order of the input they can take.
#[derive(Debug, Clone, PartialEq)]
pub struct Hull {
    dither: f64,
    levels: Vec<(f64, Feedback)>,
    layers: Vec<Layer>,
}

#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Layer {
    pub shaper: Shaper,
    /// The input up to which the layer keeps its full share.
    until: f64,
    /// One over the distance to where the next layer has taken over.
    slope: f64,
}

impl Hull {
    /// Uses your own filters, each with the largest input it is meant for, in ascending order.
    ///
    /// `dither` is the peak of the triangular dither in front of the quantizer. An amplitude
    /// above [`Feedback::amplitude`] is refused, with a tolerance of `1e-12` for rounding. A
    /// filter that returns just the last error, which can take the full input of 1, is always
    /// added at the end.
    pub fn new(dither: f64, levels: Vec<(f64, Feedback)>) -> Result<Self, Error> {
        // The design meets its budget exactly, so leave room for the rounding of the check.
        let holds = |(amplitude, filter): &(f64, Feedback)| {
            (0.0..1.0).contains(amplitude) && *amplitude <= filter.amplitude(dither) + 1e-12
        };
        let ascending = levels.windows(2).all(|l| l[0].0 < l[1].0);
        if !(0.0..=1.0).contains(&dither) || !ascending || !levels.iter().all(holds) {
            return Err(Error::Hull);
        }
        let mut levels = levels;
        levels.push((1.0, Feedback::new(&[(1, 1.0)])?));
        Ok(Self {
            dither,
            levels,
            layers: Vec::new(),
        })
    }

    /// Designs one filter for each of the `amplitudes`, see [`Feedback::design`].
    pub fn design(
        band: f64,
        amplitudes: &[f64],
        dither: f64,
        longest: usize,
    ) -> Result<Self, Error> {
        let levels = (amplitudes.iter())
            .map(|&a| Ok((a, Feedback::design(band, a, dither, longest)?)))
            .collect::<Result<_, Error>>()?;
        Self::new(dither, levels)
    }

    /// Adds IIR noise shapers for small inputs. They leave less noise, but could overload.
    ///
    /// Each layer comes with the input up to which it works alone. From there to the next
    /// amplitude the loop moves over to the next layer, and from the last one to `end` to the
    /// feedback filters. All layers follow the same error, so none has to be started or
    /// reset. Whenever a layer would take the loop out of bounds, the filters pull it back.
    pub fn with_layers(mut self, layers: Vec<(f64, Shaper)>, end: f64) -> Result<Self, Error> {
        let ends: Vec<f64> = layers.iter().map(|l| l.0).chain([end]).collect();
        let ascending = ends.windows(2).all(|e| e[0] < e[1]);
        if !ascending || !ends.iter().all(|e| (0.0..=1.0).contains(e)) {
            return Err(Error::Hull);
        }
        self.layers = (layers.into_iter().zip(&ends[1..]))
            .map(|((until, shaper), next)| Layer {
                shaper,
                until,
                slope: 1.0 / (next - until),
            })
            .collect();
        Ok(self)
    }

    /// The peak of the dither.
    pub fn dither(&self) -> f64 {
        self.dither
    }

    /// The filters and the largest input for each, including the last one that was added.
    pub fn levels(&self) -> &[(f64, Feedback)] {
        &self.levels
    }

    pub(crate) fn longest(&self) -> usize {
        self.levels
            .iter()
            .map(|l| l.1.longest())
            .fold(1, usize::max)
    }

    /// The feedback for an input of up to `level`. `past` ends with the latest error.
    #[inline(always)]
    pub(crate) fn sum(&self, level: f64, past: &[f64]) -> f64 {
        let above = self.levels.iter().position(|l| level <= l.0);
        let above = above.unwrap_or(self.levels.len() - 1);
        let (high, strong) = &self.levels[above];
        let part = strong.sum(past);
        if above == 0 || level >= *high {
            return part;
        }
        let (low, weak) = &self.levels[above - 1];
        let share = (level - low) / (high - low);
        (1.0 - share) * weak.sum(past) + share * part
    }

    pub(crate) fn layers(&self) -> &[Layer] {
        &self.layers
    }

    /// Whether the first layer works alone for an input of up to `level`.
    #[inline(always)]
    pub(crate) fn is_first(&self, level: f64) -> bool {
        self.layers.first().is_some_and(|l| level <= l.until)
    }

    /// The mix for an input of up to `level`: the part that comes from the `feedback` of the
    /// layers, and the share of the filters.
    #[inline(always)]
    pub(crate) fn mix(&self, level: f64, feedback: &[[f64; 2]], ch: usize) -> (f64, f64) {
        let Some(next) = self.layers.iter().position(|l| level <= l.until) else {
            // From the last layer to the filters.
            let last = self.layers.len() - 1;
            let layer = &self.layers[last];
            let share = ((level - layer.until) * layer.slope).min(1.0);
            return ((1.0 - share) * feedback[last][ch], share);
        };
        if next == 0 {
            return (feedback[0][ch], 0.0);
        }
        let layer = &self.layers[next - 1];
        let share = (level - layer.until) * layer.slope;
        let mix = (1.0 - share) * feedback[next - 1][ch] + share * feedback[next][ch];
        (mix, 0.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const DITHER: f64 = 0.05;

    fn hull() -> Hull {
        Hull::design(20.0 / 2822.4, &[0.2, 0.5, 0.8], DITHER, 64).unwrap()
    }

    /// Every past error is as large as it can be and has the worst sign.
    #[test]
    fn the_worst_past_stays_in_bounds_for_every_mix() {
        let hull = hull();
        let bound = 1.0 + DITHER;
        for i in 0..=1000 {
            let level = f64::from(i) / 1000.0;
            // The response to a single error gives the weight of its delay in the mix.
            let mut past = vec![0.0; hull.longest()];
            let weights: Vec<f64> = (0..past.len())
                .map(|at| {
                    past[at] = 1.0;
                    let weight = hull.sum(level, &past);
                    past[at] = 0.0;
                    weight
                })
                .collect();
            let worst: Vec<f64> = weights.iter().map(|w| bound * w.signum()).collect();
            let v = level + hull.sum(level, &worst);
            assert!(v <= 1.0 + bound + 1e-12, "{level}: {v}");
            // Right at the amplitude of a filter the budget is used up.
            if [200, 500, 800, 1000].contains(&i) {
                assert!(v > 1.0 + bound - 1e-9, "{level}: {v}");
            }
        }
    }

    #[test]
    fn layers_hand_over_in_order() {
        let shaper = |gain| Shaper::design(3, 0.01, gain).unwrap();
        let layers = vec![(0.25, shaper(1.5)), (0.5, shaper(1.3))];
        let hull = hull().with_layers(layers, 0.75).unwrap();
        let feedback = [[1.0, 10.0], [2.0, 20.0]];
        for (level, wanted) in [
            (0.0, (1.0, 0.0)),
            (0.25, (1.0, 0.0)),
            (0.375, (1.5, 0.0)),
            (0.5, (2.0, 0.0)),
            (0.625, (1.0, 0.5)),
            (0.75, (0.0, 1.0)),
            (1.0, (0.0, 1.0)),
        ] {
            assert_eq!(hull.mix(level, &feedback, 0), wanted);
            assert_eq!(hull.mix(level, &feedback, 1), (10.0 * wanted.0, wanted.1));
        }
    }

    #[test]
    fn unusable_sets_are_refused() {
        let last = |weight| Feedback::new(&[(1, weight)]).unwrap();
        assert_eq!(Hull::new(0.0, vec![]).unwrap().levels(), [(1.0, last(1.0))]);
        for (dither, levels) in [
            (-0.1, vec![]),
            (1.1, vec![]),
            (f64::NAN, vec![]),
            (0.0, vec![(1.0, last(1.0))]),
            (0.0, vec![(f64::NAN, last(1.0))]),
            (0.0, vec![(0.5, last(1.0)), (0.5, last(1.0))]),
            (0.0, vec![(0.5, last(1.0)), (0.4, last(1.0))]),
            (0.0, vec![(0.6, last(1.5))]),
        ] {
            assert_eq!(Hull::new(dither, levels), Err(Error::Hull));
        }
        assert!(Hull::design(0.01, &[0.5, 0.2], 0.0, 64).is_err());
        let shaper = Shaper::design(3, 0.01, 1.5).unwrap();
        let layer = |until| (until, shaper.clone());
        for (layers, end) in [
            (vec![layer(0.5)], 0.5),
            (vec![layer(0.5)], 1.1),
            (vec![layer(-0.1)], 0.5),
            (vec![layer(0.5), layer(0.4)], 0.8),
            (vec![layer(f64::NAN)], 0.8),
        ] {
            assert_eq!(hull().with_layers(layers, end), Err(Error::Hull));
        }
    }
}
