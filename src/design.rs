//! The least noise in the band for a given budget.
//!
//! The noise power is quadratic in the weights. The search gives the positive weights a fixed
//! sum and the negative ones another, so the weights live in a polytope and the problem is
//! convex. Its corners have a single delay of each sign, which is why the best filter needs
//! only a few delays. A budget that is larger than useful is no problem: one delay then gets
//! both signs, and what cancels is what was not needed.
//!
//! The search holds a small set of delays. It finds the best weights for them, drops delays
//! whose weight would change its sign, then adds the delay with the steepest descent. It ends
//! when the duality gap shows that no filter can be better by more than two parts in a million,
//! or when rounding hides what is left to gain. For filters that leave more than -170 dB of
//! noise, that is less than 0.2 dB.

use std::f64::consts::{PI, TAU};

/// Two rows for every frequency: the real and the imaginary part of `1 - z^-delay`.
struct Band {
    /// Angle per sample, and the square root of the share of the band.
    points: Vec<(f64, f64)>,
}

impl Band {
    /// Enough points of a Gauss-Legendre rule for delays up to `longest`.
    fn new(band: f64, longest: usize) -> Self {
        let edge = TAU * band;
        let count = 32 + (longest as f64 * edge / 2.0).ceil() as usize;
        let points = (0..count).map(|i| {
            let (place, weight) = gauss_legendre(count, i);
            (
                edge * (1.0 + place) / 2.0,
                (weight / 2.0 * edge / PI).sqrt(),
            )
        });
        Self {
            points: points.collect(),
        }
    }

    fn column(&self, delay: usize) -> Vec<f64> {
        let mut column = Vec::with_capacity(2 * self.points.len());
        for &(angle, weight) in &self.points {
            let half = (angle * delay as f64 / 2.0).sin();
            column.push(weight * 2.0 * half * half);
            column.push(weight * (angle * delay as f64).sin());
        }
        column
    }
}

/// Node and weight number `i` of the rule with `count` points on -1..1.
fn gauss_legendre(count: usize, i: usize) -> (f64, f64) {
    let n = count as f64;
    let mut x = (PI * (i as f64 + 0.75) / (n + 0.5)).cos();
    let mut slope = 1.0;
    for _ in 0..20 {
        let (mut before, mut value) = (1.0, x);
        for k in 2..=count {
            let k = k as f64;
            let next = ((2.0 * k - 1.0) * x * value - (k - 1.0) * before) / k;
            (before, value) = (value, next);
        }
        slope = n * (x * value - before) / (x * x - 1.0);
        x -= value / slope;
    }
    (x, 2.0 / ((1.0 - x * x) * slope * slope))
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

/// A delay in use. The weight is `sign * mass`.
#[derive(Debug, Clone, Copy)]
struct Term {
    /// Index of the column, one less than the delay.
    at: usize,
    sign: f64,
    mass: f64,
}

/// The delays and weights with a sum of 1 whose negative part adds up to at most `negative`.
pub(crate) fn solve(band: f64, negative: f64, longest: usize) -> Vec<(usize, f64)> {
    let band = Band::new(band, longest);
    let columns: Vec<Vec<f64>> = (1..=longest).map(|delay| band.column(delay)).collect();
    let totals = [1.0 + negative, negative];
    let term = |at, sign: f64| Term {
        at,
        sign,
        mass: totals[usize::from(sign < 0.0)],
    };
    // The shortest delay follows the error best, the opposite sign starts at the far end.
    let mut terms = vec![term(0, 1.0), term(longest - 1, -1.0)];
    let mut least = f64::INFINITY;
    loop {
        let mut rest = vec![0.0; columns[0].len()];
        for t in &terms {
            for (r, c) in rest.iter_mut().zip(&columns[t.at]) {
                *r += t.sign * t.mass * c;
            }
        }
        let power = dot(&rest, &rest);
        if power >= least {
            break; // Only rounding is left.
        }
        least = power;
        let slopes: Vec<f64> = columns.iter().map(|c| dot(c, &rest)).collect();
        // For each sign: what moving all of its mass to the steepest delay would gain.
        let [plus, minus] = [1.0, -1.0].map(|sign| {
            let best =
                (0..longest).min_by(|&i, &j| (sign * slopes[i]).total_cmp(&(sign * slopes[j])));
            let best = term(best.unwrap_or(0), sign);
            let now = terms.iter().filter(|t| t.sign == sign);
            let now: f64 = now.map(|t| t.mass * sign * slopes[t.at]).sum();
            (now - best.mass * sign * slopes[best.at], best)
        });
        if plus.0 + minus.0 <= 1e-6 * power {
            break;
        }
        let entry = if plus.0 > minus.0 { plus.1 } else { minus.1 };
        if terms
            .iter()
            .any(|t| t.at == entry.at && t.sign == entry.sign)
        {
            break;
        }
        terms.push(Term { mass: 0.0, ..entry });
        settle(&mut terms, &columns, totals);
    }
    terms.sort_by_key(|t| t.at);
    let mut taps: Vec<(usize, f64)> = Vec::new();
    for t in &terms {
        let weight = t.sign * t.mass;
        match taps.last_mut() {
            Some(last) if last.0 == t.at + 1 => last.1 += weight,
            _ => taps.push((t.at + 1, weight)),
        }
    }
    taps
}

/// Moves the masses to the best ones for these delays, and drops delays that end up empty.
fn settle(terms: &mut Vec<Term>, columns: &[Vec<f64>], totals: [f64; 2]) {
    loop {
        let best = best_masses(terms, columns, totals);
        // How far the masses can go before the first one runs out.
        let share = (terms.iter().zip(&best))
            .filter(|(_, best)| **best < 0.0)
            .map(|(t, best)| t.mass / (t.mass - best))
            .fold(1.0, f64::min);
        for (t, best) in terms.iter_mut().zip(&best) {
            t.mass += share * (best - t.mass);
        }
        if share == 1.0 {
            return;
        }
        terms.retain(|t| t.mass > 1e-15);
    }
}

/// The least-squares masses, which may be negative. The largest term of each sign takes up
/// what the others leave of the total.
fn best_masses(terms: &[Term], columns: &[Vec<f64>], totals: [f64; 2]) -> Vec<f64> {
    let largest = [1.0, -1.0].map(|sign| {
        (0..terms.len())
            .filter(|&i| terms[i].sign == sign)
            .max_by(|&i, &j| terms[i].mass.total_cmp(&terms[j].mass))
            .unwrap_or(0)
    });
    let rows = columns[0].len();
    let mut target = vec![0.0; rows];
    for (sign, (&i, total)) in [1.0, -1.0].iter().zip(largest.iter().zip(totals)) {
        for (t, c) in target.iter_mut().zip(&columns[terms[i].at]) {
            *t -= sign * total * c;
        }
    }
    let free: Vec<usize> = (0..terms.len()).filter(|i| !largest.contains(i)).collect();
    let matrix: Vec<Vec<f64>> = (free.iter())
        .map(|&i| {
            let base = &columns[terms[largest[usize::from(terms[i].sign < 0.0)]].at];
            let own = columns[terms[i].at].iter().zip(base);
            own.map(|(a, b)| terms[i].sign * (a - b)).collect()
        })
        .collect();
    let mut masses = vec![0.0; terms.len()];
    for (&i, mass) in free.iter().zip(least_squares(matrix, target)) {
        masses[i] = mass;
    }
    for (side, &i) in largest.iter().enumerate() {
        let others = (0..terms.len()).filter(|&j| terms[j].sign == terms[i].sign && j != i);
        masses[i] = totals[side] - others.map(|j| masses[j]).sum::<f64>();
    }
    masses
}

/// Solves `matrix * x = target` in the least-squares sense with Householder reflections. The
/// matrix is given by columns.
fn least_squares(mut matrix: Vec<Vec<f64>>, mut target: Vec<f64>) -> Vec<f64> {
    let size = matrix.len();
    for i in 0..size {
        let (done, rest) = matrix.split_at_mut(i + 1);
        let pivot = &mut done[i];
        let length = dot(&pivot[i..], &pivot[i..]).sqrt().copysign(pivot[i]);
        if length == 0.0 {
            continue;
        }
        let mut mirror = pivot[i..].to_vec();
        mirror[0] += length;
        let scale = 2.0 / dot(&mirror, &mirror);
        for column in rest.iter_mut().chain([&mut target]) {
            let amount = scale * dot(&mirror, &column[i..]);
            for (c, m) in column[i..].iter_mut().zip(&mirror) {
                *c -= amount * m;
            }
        }
        pivot[i] = -length;
    }
    for i in (0..size).rev() {
        let later: f64 = (i + 1..size).map(|j| matrix[j][i] * target[j]).sum();
        target[i] = (target[i] - later) / matrix[i][i];
    }
    target.truncate(size);
    target
}

/// Rounds the masses to whole numbers in proportion, so that they add up to `total` exactly.
/// The ones that lost the most by rounding down get the units that are left over.
pub(crate) fn share_out(masses: &[f64], total: f64) -> Vec<f64> {
    let sum: f64 = masses.iter().sum();
    let exact: Vec<f64> = masses.iter().map(|m| m / sum * total).collect();
    let mut whole: Vec<f64> = exact.iter().map(|m| m.floor()).collect();
    let mut order: Vec<usize> = (0..masses.len()).collect();
    order.sort_by(|&i, &j| (exact[j] - whole[j]).total_cmp(&(exact[i] - whole[i])));
    let left = total - whole.iter().sum::<f64>();
    for &i in order.iter().take(left as usize) {
        whole[i] += 1.0;
    }
    whole
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Feedback;

    /// Mean of the squared noise gain over the band, by the midpoint rule.
    fn power(taps: &[(usize, f64)], band: f64) -> f64 {
        const STEPS: usize = 2000;
        let filter = Feedback::new(taps).unwrap();
        let at = |i: usize| filter.noise_gain(band * (i as f64 + 0.5) / STEPS as f64);
        (0..STEPS).map(|i| at(i).powi(2)).sum::<f64>() / STEPS as f64
    }

    /// Moves weight from one delay to another in every way that keeps the budget. The power
    /// is quadratic along such a move, so three values tell the lowest point on the way.
    #[test]
    fn no_exchange_of_weight_lowers_the_noise() {
        for (band, negative, longest) in [
            (1.0 / 141.0, 0.3, 48),
            (1.0 / 141.0, 0.05, 48),
            (1.0 / 30.0, 0.2, 24),
        ] {
            let taps = solve(band, negative, longest);
            let best = power(&taps, band);
            let sum: f64 = taps.iter().map(|t| t.1).sum();
            let below: f64 = taps.iter().map(|t| (-t.1).max(0.0)).sum();
            assert!((sum - 1.0).abs() < 1e-12 && (below - negative).abs() < 1e-12);
            for &(from, weight) in &taps {
                for to in 1..=longest {
                    if to == from {
                        continue;
                    }
                    let moved = |share: f64| {
                        let mut taps = taps.clone();
                        for t in taps.iter_mut().filter(|t| t.0 == from) {
                            t.1 -= share * weight;
                        }
                        match taps.binary_search_by_key(&to, |t| t.0) {
                            Ok(i) => taps[i].1 += share * weight,
                            Err(i) => taps.insert(i, (to, share * weight)),
                        }
                        power(&taps, band)
                    };
                    let (half, whole) = (moved(0.5), moved(1.0));
                    let bend = 2.0 * (whole + best) - 4.0 * half;
                    let share = ((bend - (whole - best)) / (2.0 * bend)).clamp(0.0, 1.0);
                    let lowest = moved(share);
                    assert!(
                        lowest > best * (1.0 - 1e-5),
                        "{band} {negative}: {from} to {to} lowers {best:e} to {lowest:e}"
                    );
                }
            }
        }
    }

    /// With two delays, `sum(h) = 1` leaves one weight, whose best value has a closed form.
    #[test]
    fn a_budget_larger_than_useful_is_not_used_up() {
        let band = 0.005;
        let taps = solve(band, 1.4, 2);
        // The residual is `r(1) + x (r(2) - r(1))` with `r(k) = 1 - z^-k`.
        let (mut upper, mut lower) = (0.0, 0.0);
        for i in 0..10_000 {
            let angle = TAU * band * (f64::from(i) + 0.5) / 10_000.0;
            let r = |k: f64| [1.0 - (k * angle).cos(), (k * angle).sin()];
            let (a, b) = (r(1.0), r(2.0));
            let step = [b[0] - a[0], b[1] - a[1]];
            upper -= dot(&a, &step);
            lower += dot(&step, &step);
        }
        let wanted = upper / lower;
        assert_eq!((taps[0].0, taps[1].0, taps.len()), (1, 2, 2));
        assert!((taps[1].1 - wanted).abs() < 1e-7, "{taps:?} {wanted}");
        assert!((taps[0].1 + taps[1].1 - 1.0).abs() < 1e-12);
    }

    #[test]
    fn rounding_keeps_the_total() {
        assert_eq!(share_out(&[1.0, 1.0, 1.0], 100.0), [34.0, 33.0, 33.0]);
        assert_eq!(share_out(&[0.26, 0.5, 0.24], 10.0), [3.0, 5.0, 2.0]);
        assert_eq!(share_out(&[0.7], 5.0), [5.0]);
        assert!(share_out(&[], 0.0).is_empty());
    }
}
