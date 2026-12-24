//! The noise-shaping loop and its design.
//!
//! The loop is an odd-order chain: one integrator, then resonators of two states each,
//! all added up in front of the quantizer (CRFF). With the input `u`, the output
//! `v = ±1` and the states `x`:
//!
//! ```text
//! y  = u + a[0] x[0] + a[1] x[1] + ...      v = sign(y)
//! x[0] += u - v
//! x[1] += x[0] - g[0] x[2]                  (x[0] and x[2] before this step)
//! x[2] += x[1]                              (x[1] after this step)
//! x[3] += x[2] - g[1] x[4]                  (x[2] and x[4] before this step)
//! ...
//! ```
//!
//! The input passes unchanged, and the quantization error is multiplied by the noise
//! transfer function `N / D`. The zeros in `N` are the resonances set by `g`, and the
//! poles in `D` follow from `a`.
//!
//! With the error `e = v - y`, the first line of the update is also `x[0] -= e + (y - u)`.
//! The states are then a filter of the error alone. While the error is bounded and the poles
//! lie inside the unit circle, the states are bounded too, whatever produced the error. This
//! is what lets several loops share one.

use crate::Error;
use std::f64::consts::PI;

const MAX_RESONATORS: usize = 4;

/// The states of a loop for both channels. Lower orders leave the last ones at zero.
pub(crate) type State = [[f64; 2]; 2 * MAX_RESONATORS + 1];

/// Coefficients of a noise-shaping loop.
#[derive(Debug, Clone, PartialEq)]
pub struct Shaper {
    a: Vec<f64>,
    g: Vec<f64>,
}

impl Shaper {
    /// Uses your own coefficients: `a` for the 3, 5, 7 or 9 states and `g` for the resonators.
    ///
    /// They are refused if the poles do not lie inside the unit circle, and in rare cases if
    /// several poles in one place almost touch it.
    pub fn new(a: &[f64], g: &[f64]) -> Result<Self, Error> {
        let sizes_fit = (1..=MAX_RESONATORS).contains(&g.len()) && a.len() == 2 * g.len() + 1;
        let finite = a.iter().chain(g).all(|v| v.is_finite());
        if !sizes_fit || !finite {
            return Err(Error::Shaper);
        }
        let shaper = Self {
            a: a.to_vec(),
            g: g.to_vec(),
        };
        if shaper.is_stable() {
            Ok(shaper)
        } else {
            Err(Error::Shaper)
        }
    }

    /// Whether the poles lie inside the unit circle. If they do, some power of the step from
    /// one state to the next makes every state smaller.
    ///
    /// Several poles in one place that almost touch the circle can be refused as well, because
    /// rounding errors then grow too large. The loops of [`Shaper::design`] do not come near that.
    fn is_stable(&self) -> bool {
        let order = self.a.len();
        // Column `i` is where a 1 in state `i` goes.
        let mut power: Vec<Vec<f64>> = (0..order)
            .map(|i| {
                let mut x = State::default();
                x[i] = [1.0; 2];
                self.advance(&mut x, [-self.a[i]; 2]);
                x[..order].iter().map(|x| x[0]).collect()
            })
            .collect();
        // Up to the power 2^30.
        for _ in 0..30 {
            let size = |row: usize| power.iter().map(|column| column[row].abs()).sum::<f64>();
            if (0..order).all(|row| size(row) < 1.0) {
                return true;
            }
            let times = |column: &Vec<f64>| {
                let entry = |row| power.iter().zip(column).map(|(p, c)| p[row] * c).sum();
                (0..order).map(entry).collect()
            };
            power = power.iter().map(times).collect();
        }
        false
    }

    /// Updates the states and returns `y - u` for the next step. `drive` is `u - v`.
    #[inline(always)]
    pub(crate) fn advance(&self, x: &mut State, drive: [f64; 2]) -> [f64; 2] {
        // The compiler unrolls the loops if it knows the order.
        match self.a.len() {
            3 => self.advance_by::<3>(x, drive),
            5 => self.advance_by::<5>(x, drive),
            7 => self.advance_by::<7>(x, drive),
            _ => self.advance_by::<9>(x, drive),
        }
    }

    #[inline(always)]
    fn advance_by<const ORDER: usize>(&self, states: &mut State, drive: [f64; 2]) -> [f64; 2] {
        let mut x: [[f64; 2]; ORDER] = std::array::from_fn(|i| states[i]);
        // From the last to the first, so that every resonator still reads the old values.
        for (k, g) in self.g[..ORDER / 2].iter().enumerate().rev() {
            let [before, first, second] = [x[2 * k], x[2 * k + 1], x[2 * k + 2]];
            let next = [0, 1].map(|ch| first[ch] + before[ch] - g * second[ch]);
            x[2 * k + 1] = next;
            x[2 * k + 2] = [second[0] + next[0], second[1] + next[1]];
        }
        x[0] = [x[0][0] + drive[0], x[0][1] + drive[1]];
        states[..ORDER].copy_from_slice(&x);
        let mut sum = [0.0; 2];
        for (a, x) in self.a[..ORDER].iter().zip(&x) {
            sum = [sum[0] + a * x[0], sum[1] + a * x[1]];
        }
        sum
    }

    /// Designs a loop of the given odd `order` (3 to 9).
    ///
    /// - `band` is the upper edge of the band to keep quiet, as a fraction of the output
    ///   rate. For 20 kHz at 2.8224 MHz it is `20_000.0 / 2_822_400.0`.
    /// - `max_gain` is the largest gain of the noise transfer function, reached at half
    ///   the output rate. A larger value lowers the noise in the band, but the loop then
    ///   overloads at a smaller input. A value too small for the band is refused.
    ///
    /// The zeros are the roots of a Legendre polynomial stretched over the band, which
    /// comes close to the least noise power for a white quantization error. The poles are those of
    /// a Butterworth filter whose cutoff is chosen to meet `max_gain`.
    pub fn design(order: usize, band: f64, max_gain: f64) -> Result<Self, Error> {
        let usable = matches!(order, 3 | 5 | 7 | 9) && band > 0.0 && band < 0.25;
        if !usable {
            return Err(Error::Shaper);
        }
        let g: Vec<f64> = legendre_roots(order)
            .iter()
            .map(|root| 4.0 * (PI * band * root).sin().powi(2))
            .collect();
        // Above the band the gain only rises, so its largest value is the one at half the rate.
        let zeros: f64 = g.iter().map(|g| 1.0 - g / 4.0).product();
        let gain = |k: f64| {
            let pairs = angles(order).map(|c| 1.0 + 2.0 * k * c + k * k);
            zeros * (1.0 + k) * pairs.product::<f64>()
        };
        // Poles inside the band would amplify the noise there.
        let (mut low, mut high) = ((PI * band).tan(), 1.0);
        if !(gain(low)..=gain(high)).contains(&max_gain) {
            return Err(Error::Shaper);
        }
        for _ in 0..200 {
            let middle = (low + high) / 2.0;
            if gain(middle) < max_gain {
                low = middle;
            } else {
                high = middle;
            }
        }
        Self::new(&feed_forward(&g, &denominator(order, high)), &g)
    }

    /// The weights of the states in front of the quantizer.
    pub fn a(&self) -> &[f64] {
        &self.a
    }

    /// The feedback inside each resonator.
    pub fn g(&self) -> &[f64] {
        &self.g
    }

    /// Gain of the noise transfer function at `frequency`, a fraction of the output rate.
    pub fn noise_gain(&self, frequency: f64) -> f64 {
        let half = (PI * frequency).sin();
        // With z on the unit circle, every resonator contributes the real factor g - 4 sin².
        let (mut tail, mut even, mut odd) = (1.0, 0.0, 0.0);
        for (a, g) in self.a[1..].chunks_exact(2).zip(&self.g).rev() {
            even += a[0] * tail;
            odd += a[1] * tail;
            tail *= g - 4.0 * half * half;
        }
        odd += self.a[0] * tail;
        let real = odd - (tail - even) * 2.0 * half * half;
        let imaginary = (tail + even) * (2.0 * PI * frequency).sin();
        (tail * 2.0 * half).abs() / real.hypot(imaginary)
    }
}

/// Cosines of the angles between the Butterworth pole pairs and the negative real axis.
fn angles(order: usize) -> impl Iterator<Item = f64> {
    (1..=order / 2).map(move |m| (PI * m as f64 / order as f64).cos())
}

/// The positive roots of the Legendre polynomial, in ascending order.
fn legendre_roots(order: usize) -> Vec<f64> {
    let n = order as f64;
    let mut roots: Vec<f64> = (1..=order / 2)
        .map(|i| {
            let mut x = (PI * (i as f64 - 0.25) / (n + 0.5)).cos();
            for _ in 0..50 {
                let (mut before, mut value) = (1.0, x);
                for k in 2..=order {
                    let k = k as f64;
                    (before, value) = (
                        value,
                        ((2.0 * k - 1.0) * x * value - (k - 1.0) * before) / k,
                    );
                }
                x -= value * (x * x - 1.0) / (n * (x * value - before));
            }
            x
        })
        .collect();
    roots.reverse();
    roots
}

// Polynomials in `z - 1`, lowest power first. All zeros and poles lie close to z = 1 at high
// oversampling, where powers of `z` itself would cancel.

fn multiply(p: &[f64], q: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; p.len() + q.len() - 1];
    for (i, a) in p.iter().enumerate() {
        for (j, b) in q.iter().enumerate() {
            out[i + j] += a * b;
        }
    }
    out
}

/// Butterworth poles with the prewarped cutoff `k`, moved to the z-plane.
fn denominator(order: usize, k: f64) -> Vec<f64> {
    angles(order).fold(vec![2.0 * k / (1.0 + k), 1.0], |d, c| {
        let size = 1.0 + 2.0 * k * c + k * k;
        multiply(&d, &[4.0 * k * k / size, 4.0 * k * (c + k) / size, 1.0])
    })
}

/// Solves `sum(a[i] * path[i]) = D - N`, where `path[i]` is the numerator from the quantizer
/// back to state `i`.
fn feed_forward(g: &[f64], d: &[f64]) -> Vec<f64> {
    let order = d.len() - 1;
    let product = |g: &[f64]| g.iter().fold(vec![1.0], |p, &g| multiply(&p, &[g, g, 1.0]));
    let mut paths = vec![product(g)];
    let mut z = vec![1.0];
    for k in 1..=g.len() {
        let rest = multiply(&z, &product(&g[k..]));
        paths.push(multiply(&rest, &[0.0, 1.0]));
        paths.push(multiply(&rest, &[1.0, 1.0]));
        z = multiply(&z, &[1.0, 1.0]);
    }
    let n = multiply(&product(g), &[0.0, 1.0]);
    let mut rows: Vec<Vec<f64>> = (0..order)
        .map(|power| {
            let left = paths.iter().map(|p| p.get(power).copied().unwrap_or(0.0));
            left.chain([d[power] - n[power]]).collect()
        })
        .collect();
    // Gauss-Jordan elimination with row exchanges.
    for i in 0..order {
        let pivot = (i..order).max_by(|&p, &q| rows[p][i].abs().total_cmp(&rows[q][i].abs()));
        rows.swap(i, pivot.unwrap_or(i));
        let pivot = rows[i].clone();
        for (j, row) in rows.iter_mut().enumerate() {
            if j != i {
                let factor = row[i] / pivot[i];
                for (v, p) in row.iter_mut().zip(&pivot) {
                    *v -= factor * p;
                }
            }
        }
    }
    rows.iter()
        .enumerate()
        .map(|(i, row)| row[order] / row[i])
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::TAU;

    /// Runs the loop of the module documentation with an error of 1 at the first step, and
    /// compares the spectrum of what comes out with `noise_gain`.
    #[test]
    fn the_loop_has_the_designed_noise_gain() {
        for (order, band, max_gain) in [
            (3, 1.0 / 64.0, 1.5),
            (5, 1.0 / 128.0, 1.5),
            (7, 1.0 / 128.0, 1.3),
            (9, 1.0 / 64.0, 1.8),
        ] {
            let shaper = Shaper::design(order, band, max_gain).unwrap();
            let (mut x, mut y) = (State::default(), 0.0);
            let response: Vec<f64> = (0..20_000)
                .map(|n| {
                    let v = if n == 0 { y + 1.0 } else { y };
                    [y, _] = shaper.advance(&mut x, [-v; 2]);
                    v
                })
                .collect();
            for frequency in [band / 3.0, band, 0.05, 0.2, 0.5] {
                let (mut re, mut im) = (0.0, 0.0);
                for (n, v) in response.iter().enumerate() {
                    let angle = TAU * (frequency * n as f64).fract();
                    re += v * angle.cos();
                    im += v * angle.sin();
                }
                let (is, wanted) = (re.hypot(im), shaper.noise_gain(frequency));
                assert!(
                    (is - wanted).abs() < 1e-7,
                    "order {order} at {frequency}: {is} {wanted}"
                );
            }
            assert!((shaper.noise_gain(0.5) - max_gain).abs() < 1e-9);
            let highest = (1..=1000).map(|i| shaper.noise_gain(f64::from(i) / 2000.0));
            assert!(highest.fold(0.0, f64::max) < max_gain + 1e-9);
        }
    }

    /// Roots of the fifth-order Legendre polynomial in closed form.
    #[test]
    fn zeros_are_the_legendre_roots() {
        let root = (10.0_f64 / 7.0).sqrt();
        let wanted = [
            (5.0 - 2.0 * root).sqrt() / 3.0,
            (5.0 + 2.0 * root).sqrt() / 3.0,
        ];
        for (is, wanted) in legendre_roots(5).iter().zip(wanted) {
            assert!((is - wanted).abs() < 1e-14);
        }
        let shaper = Shaper::design(5, 0.01, 1.5).unwrap();
        assert!(shaper.noise_gain(0.0) < 1e-15);
        assert!(shaper.noise_gain(0.01 * wanted[0]) < 1e-15);
        assert!(shaper.noise_gain(0.01 * wanted[1]) < 1e-15);
    }

    #[test]
    fn unusable_values_are_refused() {
        for (order, band, max_gain) in [
            (4, 0.01, 1.5),
            (11, 0.01, 1.5),
            (5, 0.0, 1.5),
            (5, 0.25, 1.5),
            (5, f64::NAN, 1.5),
            (5, 0.01, 1.0),
            (5, 0.01, f64::NAN),
            (5, 0.01, f64::INFINITY),
            (5, 0.2, 1.1),
        ] {
            assert_eq!(Shaper::design(order, band, max_gain), Err(Error::Shaper));
        }
        assert!(Shaper::new(&[1.0, 0.1, 0.01], &[0.001]).is_ok());
        assert!(Shaper::new(&[1.0, 0.1], &[0.001]).is_err());
        assert!(Shaper::new(&[0.0, 0.1, 0.01], &[0.001]).is_err());
        assert!(Shaper::new(&[2.5, 0.1, 0.01], &[0.001]).is_err());
        assert!(Shaper::new(&[1.0, f64::NAN, 0.01], &[0.001]).is_err());
    }

    /// With `g = 0`, a loop of third order has `D = p^3 + a0 p^2 + (a1 + a2) p + a2`, where
    /// `p = z - 1`. That gives the weights for any three real poles.
    #[test]
    fn poles_outside_the_unit_circle_are_refused() {
        let loop_with = |poles: [f64; 3]| {
            let [p, q, r] = poles.map(|z| 1.0 - z);
            let a = [p + q + r, p * q + q * r + r * p - p * q * r, p * q * r];
            assert!(a[0] > 0.0);
            Shaper::new(&a, &[0.0])
        };
        for pole in [-0.999, -0.4, 0.0, 0.5, 0.9999] {
            assert!(loop_with([pole, 0.5, 0.6]).is_ok(), "{pole}");
        }
        for pole in [-0.4, 0.0, 0.5, 0.9999] {
            assert!(loop_with([pole; 3]).is_ok(), "{pole}");
        }
        for pole in [-1.2, -1.001, 1.001, 1.2] {
            let refused = loop_with([pole, 0.5, 0.6]);
            assert_eq!(refused, Err(Error::Shaper), "{pole}");
        }
    }
}
