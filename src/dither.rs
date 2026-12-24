//! Triangular dither from one `xorshift64*` generator per channel.

/// Where the generators of the left and the right channel start.
pub(crate) const SEEDS: [u64; 2] = [0x9E37_79B9_7F4A_7C15, 0xD1B5_4A32_D192_ED03];

#[derive(Debug, Clone)]
pub(crate) struct Dither {
    state: u64,
    peak: f64,
}

impl Dither {
    pub fn new(seed: u64, peak: f64) -> Self {
        Self { state: seed, peak }
    }

    /// The difference of two uniform 53-bit numbers, scaled to stay within `-peak..=peak`.
    #[inline(always)]
    pub fn next(&mut self) -> f64 {
        let first = self.uniform();
        self.peak * (first - self.uniform())
    }

    #[inline(always)]
    fn uniform(&mut self) -> f64 {
        self.state ^= self.state >> 12;
        self.state ^= self.state << 25;
        self.state ^= self.state >> 27;
        let word = self.state.wrapping_mul(0x2545_F491_4F6C_DD1D);
        // The number fits a signed type as well, which is quicker to convert.
        (word >> 11) as i64 as f64 * (1.0 / 9_007_199_254_740_992.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A triangle of half width `p` has the variance `p^2 / 6`.
    #[test]
    fn the_distribution_is_a_triangle() {
        for seed in SEEDS {
            let mut dither = Dither::new(seed, 0.5);
            let values: Vec<f64> = (0..200_000).map(|_| dither.next()).collect();
            let mean = |f: fn(f64) -> f64| values.iter().map(|v| f(*v)).sum::<f64>() / 200_000.0;
            assert!(values.iter().all(|v| v.abs() <= 0.5));
            assert!(mean(|v| v).abs() < 2e-3);
            assert!((mean(|v| v * v) - 0.25 / 6.0).abs() < 5e-4);
            // A quarter of the area lies beyond half the peak.
            assert!((mean(|v| f64::from(u8::from(v.abs() > 0.25))) - 0.25).abs() < 5e-3);
        }
    }
}
