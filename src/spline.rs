//! The last interpolation step: five moving averages in a row.
//!
//! Together they are what a fifth-order CIC interpolator does. The first average is the
//! same as repeating each sample `ratio` times. The impulse response is a
//! B-spline that spans five input samples, so each output is a weighted sum of the
//! last five inputs, and the weights of one output add up to 1.

pub(crate) const MAX_RATIO: usize = 256;

/// `weights[p][j]` belongs to output phase `p` and the input `j` samples ago.
pub(crate) fn weights(ratio: usize) -> Vec<[f64; 5]> {
    let mut response = vec![1_u64; ratio];
    for _ in 0..4 {
        let mut next = vec![0; response.len() + ratio - 1];
        for (i, &v) in response.iter().enumerate() {
            for slot in &mut next[i..i + ratio] {
                *slot += v;
            }
        }
        response = next;
    }
    // Every count is far below 2^53, so the only rounding is in the division.
    let total = (ratio as u64).pow(4) as f64;
    (0..ratio)
        .map(|p| {
            std::array::from_fn(|j| {
                response
                    .get(j * ratio + p)
                    .map_or(0.0, |&v| v as f64 / total)
            })
        })
        .collect()
}

/// Gain of the spline at `frequency`, in cycles per sample before the spline.
///
/// It falls slightly towards the top of the band. Dividing the response of one of the
/// FIR stages by this value makes the whole chain flat.
pub fn spline_gain(frequency: f64, ratio: usize) -> f64 {
    let sinc = |x: f64| {
        let x = std::f64::consts::PI * x;
        if x == 0.0 { 1.0 } else { x.sin() / x }
    };
    (sinc(frequency) / sinc(frequency / ratio as f64)).powi(5)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The weights do the same as repeating every sample and averaging five times.
    #[test]
    fn weights_match_five_moving_averages() {
        let input: Vec<f64> = (0..20).map(|i| f64::from(i * i % 17 - 8)).collect();
        for ratio in [1, 2, 3, 8, 64] {
            let mut slow: Vec<f64> = input.iter().flat_map(|&x| vec![x; ratio]).collect();
            // The first average is the repetition itself.
            for _ in 0..4 {
                slow = (0..slow.len())
                    .map(|i| {
                        slow[(i + 1).saturating_sub(ratio)..=i].iter().sum::<f64>() / ratio as f64
                    })
                    .collect();
            }
            let weights = weights(ratio);
            for (i, slow) in slow.iter().enumerate() {
                let w = &weights[i % ratio];
                let terms = (0..5).filter_map(|j| Some(w[j] * input[(i / ratio).checked_sub(j)?]));
                assert!(
                    (terms.sum::<f64>() - slow).abs() < 1e-12,
                    "ratio {ratio}, output {i}"
                );
            }
        }
    }

    #[test]
    fn gain_is_the_spectrum_of_the_weights() {
        let weights = weights(8);
        for frequency in [0.0, 0.01, 0.1, 0.3] {
            let (mut re, mut im) = (0.0, 0.0);
            for (p, w) in weights.iter().enumerate() {
                for (j, w) in w.iter().enumerate() {
                    let angle = std::f64::consts::TAU * frequency * (j as f64 + p as f64 / 8.0);
                    re += w / 8.0 * angle.cos();
                    im += w / 8.0 * angle.sin();
                }
            }
            assert!((re.hypot(im) - spline_gain(frequency, 8)).abs() < 1e-12);
        }
    }
}
