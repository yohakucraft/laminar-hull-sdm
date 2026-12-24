# Design notes

Notes on the trade-offs behind [Laminar Hull SDM](../README.md) and the ideas we tried and left out.

## Error bound and weight budget

The README shows that if past errors stay within $1+D$ and $|v_n| \le 2+D$, the new error $|e_n|$ also stays within $1+D$. Checking both sign cases makes that step explicit: when the dither does not flip the sign of $v_n$, $|e_n| = \bigl||v_n|-1\bigr| \le 1+D$; when the dither does flip the sign, $|v_n| \le D$, so $|e_n| \le 1+|v_n| \le 1+D$.

Requiring $\sum_k h_k = 1$ puts a spectral zero at 0 Hz. The L1 bound then simplifies to a budget on the negative weights alone: to accept inputs up to amplitude $A$, the magnitudes of the negative weights may sum to at most

$$\frac{1-A}{2\,(1+D)}.$$

High input levels leave very little budget, and at $A=1$ none at all.

That derivation assumes exact real arithmetic. In `f64`, each step introduces rounding error on the order of $10^{-15}$, which could accumulate beyond the bound only if an input hit the worst-case sign pattern on every consecutive sample. Rather than padding the budget arbitrarily, `Report::largest_error` tracks the peak error observed in practice, and the test suite exercises it with broadband noise, square waves, and inputs well above full scale.

Because the bound assumes the worst possible error history on every sample, it is inherently conservative. A standard high-order IIR shaper violates that L1 condition yet stays stable and quieter on small signals, which is why the crate allows layering both.

## Designing the sparse filters

In-band noise power is quadratic in the weights while the negative-weight budget is linear. The solver maintains a small active set of tap delays, solves the constrained least-squares problem over that set, drops any tap whose weight crosses zero, and adds the unused delay with the steepest negative gradient, stopping once the duality gap falls within tolerance.

- **Basis of $1-z^{-k}$ differences.** When the weights sum to 1, $1-H(z) = \sum_k h_k\,(1-z^{-k})$. Every basis term is already small at low frequencies, so less precision is lost to cancellation.
- **Quantized weights.** Final weights are rounded to multiples of $2^{-40}$ so they sum to 1.0 exactly without exceeding the L1 budget.
- **Solver floor.** Down to roughly −170 dB of in-band noise, the duality gap confirms that the solution is within 0.2 dB of the global optimum. Below −170 dB, double-precision rounding obscures the gap, and a slightly tighter budget can occasionally land on a quieter rounded filter by chance.
- **Maximum tap delay.** Long delays pay off mostly at low input levels; by $A = 0.9$, the negative-weight budget is too tight to make much use of distant taps.

## Envelope and gain follower

Filter crossfading and peak gain control share the same envelope follower. Input time is divided into short tiles, each recording the level its samples require. Across tile boundaries the envelope slews by at most a fixed step per tile, starting early enough in the look-ahead window to meet every upcoming peak on time, and follows a smooth S-curve within each tile.

The release rate is deliberately slow. Rapidly varying the filter mix modulates the error stream and folds ultrasonic quantization noise down into the audio band. In our tests, letting the envelope track every cycle of a 50 or 100 Hz sine raised in-band noise around that tone by up to 17 dB; slowing the release to the default pace eliminated that modulation floor.

Look-ahead adds 1.3 ms of latency for filter selection plus 3.5 ms for peak gain riding, on top of the group delay of your FIR stages. `Converter` lines bit 0 up with the first input sample, but a live stream still lags by the sum of these delays.

## Running IIR layers on a shared error history

Written in error-feedback form, the internal states of an IIR noise shaper depend only on the past error sequence, not on what produced those errors. As long as the error sequence stays bounded and the shaper's poles lie inside the unit circle, every layer's states remain bounded as well (`Shaper::new` rejects poles on or outside the unit circle). That lets all IIR layers run continuously in parallel on the shared error history without startup transients, fades, or resets.

The FIR feedback filters are evaluated only when their blend weight is non-zero, so during quiet passages the inner loop costs little more than the IIR layers alone.

Whenever an active layer would push $|v_n|$ past $2+D$, the hull raises the bounded filter's blend share to the minimum value that restores $|v_n| \le 2+D$, then lets that extra share decay with a two-tile time constant. In the README benchmarks the bounded filters only had to step in at dither levels of 0.2 and above; a unit test forces it continuously with a layer that overloads on its own.

## Spline peak ceiling

Each output of the quartic spline is a weighted sum of five input frames whose individual gains may differ while the gain ramp is moving. To bound every inter-sample point conservatively, the gain control sums the positive and negative contributions of each five-sample window separately and takes the larger magnitude. Capping the tile gain at `ceiling / max(pos, neg)` guarantees that the reconstructed spline never exceeds `ceiling` regardless of how the gain slews across the window, at the minor cost of ducking slightly more than necessary on alternating-sign transients.

## Bit-identical output across CPUs

The streaming path uses a fixed sequence of `f64` additions, multiplications, and divisions, with no FMA instructions and no platform math calls. Trigonometric functions appear only during coefficient design (`Feedback::design`, `Hull::design`, `Shaper::design`); if you need identical bit streams across different platforms, design the coefficients once, store them, and construct via `Feedback::new`, `Shaper::new`, and `Stage::new`.

## What was left out

- **Zero-latency mode.** Without look-ahead, the filter blend and gain would have to jump instantaneously on transients rather than ramping smoothly ahead of them.
- **Multi-bit block precomputation.** Partial filter sums could be computed several bits ahead if no filter used tap delays 2 through 7, but the lowest-noise filters at small amplitudes rely heavily on those short delays, and reordering the sums would alter rounding.
- **Hand-written SIMD.** Maintaining a separate explicit SIMD loop alongside the scalar error-feedback and layer-blending path was not worth the duplication for the current throughput.
- **Automatic level grid selection.** `Hull::design` takes the amplitude breakpoints from the caller, since a good spacing depends on the crest factor and target gain of your material.
