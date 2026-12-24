//! From PCM frames to packed bits.

use crate::{
    Error, Hull, Pace, Stage,
    envelope::Envelope,
    fir::Fir,
    guard::Guard,
    modulator::{Modulator, Packer},
    spline,
};

/// Input frames per pass, small enough for the interpolated samples to stay in the cache.
const BLOCK: usize = 64;

/// Raises the sample rate: FIR stages in order, then a spline with a whole-number ratio.
#[derive(Debug, Clone)]
pub struct Interpolator {
    stages: Vec<Stage>,
    spline: usize,
    /// Bits per input frame, as the fraction `up / down`.
    up: u128,
    down: u128,
    /// Delay of the whole chain in bits, rounded to the nearest.
    delay: u64,
}

impl Interpolator {
    /// `spline` is the ratio of the last step, from 1 (none) to 256.
    ///
    /// The spline removes images only around multiples of its input rate. Let the stages
    /// raise the rate far enough before it, for example to 16 times 44.1 kHz.
    pub fn new(stages: Vec<Stage>, spline: usize) -> Result<Self, Error> {
        if !(1..=spline::MAX_RATIO).contains(&spline) {
            return Err(Error::SplineRatio);
        }
        let (mut up, mut down, mut span) = (1_u128, 1_u128, 0_u128);
        let steps = stages.iter().map(|s| (s.up, s.down, s.taps.len()));
        for (u, d, taps) in steps.chain([(spline, 1, 5 * (spline - 1) + 1)]) {
            // `span / down` is the distance from the first to the last tap, in output samples.
            let taps = (taps as u128 - 1).checked_mul(down);
            span = (span.checked_mul(u as u128))
                .and_then(|s| s.checked_add(taps?))
                .ok_or(Error::Stage)?;
            up = up.checked_mul(u as u128).ok_or(Error::Stage)?;
            down = down.checked_mul(d as u128).ok_or(Error::Stage)?;
        }
        // Keeps `frames * up` within 128 bits for every 64-bit count.
        if up > 1 << 60 || down > 1 << 60 {
            return Err(Error::Stage);
        }
        Ok(Self {
            stages,
            spline,
            up,
            down,
            delay: ((span + down) / (2 * down))
                .try_into()
                .map_err(|_| Error::Stage)?,
        })
    }

    /// Number of bits per channel that cover `frames` input frames, rounded up.
    ///
    /// When tracks are converted as one stream, a track that ends after `frames` frames in
    /// all ends at this bit.
    pub fn bits(&self, frames: u64) -> Result<u64, Error> {
        (u128::from(frames) * self.up)
            .div_ceil(self.down)
            .try_into()
            .map_err(|_| Error::TooLong)
    }
}

/// How the level of the input is handled.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Settings {
    /// Applied to both channels. Full scale is 1.
    pub gain: f64,
    /// The interpolated waveform is kept below this, from above 0 to 1, by lowering the gain
    /// around peaks. `None` leaves the gain alone and cuts off what exceeds 1.
    pub ceiling: Option<f64>,
    /// Gives both channels the lower of their two gains.
    pub linked: bool,
    /// How the gain moves. A rise is one of the attenuation.
    pub guard: Pace,
    /// How the loop moves between the filters and layers of the [`Hull`].
    pub envelope: Pace,
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            gain: 0.5,
            ceiling: Some(0.8),
            linked: true,
            guard: Pace {
                tile: 0.5e-3,
                rise: 0.2,
                fall: 0.002,
            },
            envelope: Pace {
                tile: 0.25e-3,
                rise: 0.25,
                fall: 0.00125,
            },
        }
    }
}

impl Pace {
    /// Length of a tile in samples at `rate`.
    fn samples(&self, rate: f64) -> Result<usize, Error> {
        let share = |v: f64| v > 0.0 && v <= 1.0;
        let samples = (self.tile * rate).round();
        let usable = (4.0..=1e6).contains(&samples) && self.rise >= 0.001;
        if usable && share(self.rise) && share(self.fall) {
            Ok(samples as usize)
        } else {
            Err(Error::Settings)
        }
    }
}

/// What happened to a stream so far.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct Report {
    /// The lowest factor by which the guard lowered the gain.
    pub lowest_gain: f64,
    /// Samples per channel that were cut off at 1 because there was no ceiling.
    pub cut_off: [u64; 2],
    /// How often the filters of the [`Hull`] had to pull its layers back per channel.
    pub pulls: [u64; 2],
    /// The largest error of the quantizer per channel. It stays within `1 + dither`.
    pub largest_error: [f64; 2],
}

/// Converts one continuous stereo stream.
///
/// The output is one byte per channel for every 8 bits, the earliest bit on top. A set bit
/// stands for +1 and a cleared bit for -1.
#[derive(Debug, Clone)]
pub struct Converter {
    interpolator: Interpolator,
    gain: f64,
    stages: Vec<Fir>,
    guard: Option<Guard>,
    weights: Vec<[f64; 5]>,
    /// The last five frames in front of the spline, the newest first.
    recent: [[f64; 2]; 5],
    /// What drives the loop, per channel.
    drive: [Vec<f64>; 2],
    cut_off: [u64; 2],
    envelope: Envelope,
    modulator: Modulator,
    bits: [Packer; 2],
    from: Vec<[f64; 2]>,
    to: Vec<[f64; 2]>,
    /// Input frames so far.
    frames: u64,
    /// Bytes per channel handed over so far.
    written: u64,
    /// Bytes still to be dropped, because they come before the first input frame.
    skip: u64,
    finished: bool,
}

impl Converter {
    /// `input_rate` is the sample rate of the input in Hz. It only sets how many samples the
    /// tiles in `settings` have.
    pub fn new(
        interpolator: &Interpolator,
        hull: &Hull,
        input_rate: f64,
        settings: &Settings,
    ) -> Result<Self, Error> {
        let gain_fits = settings.gain.is_finite() && settings.gain >= 0.0;
        let ceiling_fits = settings.ceiling.is_none_or(|c| c > 0.0 && c <= 1.0);
        if !gain_fits || !ceiling_fits {
            return Err(Error::Settings);
        }
        let bit_rate = input_rate * interpolator.up as f64 / interpolator.down as f64;
        let guard_tile = settings
            .guard
            .samples(bit_rate / interpolator.spline as f64)?;
        let envelope_tile = settings.envelope.samples(bit_rate)?;
        let weights = spline::weights(interpolator.spline);
        let mut converter = Self {
            gain: settings.gain,
            stages: interpolator.stages.iter().map(Fir::new).collect(),
            guard: settings.ceiling.map(|ceiling| {
                // Rounding must not lift the largest values above 1.
                Guard::new(
                    ceiling.min(1.0 - 1e-12),
                    settings.linked,
                    &weights,
                    &settings.guard,
                    guard_tile,
                )
            }),
            weights,
            recent: [[0.0; 2]; 5],
            drive: [Vec::new(), Vec::new()],
            cut_off: [0; 2],
            envelope: Envelope::new(&settings.envelope, envelope_tile),
            modulator: Modulator::new(hull, 2.0 * settings.envelope.tile * bit_rate),
            bits: [Packer::default(), Packer::default()],
            from: Vec::new(),
            to: Vec::new(),
            interpolator: interpolator.clone(),
            frames: 0,
            written: 0,
            skip: 0,
            finished: false,
        };
        converter.align();
        Ok(converter)
    }

    /// Starts a new, independent stream.
    pub fn restart(&mut self) {
        self.stages.iter_mut().for_each(Fir::restart);
        self.guard.iter_mut().for_each(Guard::restart);
        self.recent = [[0.0; 2]; 5];
        self.cut_off = [0; 2];
        self.envelope.restart();
        self.modulator.restart();
        self.bits.iter_mut().for_each(|bits| bits.bytes.clear());
        self.align();
        self.frames = 0;
        self.written = 0;
        self.finished = false;
    }

    /// Lets the bits of the delay end on a byte boundary, so that they can be dropped as bytes.
    fn align(&mut self) {
        let delay = self.interpolator.delay;
        for bits in &mut self.bits {
            bits.filled = (delay.wrapping_neg() % 8) as u32;
        }
        self.skip = delay.div_ceil(8);
    }

    /// Converts the next frames and appends the bytes that have become certain to `out`.
    ///
    /// The output lags behind by the delay of the filters and the look-ahead of the controls.
    /// [`Converter::finish`] returns the rest.
    pub fn push(&mut self, input: &[[f64; 2]], out: &mut Vec<[u8; 2]>) -> Result<(), Error> {
        if self.finished {
            return Err(Error::Finished);
        }
        if !input.as_flattened().iter().all(|v| v.is_finite()) {
            return Err(Error::Sample);
        }
        let frames = (self.frames.checked_add(input.len() as u64)).ok_or(Error::TooLong)?;
        let end = self.interpolator.bits(frames)? / 8;
        for block in input.chunks(BLOCK) {
            self.convert(block);
            self.release(end, out);
        }
        self.frames = frames;
        Ok(())
    }

    /// Appends the remaining bytes and returns the total number of bits per channel.
    ///
    /// The unused low bits of the last byte are zero. Further input needs a
    /// [`Converter::restart`].
    pub fn finish(&mut self, out: &mut Vec<[u8; 2]>) -> Result<u64, Error> {
        if self.finished {
            return Err(Error::Finished);
        }
        let bits = self.interpolator.bits(self.frames)?;
        let total = bits.div_ceil(8);
        while self.ready() < total {
            self.convert(&[[0.0; 2]; BLOCK]);
        }
        self.release(total, out);
        if let (Some(last), used @ 1..) = (out.last_mut(), bits % 8) {
            *last = last.map(|v| v & (0xFF_u8 << (8 - used)));
        }
        self.finished = true;
        Ok(bits)
    }

    fn convert(&mut self, input: &[[f64; 2]]) {
        self.from.clear();
        self.from.extend_from_slice(input);
        for stage in &mut self.stages {
            stage.process(&self.from, &mut self.to);
            std::mem::swap(&mut self.from, &mut self.to);
        }
        for v in self.from.as_flattened_mut() {
            *v *= self.gain;
        }
        if let Some(guard) = &mut self.guard {
            self.to.clear();
            guard.process(&self.from, &mut self.to);
            std::mem::swap(&mut self.from, &mut self.to);
        }
        self.drive.iter_mut().for_each(Vec::clear);
        for &frame in &self.from {
            self.recent.copy_within(..4, 1);
            self.recent[0] = frame;
            for (ch, drive) in self.drive.iter_mut().enumerate() {
                let [a, b, c, d, e] = self.recent.map(|v| v[ch]);
                let sums = self.weights.iter();
                let sums = sums.map(|w| w[0] * a + w[1] * b + w[2] * c + w[3] * d + w[4] * e);
                drive.extend(sums);
            }
        }
        for (drive, cut_off) in self.drive.iter_mut().zip(&mut self.cut_off) {
            // Written so that a NaN, which an overflow in the filters could leave, ends as well.
            // It becomes -1, because its sign may differ between CPUs.
            let fits = |v: &f64| v.abs() <= 1.0;
            let misfits = drive.iter().filter(|v| !fits(v)).count();
            if misfits > 0 {
                *cut_off += misfits as u64;
                for v in drive.iter_mut().filter(|v| !fits(v)) {
                    *v = if *v > 1.0 { 1.0 } else { -1.0 };
                }
            }
        }
        let drive = [&self.drive[0][..], &self.drive[1][..]];
        self.envelope.process(drive, |samples, levels| {
            self.modulator.process(samples, levels, &mut self.bits);
        });
        let early = self.skip.min(self.bits[0].bytes.len() as u64);
        for bits in &mut self.bits {
            bits.bytes.drain(..early as usize);
        }
        self.skip -= early;
    }

    /// Complete bytes so far, with those that `out` has already received.
    fn ready(&self) -> u64 {
        self.written + self.bits[0].bytes.len() as u64
    }

    /// Hands over the bytes up to number `end`, as far as they are complete.
    fn release(&mut self, end: u64, out: &mut Vec<[u8; 2]>) {
        let end = end.min(self.ready());
        let count = end.saturating_sub(self.written) as usize;
        let [left, right] = &mut self.bits;
        let left = left.bytes.drain(..count);
        out.extend(left.zip(right.bytes.drain(..count)).map(|(l, r)| [l, r]));
        self.written += count as u64;
    }

    /// What happened since the start of the stream.
    pub fn report(&self) -> Report {
        Report {
            lowest_gain: self.guard.as_ref().map_or(1.0, |g| g.lowest),
            cut_off: self.cut_off,
            pulls: self.modulator.pulls,
            largest_error: self.modulator.largest,
        }
    }
}
