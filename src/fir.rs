//! FIR stages that change the sample rate by a fixed ratio.

use crate::Error;

const MAX_FACTOR: usize = 4096;

/// One filter that raises the sample rate by `up / down`.
#[derive(Debug, Clone, PartialEq)]
pub struct Stage {
    pub(crate) up: usize,
    pub(crate) down: usize,
    pub(crate) taps: Vec<f64>,
}

impl Stage {
    /// `taps` run at `up` times the input rate of this stage and should add up to `up`.
    ///
    /// They are taken to be symmetric, which puts the delay at the middle tap. Other taps
    /// also work, but then the output is not aligned with the input.
    pub fn new(up: usize, down: usize, taps: &[f64]) -> Result<Self, Error> {
        let factors = 1..=MAX_FACTOR;
        let usable = factors.contains(&up) && factors.contains(&down) && !taps.is_empty();
        if !usable || !taps.iter().all(|v| v.is_finite()) {
            return Err(Error::Stage);
        }
        Ok(Self {
            up,
            down,
            taps: taps.to_vec(),
        })
    }
}

/// A stage with its history.
#[derive(Debug, Clone)]
pub(crate) struct Fir {
    down: usize,
    /// The taps of each of the `up` output phases, for the newest frame first.
    phases: Vec<Vec<f64>>,
    /// The last `past` frames, followed by the current block while it is processed.
    history: Vec<[f64; 2]>,
    past: usize,
    /// Phase of the next output, counted from the next input frame.
    next: usize,
}

impl Fir {
    pub fn new(stage: &Stage) -> Self {
        let taps = |phase| stage.taps.iter().skip(phase).step_by(stage.up).copied();
        let past = (stage.taps.len() - 1) / stage.up;
        Self {
            down: stage.down,
            phases: (0..stage.up).map(|p| taps(p).collect()).collect(),
            history: vec![[0.0; 2]; past],
            past,
            next: 0,
        }
    }

    pub fn restart(&mut self) {
        self.history.fill([0.0; 2]);
        self.next = 0;
    }

    /// Replaces the contents of `out` with the output for `input`.
    pub fn process(&mut self, input: &[[f64; 2]], out: &mut Vec<[f64; 2]>) {
        out.clear();
        self.history.extend_from_slice(input);
        let up = self.phases.len();
        for end in self.past + 1..=self.history.len() {
            while self.next < up {
                let newest_first = self.history[..end].iter().rev();
                let mut sum = [0.0; 2];
                for (tap, frame) in self.phases[self.next].iter().zip(newest_first) {
                    sum[0] += tap * frame[0];
                    sum[1] += tap * frame[1];
                }
                out.push(sum);
                self.next += self.down;
            }
            self.next -= up;
        }
        self.history.drain(..input.len());
    }
}
