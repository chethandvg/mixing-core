// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! The one control smoother every processor uses, exported so that an engine
//! glides its own controls the same way.

use crate::{Result, sample_rate};

/// A control value that glides in a straight line to each new target over a
/// fixed number of frames and then sits exactly on it. Because the glide is
/// counted in frames, not blocks, the output does not depend on block size
/// (`mix:RAMP-GLIDE`).
///
/// ```
/// use mixing_core::{Ramp, ramp_frames};
///
/// let mut gain = Ramp::new(0.0, ramp_frames(48_000)?); // 240 frames, 5 ms
/// gain.set(1.0);
/// assert_eq!(gain.next_value(), 1.0 / 240.0);
/// for _ in 1..240 {
///     gain.next_value();
/// }
/// assert!(gain.steady() && gain.value() == 1.0);
/// # Ok::<(), mixing_core::MixError>(())
/// ```
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ramp {
    value: f64,
    target: f64,
    step: f64,
    left: u32,
    len: u32,
}

impl Ramp {
    /// A ramp resting at `value`, gliding over `len` frames (at least 1).
    pub fn new(value: f64, len: u32) -> Self {
        Self {
            value,
            target: value,
            step: 0.0,
            left: 0,
            len: len.max(1),
        }
    }

    /// Glide from the current value to `target` (a new target mid-glide starts
    /// a new glide from where the value is).
    pub fn set(&mut self, target: f64) {
        if target == self.target {
            return;
        }
        self.target = target;
        self.step = (target - self.value) / self.len as f64;
        self.left = self.len;
    }

    /// End the glide now: the value is the target from the next frame on.
    pub fn snap(&mut self) {
        self.value = self.target;
        self.left = 0;
    }

    /// Jump to `value` at once and rest there.
    pub fn reset(&mut self, value: f64) {
        (self.value, self.target, self.left) = (value, value, 0);
    }

    /// The value for the next frame.
    #[inline]
    pub fn next_value(&mut self) -> f64 {
        if self.left > 0 {
            self.left -= 1;
            self.value = if self.left == 0 {
                self.target
            } else {
                self.value + self.step
            };
        }
        self.value
    }

    /// The value of the last frame (the resting value before any frame).
    pub fn value(&self) -> f64 {
        self.value
    }

    /// True when the value sits on its target.
    #[inline]
    pub fn steady(&self) -> bool {
        self.left == 0
    }

    /// The value the ramp is heading for.
    pub fn target(&self) -> f64 {
        self.target
    }

    /// Frames until the value sits on its target (0 when steady).
    pub fn left(&self) -> u32 {
        self.left
    }

    /// The glide length in frames.
    pub fn frames(&self) -> u32 {
        self.len
    }
}

/// The frames of a glide of [`RAMP_SECONDS`](crate::RAMP_SECONDS) at `sr`:
/// `round(sr · 0.005)`, 240 at 48 kHz and 221 at 44.1 kHz. Every processor of
/// this crate glides its controls over this many frames.
pub fn ramp_frames(sr: u32) -> Result<u32> {
    Ok(crate::ramp_len(sample_rate(sr)?))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn glides_in_a_straight_line_and_lands_exactly() {
        let mut r = Ramp::new(0.0, 4);
        assert!(r.steady());
        r.set(1.0);
        assert_eq!((r.left(), r.frames()), (4, 4));
        let v: Vec<f64> = (0..6).map(|_| r.next_value()).collect();
        assert_eq!(v, [0.25, 0.5, 0.75, 1.0, 1.0, 1.0]);
        assert!(r.steady() && r.value() == 1.0);
        r.set(0.1);
        r.next_value();
        r.set(0.3); // a new target mid-glide starts a new glide from where it is
        for _ in 0..4 {
            r.next_value();
        }
        assert_eq!(r.next_value(), 0.3);
        r.set(2.0);
        r.snap();
        assert_eq!((r.next_value(), r.target()), (2.0, 2.0));
        r.set(5.0);
        r.reset(-1.0);
        assert!(r.steady());
        assert_eq!((r.next_value(), r.target(), r.left()), (-1.0, -1.0, 0));
        assert_eq!(Ramp::new(0.0, 0).frames(), 1);
        assert_eq!(
            (ramp_frames(48_000), ramp_frames(44_100)),
            (Ok(240), Ok(221))
        );
        assert!(ramp_frames(4000).is_err());
    }
}
