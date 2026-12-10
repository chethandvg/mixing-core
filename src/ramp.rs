// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! The one control smoother every processor uses.

/// A control value that glides in a straight line to each new target over a
/// fixed number of frames and then sits exactly on it. Because the glide is
/// counted in frames, not blocks, the output does not depend on block size.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Ramp {
    value: f64,
    target: f64,
    step: f64,
    left: u32,
    len: u32,
}

impl Ramp {
    /// A ramp resting at `value`, gliding over `len` frames (at least 1).
    pub(crate) fn new(value: f64, len: u32) -> Self {
        Self {
            value,
            target: value,
            step: 0.0,
            left: 0,
            len: len.max(1),
        }
    }

    /// Glide from the current value to `target`.
    pub(crate) fn set(&mut self, target: f64) {
        if target == self.target {
            return;
        }
        self.target = target;
        self.step = (target - self.value) / self.len as f64;
        self.left = self.len;
    }

    /// End the glide now: the value is the target from the next frame on.
    pub(crate) fn snap(&mut self) {
        self.value = self.target;
        self.left = 0;
    }

    /// The value for the next frame.
    #[inline]
    pub(crate) fn next_value(&mut self) -> f64 {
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

    /// True when the value sits on its target.
    #[inline]
    pub(crate) fn steady(&self) -> bool {
        self.left == 0
    }

    /// The value the ramp is heading for.
    pub(crate) fn target(&self) -> f64 {
        self.target
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn glides_in_a_straight_line_and_lands_exactly() {
        let mut r = Ramp::new(0.0, 4);
        assert!(r.steady());
        r.set(1.0);
        let v: Vec<f64> = (0..6).map(|_| r.next_value()).collect();
        assert_eq!(v, [0.25, 0.5, 0.75, 1.0, 1.0, 1.0]);
        assert!(r.steady());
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
    }
}
