// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! Fixed buffers indexed by absolute frame numbers, and the time map that ties
//! output frames to input positions.

use crate::Playhead;
use std::ops::AddAssign;

/// One channel of samples (or energies) addressed by absolute frame number
/// `t` (which may be negative), stored modulo a power-of-two capacity. The
/// owner keeps every span it uses shorter than the capacity.
pub(crate) struct Ring<T> {
    data: Vec<T>,
    mask: usize,
}

impl<T: Copy + Default + AddAssign> Ring<T> {
    /// A ring of at least `cap` values, all zero.
    pub(crate) fn new(cap: usize) -> Self {
        let cap = cap.next_power_of_two();
        Self {
            data: vec![T::default(); cap],
            mask: cap - 1,
        }
    }

    #[inline]
    fn slot(&self, t: i64) -> usize {
        (t as usize) & self.mask
    }

    /// The value at frame `t`.
    #[inline]
    pub(crate) fn at(&self, t: i64) -> T {
        self.data[self.slot(t)]
    }

    /// Sets the value at frame `t`.
    #[inline]
    pub(crate) fn set(&mut self, t: i64, v: T) {
        let i = self.slot(t);
        self.data[i] = v;
    }

    /// The two stored runs that hold frames `start .. start + len`.
    fn runs(&self, start: i64, len: usize) -> (usize, usize) {
        let i = self.slot(start);
        let first = len.min(self.data.len() - i);
        (i, first)
    }

    /// Copies frames `start .. start + out.len()` into `out`; frames before
    /// `valid_from` read as zero.
    pub(crate) fn read(&self, start: i64, valid_from: i64, out: &mut [T]) {
        let skip = (valid_from - start).clamp(0, out.len() as i64) as usize;
        out[..skip].fill(T::default());
        let (out, start) = (&mut out[skip..], start + skip as i64);
        let (i, first) = self.runs(start, out.len());
        out[..first].copy_from_slice(&self.data[i..i + first]);
        let rest = out.len() - first;
        out[first..].copy_from_slice(&self.data[..rest]);
    }

    /// Adds `src` into frames `start .. start + src.len()`.
    pub(crate) fn add(&mut self, start: i64, src: &[T]) {
        let (i, first) = self.runs(start, src.len());
        for (d, &s) in self.data[i..i + first].iter_mut().zip(src) {
            *d += s;
        }
        for (d, &s) in self.data.iter_mut().zip(&src[first..]) {
            *d += s;
        }
    }

    /// Sets frames `start .. start + len` to zero.
    pub(crate) fn clear(&mut self, start: i64, len: usize) {
        let (i, first) = self.runs(start, len);
        self.data[i..i + first].fill(T::default());
        self.data[..len - first].fill(T::default());
    }

    /// Sets every value to zero.
    pub(crate) fn clear_all(&mut self) {
        self.data.fill(T::default());
    }
}

/// The most rate changes that can wait to take effect at once.
const KNOTS: usize = 64;

/// One piece of the time map: from output frame `j` on, the input position
/// moves from `head` at its rate.
#[derive(Clone, Copy)]
struct Knot {
    j: i64,
    head: Playhead,
}

/// The input position that each output frame of the stretch plays, as a
/// piecewise straight line kept with exact position accounting (a
/// [`Playhead`] per piece, so rounding never builds up). Output frame 0 plays
/// input position 0; earlier frames continue the first piece backwards.
pub(crate) struct TimeMap {
    knots: [Knot; KNOTS],
    first: usize,
    len: usize,
    /// No position has been asked for since the reset: a rate change applies
    /// from the start.
    fresh: bool,
    /// The largest output frame asked for so far.
    asked: i64,
}

impl TimeMap {
    pub(crate) fn new(rate: f64) -> Self {
        let mut map = Self {
            knots: [Knot {
                j: 0,
                head: Playhead::new(0.0).expect("0 is a valid position"),
            }; KNOTS],
            first: 0,
            len: 1,
            fresh: true,
            asked: i64::MIN,
        };
        map.reset(rate);
        map
    }

    /// Back to output frame 0 at input position 0, moving at `rate`.
    pub(crate) fn reset(&mut self, rate: f64) {
        let mut head = Playhead::new(0.0).expect("0 is a valid position");
        let _ = head.set_rate(rate);
        self.knots[0] = Knot { j: 0, head };
        (self.first, self.len, self.fresh, self.asked) = (0, 1, true, i64::MIN);
    }

    fn knot(&self, i: usize) -> &Knot {
        &self.knots[(self.first + i) % KNOTS]
    }

    /// The knot in force at output frame `j` (the first one before any knot).
    fn knot_at(&self, j: i64) -> &Knot {
        (1..self.len)
            .rev()
            .map(|i| self.knot(i))
            .find(|k| k.j <= j)
            .unwrap_or_else(|| self.knot(0))
    }

    /// The exact input position `(whole, fraction)` for output frame `j`, as
    /// planned: the map from `j` on can no longer change.
    pub(crate) fn head_at(&mut self, j: i64) -> (i64, f64) {
        self.fresh = false;
        self.asked = self.asked.max(j);
        self.head(j)
    }

    /// The input position for output frame `j` as the map stands, without
    /// fixing it.
    pub(crate) fn head(&self, j: i64) -> (i64, f64) {
        let k = *self.knot_at(j);
        if j >= k.j {
            let mut h = k.head;
            h.advance((j - k.j) as u64);
            h.position()
        } else {
            let (w, f) = k.head.position();
            let back = f + (j - k.j) as f64 * k.head.rate();
            let fl = back.floor();
            (w + fl as i64, back - fl)
        }
    }

    /// The input position for output frame `j`, as one number.
    pub(crate) fn pos(&mut self, j: i64) -> f64 {
        let (w, f) = self.head_at(j);
        w as f64 + f
    }

    /// The rate in force at output frame `j`.
    pub(crate) fn rate_at(&self, j: i64) -> f64 {
        self.knot_at(j).head.rate()
    }

    /// The rate that new knots continue from (the newest one's).
    pub(crate) fn newest_rate(&self) -> f64 {
        self.knot(self.len - 1).head.rate()
    }

    /// Plays `rate` from output frame `j` on (from the start if no position
    /// has been asked for yet). `j` must lie beyond every frame asked for so
    /// far; a change at or before the newest knot replaces that knot's rate.
    pub(crate) fn set_rate(&mut self, j: i64, rate: f64) {
        if self.fresh {
            self.reset(rate);
            return;
        }
        debug_assert!(j > self.asked, "a rate change at {j} after {}", self.asked);
        let newest = (self.first + self.len - 1) % KNOTS;
        if self.knots[newest].j >= j || self.len == KNOTS {
            let _ = self.knots[newest].head.set_rate(rate);
            return;
        }
        // The newest knot moved on to `j`, then re-anchored there at the new rate.
        let k = self.knots[newest];
        let mut head = k.head;
        head.advance((j - k.j) as u64);
        let _ = head.set_rate(rate);
        self.knots[(self.first + self.len) % KNOTS] = Knot { j, head };
        self.len += 1;
    }

    /// Forgets knots that no output frame from `j` on needs.
    pub(crate) fn forget_before(&mut self, j: i64) {
        while self.len > 1 && self.knot(1).j <= j {
            self.first = (self.first + 1) % KNOTS;
            self.len -= 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rings_wrap_and_read_zero_before_the_start() {
        let mut r = Ring::<f32>::new(6);
        r.add(6, &[1.0, 2.0, 3.0, 4.0]);
        let mut out = [9.0; 5];
        r.read(5, 7, &mut out);
        assert_eq!(out, [0.0, 0.0, 2.0, 3.0, 4.0]);
        r.clear(7, 2);
        assert_eq!((r.at(6), r.at(7), r.at(8), r.at(9)), (1.0, 0.0, 0.0, 4.0));
        r.set(-1, 5.0);
        assert_eq!(r.at(7), 5.0);
        r.clear_all();
        assert_eq!(r.at(6), 0.0);
    }

    #[test]
    fn the_map_follows_its_rates_exactly() {
        let mut m = TimeMap::new(1.0);
        m.set_rate(0, 1.5); // nothing asked yet: from the start
        assert_eq!(m.pos(10), 15.0);
        assert_eq!(m.pos(-4), -6.0);
        m.set_rate(100, 0.75);
        m.set_rate(100, 0.5); // the same frame: replaced
        assert_eq!(m.pos(100), 150.0);
        assert_eq!(m.pos(110), 155.0);
        assert_eq!(
            (m.rate_at(99), m.rate_at(100), m.newest_rate()),
            (1.5, 0.5, 0.5)
        );
        m.set_rate(201, 1.08);
        assert_eq!(m.head_at(201), (200, 0.5));
        let (w, f) = m.head_at(201 + 1000);
        assert_eq!((w, f), (1280, 0.5 + 1000.0 * 1.08 - 1080.0));
        m.forget_before(150);
        assert_eq!((m.len, m.pos(150)), (2, 175.0));
    }
}
