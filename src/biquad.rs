// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! Second-order sections: the building block of the three-band split.

use crate::{BLOCK_FRAMES, Result, positive, require};
use std::f64::consts::PI;

/// Filter memory smaller than this in size is set to exactly 0, once every
/// [`BLOCK_FRAMES`] frames, by the crate's processors ([`Split`](crate::Split),
/// [`ThreeBandEq`](crate::ThreeBandEq) and [`DjFilter`](crate::DjFilter)).
/// Without it a filter fed silence decays towards 0 for ever, through
/// subnormal numbers, which many processors compute far more slowly. 1e-30 is
/// 600 dB below full scale, far below the rounding of any sound, and far above
/// the subnormal range (below 2.2e-308). Those processors use only sections
/// with Q ≥ 1/√2, whose poles lie at least √2 − 1 from 0, so over 128 silent
/// frames their memory keeps at least about (√2 − 1)¹²⁸ ≈ 1e-49 of its size:
/// from 1e-30 it cannot reach the subnormal range before the next flush.
/// [`Biquad::tick`] used on its own does not flush, and the constructors accept
/// any Q > 0: below Q = 1/√2 the poles can lie closer to 0, and with Q ≤ 1/2 a
/// pole can lie at 0 itself.
pub const FLUSH_BELOW: f64 = 1e-30;

/// Counts frames and flushes a filter's memory every [`BLOCK_FRAMES`] frames.
/// The count runs from `new` or `reset`, not from the start of a block, so the
/// output does not depend on how the stream is cut into blocks.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct Flush(usize);

impl Flush {
    /// Counts one frame; on every [`BLOCK_FRAMES`]-th, sets each value of
    /// `state` smaller than [`FLUSH_BELOW`] in size to 0.
    #[inline]
    pub(crate) fn frame(&mut self, state: &mut [[f64; 2]]) {
        self.0 += 1;
        if self.0 == BLOCK_FRAMES {
            self.0 = 0;
            for v in state.as_flattened_mut() {
                if v.abs() < FLUSH_BELOW {
                    *v = 0.0;
                }
            }
        }
    }

    /// Starts the count again (with the filter's memory silenced).
    pub(crate) fn reset(&mut self) {
        self.0 = 0;
    }
}

/// A second-order section `H(z) = (b0 + b1·z⁻¹ + b2·z⁻²) / (1 + a1·z⁻¹ + a2·z⁻²)`,
/// run in transposed direct form II.
///
/// [`lowpass`](Self::lowpass), [`highpass`](Self::highpass) and
/// [`allpass`](Self::allpass) are the bilinear transform, prewarped at the
/// cutoff, of the analogue sections `1/(s² + s/Q + 1)`, `s²/(s² + s/Q + 1)` and
/// `(s² − s/Q + 1)/(s² + s/Q + 1)`. With `Q = 1/√2` these are the Butterworth
/// sections whose sums the Lean proofs are about (`proofs/MixingCore/Crossover.lean`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Biquad {
    /// Feed-forward coefficients.
    pub b: [f64; 3],
    /// Feedback coefficients `a1`, `a2` (`a0` is 1).
    pub a: [f64; 2],
}

/// `K = tan(π·f/sr)` and `1/(1 + K/Q + K²)`, after checking the arguments.
fn prewarp(sr: f64, f: f64, q: f64) -> Result<(f64, f64, f64)> {
    positive("sr", sr)?;
    require(
        f.is_finite() && f > 0.0 && f < sr / 2.0,
        "f",
        f,
        "greater than 0 and less than sr / 2",
    )?;
    let q = positive("q", q)?;
    let k = (PI * f / sr).tan();
    Ok((k, 1.0 / (1.0 + k / q + k * k), q))
}

impl Biquad {
    /// Low-pass with cutoff `f` Hz and quality factor `q` at sample rate `sr`.
    pub fn lowpass(sr: f64, f: f64, q: f64) -> Result<Self> {
        let (k, n, q) = prewarp(sr, f, q)?;
        let b0 = k * k * n;
        Ok(Self {
            b: [b0, 2.0 * b0, b0],
            a: [2.0 * (k * k - 1.0) * n, (1.0 - k / q + k * k) * n],
        })
    }

    /// High-pass with cutoff `f` Hz and quality factor `q` at sample rate `sr`.
    pub fn highpass(sr: f64, f: f64, q: f64) -> Result<Self> {
        let (k, n, q) = prewarp(sr, f, q)?;
        Ok(Self {
            b: [n, -2.0 * n, n],
            a: [2.0 * (k * k - 1.0) * n, (1.0 - k / q + k * k) * n],
        })
    }

    /// Allpass with the poles of the low- and high-pass above: magnitude 1,
    /// phase turning through −360° around `f`.
    pub fn allpass(sr: f64, f: f64, q: f64) -> Result<Self> {
        let (k, n, q) = prewarp(sr, f, q)?;
        let (a1, a2) = (2.0 * (k * k - 1.0) * n, (1.0 - k / q + k * k) * n);
        Ok(Self {
            b: [a2, a1, 1.0],
            a: [a1, a2],
        })
    }

    /// `[b0, b1, b2, a1, a2]`.
    pub fn coefficients(&self) -> [f64; 5] {
        [self.b[0], self.b[1], self.b[2], self.a[0], self.a[1]]
    }

    /// One sample through the section; `state` holds its two delays.
    #[inline]
    pub fn tick(&self, state: &mut [f64; 2], x: f64) -> f64 {
        let y = self.b[0] * x + state[0];
        state[0] = self.b[1] * x - self.a[0] * y + state[1];
        state[1] = self.b[2] * x - self.a[1] * y;
        y
    }

    /// The complex response `H(e^{iω})` at `f` Hz, as `(re, im)`.
    pub fn response(&self, sr: f64, f: f64) -> (f64, f64) {
        let w = 2.0 * PI * f / sr;
        let z1 = C(w.cos(), -w.sin());
        let z2 = z1.mul(z1);
        let num = C(self.b[0], 0.0)
            .add(z1.scale(self.b[1]))
            .add(z2.scale(self.b[2]));
        let den = C(1.0, 0.0)
            .add(z1.scale(self.a[0]))
            .add(z2.scale(self.a[1]));
        let h = num.div(den);
        (h.0, h.1)
    }
}

/// A complex number, just enough for frequency responses.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct C(pub f64, pub f64);

impl C {
    pub(crate) fn add(self, o: C) -> C {
        C(self.0 + o.0, self.1 + o.1)
    }
    pub(crate) fn mul(self, o: C) -> C {
        C(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0)
    }
    pub(crate) fn scale(self, k: f64) -> C {
        C(self.0 * k, self.1 * k)
    }
    pub(crate) fn div(self, o: C) -> C {
        let d = o.0 * o.0 + o.1 * o.1;
        C(
            (self.0 * o.0 + self.1 * o.1) / d,
            (self.1 * o.0 - self.0 * o.1) / d,
        )
    }
    pub(crate) fn abs(self) -> f64 {
        self.0.hypot(self.1)
    }
}

impl From<(f64, f64)> for C {
    fn from((re, im): (f64, f64)) -> Self {
        C(re, im)
    }
}

/// Coefficients `[b0, b1, b2, a1, a2]` of [`Biquad::lowpass`].
pub fn lowpass_coefficients(sr: f64, f: f64, q: f64) -> Result<[f64; 5]> {
    Biquad::lowpass(sr, f, q).map(|b| b.coefficients())
}

/// Coefficients `[b0, b1, b2, a1, a2]` of [`Biquad::highpass`].
pub fn highpass_coefficients(sr: f64, f: f64, q: f64) -> Result<[f64; 5]> {
    Biquad::highpass(sr, f, q).map(|b| b.coefficients())
}

/// Coefficients `[b0, b1, b2, a1, a2]` of [`Biquad::allpass`].
pub fn allpass_coefficients(sr: f64, f: f64, q: f64) -> Result<[f64; 5]> {
    Biquad::allpass(sr, f, q).map(|b| b.coefficients())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sections_have_their_textbook_gains() {
        let q = std::f64::consts::FRAC_1_SQRT_2;
        let lp = Biquad::lowpass(48_000.0, 1000.0, q).unwrap();
        let hp = Biquad::highpass(48_000.0, 1000.0, q).unwrap();
        let ap = Biquad::allpass(48_000.0, 1000.0, q).unwrap();
        // DC passes the low-pass, Nyquist the high-pass; -3.01 dB at the cutoff.
        assert!((lp.b.iter().sum::<f64>() / (1.0 + lp.a[0] + lp.a[1]) - 1.0).abs() < 1e-14);
        assert!((C::from(hp.response(48_000.0, 24_000.0)).abs() - 1.0).abs() < 1e-12);
        assert!((C::from(lp.response(48_000.0, 1000.0)).abs() - q).abs() < 1e-14);
        for f in [10.0, 1000.0, 23_000.0] {
            assert!((C::from(ap.response(48_000.0, f)).abs() - 1.0).abs() < 1e-14);
        }
        let mut s = [0.0; 2];
        let y: Vec<f64> = [1.0, 0.0, 0.0]
            .iter()
            .map(|&x| lp.tick(&mut s, x))
            .collect();
        assert_eq!(y[0], lp.b[0]);
        assert!(Biquad::lowpass(48_000.0, 24_000.0, q).is_err());
        assert!(Biquad::lowpass(48_000.0, 100.0, 0.0).is_err());
    }

    /// The pole of `z² + a1·z + a2` closest to 0, in size.
    fn nearest_pole(a: [f64; 2]) -> f64 {
        let d = a[0] * a[0] - 4.0 * a[1];
        if d < 0.0 {
            a[1].sqrt() // a complex pair, both of size √a2
        } else {
            ((a[0].abs() - d.sqrt()) / 2.0).abs()
        }
    }

    /// The bound in the FLUSH_BELOW doc: every section the crate's processors
    /// run (the split's crossovers, and the DJ filter at any cutoff and Edge)
    /// has its poles at least √2 − 1 from 0; a Biquad built with Q = 0.5 does not.
    #[test]
    fn the_processors_poles_stay_away_from_zero() {
        use crate::{BUTTERWORTH_Q, LOW_MID_HZ, MID_HIGH_HZ, filter_cutoff, filter_q};
        let bound = std::f64::consts::SQRT_2 - 1.0;
        let mut nearest = f64::INFINITY;
        for sr in [8000_u32, 44_100, 48_000, 96_000, 192_000] {
            let s = f64::from(sr);
            let mut sections = vec![];
            for f in [LOW_MID_HZ, MID_HIGH_HZ] {
                sections.push(Biquad::lowpass(s, f, BUTTERWORTH_Q).unwrap());
                sections.push(Biquad::highpass(s, f, BUTTERWORTH_Q).unwrap());
                sections.push(Biquad::allpass(s, f, BUTTERWORTH_Q).unwrap());
            }
            for i in 0..=200 {
                let f = filter_cutoff(-1.0 + f64::from(i) / 100.0, sr).unwrap();
                for e in [0.0, 0.25, 0.5, 1.0] {
                    let q = filter_q(e).unwrap();
                    sections.push(Biquad::lowpass(s, f, q).unwrap());
                    sections.push(Biquad::highpass(s, f, q).unwrap());
                }
            }
            for b in sections {
                nearest = nearest.min(nearest_pole(b.a));
            }
            assert!(nearest_pole(Biquad::lowpass(s, s / 4.0, 0.5).unwrap().a) < bound);
        }
        println!("nearest pole of the processors' sections: {nearest} (bound {bound})");
        assert!(nearest >= bound * (1.0 - 1e-12));
    }

    /// Subnormal values and values other than 0 among the outputs `out` and the
    /// filter memory `state`.
    fn tally(out: &[&[f64]], state: &[[f64; 2]]) -> [usize; 2] {
        let all = out
            .iter()
            .flat_map(|o| o.iter())
            .chain(state.as_flattened());
        all.fold([0, 0], |[s, n], v| {
            [
                s + usize::from(v.is_subnormal()),
                n + usize::from(*v != 0.0),
            ]
        })
    }

    /// Feeds `process` 0.5 s of stereo noise, then silence in blocks of 97
    /// frames (so that block ends fall between flushes), for at most 10 s.
    /// `process` works in place and returns the [`tally`] of its outputs and
    /// memory. Fails on any subnormal value; returns the time by which the
    /// silence brought outputs and memory to exactly 0, where they must then
    /// stay for 0.5 s.
    fn settle(sr: u32, what: &str, mut process: impl FnMut(&mut [f64]) -> [usize; 2]) -> f64 {
        let mut rng = signal_core::SplitMix64::new(u64::from(sr));
        let mut buf = [0.0; 2 * 97];
        for _ in 0..sr / 2 / 97 {
            buf.iter_mut().for_each(|v| *v = rng.uniform(-1.0, 1.0));
            process(&mut buf);
        }
        let mut zero_since = None;
        for i in 0..10 * sr / 97 {
            buf.fill(0.0);
            let [subnormal, nonzero] = process(&mut buf);
            let t = f64::from((i + 1) * 97) / f64::from(sr);
            assert_eq!(subnormal, 0, "{what} at {sr} Hz: subnormal by {t} s");
            match (nonzero, zero_since) {
                (0, None) => zero_since = Some((i, t)),
                (0, Some((at, t0))) if (i - at) * 97 >= sr / 2 => return t0,
                (0, Some(_)) => {}
                (_, z) => assert!(z.is_none(), "{what} at {sr} Hz: woke up by {t} s"),
            }
        }
        panic!("{what} at {sr} Hz: not at rest after 10 s of silence");
    }

    /// mix:NO-SUBNORMALS: after loud input, silence brings the memory and the
    /// output of every filter to exactly 0, never through subnormal numbers.
    #[test]
    fn silence_comes_to_rest_at_exactly_zero() {
        use crate::{Band, DjFilter, Split, ThreeBandEq};
        let mut slowest = (0.0, String::new());
        let mut note = |t: f64, what: String| {
            if t > slowest.0 {
                slowest = (t, what);
            }
        };
        for sr in [8000, 48_000, 192_000] {
            let mut split = Split::new(sr, 2).unwrap();
            let mut bands = [[0.0; 2 * 97]; 3];
            let t = settle(sr, "split", |b| {
                let [l, m, h] = &mut bands;
                split.process(b, l, m, h).unwrap();
                tally(&[&l[..], &m[..], &h[..]], split.state())
            });
            note(t, format!("split at {sr} Hz"));
            let mut eq = ThreeBandEq::new(sr, 2).unwrap();
            eq.set_gain(Band::Mid, 4.0).unwrap();
            eq.set_kill(Band::High, true);
            eq.snap();
            let t = settle(sr, "EQ", |b| {
                eq.process(b).unwrap();
                tally(&[&*b], eq.state())
            });
            note(t, format!("EQ at {sr} Hz"));
            // Gains below MIN_BAND_GAIN work as kills; gains at it are applied.
            for (g, db) in [(1e-300, -6000.0), (crate::MIN_BAND_GAIN, -300.0)] {
                let mut tiny = ThreeBandEq::new(sr, 2).unwrap();
                tiny.set_gain(Band::Low, g).unwrap();
                tiny.set_gain(Band::Mid, g).unwrap();
                tiny.set_gain_db(Band::High, db).unwrap();
                tiny.snap();
                let what = format!("EQ with gains {g:e}, {g:e} and {db} dB");
                let t = settle(sr, &what, |b| {
                    tiny.process(b).unwrap();
                    tally(&[&*b], tiny.state())
                });
                note(t, format!("{what} at {sr} Hz"));
            }
            for k in [-1.0, -0.5, -0.03, 0.0, 0.03, 0.5, 1.0] {
                for edge in [0.0, 1.0] {
                    let mut f = DjFilter::new(sr, 2).unwrap();
                    f.set_control(k).unwrap();
                    f.set_edge(edge).unwrap();
                    f.snap();
                    let what = format!("filter k = {k}, Edge {edge}");
                    let t = settle(sr, &what, |b| {
                        f.process(b).unwrap();
                        tally(&[&*b], f.state())
                    });
                    note(t, format!("{what} at {sr} Hz"));
                }
            }
        }
        println!("slowest to rest: {} by {:.2} s", slowest.1, slowest.0);
    }
}
