// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! The brickwall limiter with look-ahead.

use crate::{Result, channel_count, frames, in_blocks, require, sample_rate, within};

/// A usual look-ahead, in seconds (1.5 ms: 72 frames at 48 kHz).
pub const LOOKAHEAD_SECONDS: f64 = 0.0015;

/// The longest look-ahead accepted, in seconds.
pub const MAX_LOOKAHEAD_SECONDS: f64 = 0.1;

/// A usual release time, in seconds: how fast the gain returns towards 1.
pub const RELEASE_SECONDS: f64 = 0.05;

/// The longest release time accepted, in seconds. It keeps the release factor
/// clearly below 1 at any sample rate, so that the release always ends.
pub const MAX_RELEASE_SECONDS: f64 = 10.0;

/// A brickwall limiter with look-ahead: no output sample is ever larger than
/// the ceiling.
///
/// The sound is delayed by `L` frames ([`latency`](Self::latency)). For each
/// incoming frame the limiter works out the gain it needs (`ceiling / peak`,
/// or 1 if the frame is within the ceiling; one gain for all channels, so the
/// stereo image stays put), takes the smallest such gain of the last `L + 1`
/// frames, lets the envelope follow it down at once and back up with the
/// release time, and applies the mean of the last `L + 1` envelope values to the
/// frame leaving the delay line. That mean never exceeds the gain the leaving
/// frame needs (proved in Lean, `mix:LIMITER-GAIN-RULE`), so the gain is
/// already low when a peak arrives, and it falls along a smooth ramp. A final
/// clamp to the ceiling removes the floating-point rounding that exact
/// arithmetic does not have. Non-finite input samples (NaN, ±∞) are treated as
/// silence.
///
/// The release ends: just below 1 the doubles are 2⁻⁵³ apart, so the release
/// step stops moving the envelope about 2⁻⁵⁴/(1 − r) short of 1 (1.3e-13 for
/// [`RELEASE_SECONDS`] at 48 kHz). When it stops and nothing in the window
/// needs limiting, the envelope is set to exactly 1; that is still the window
/// minimum, so the proved rule covers it. Below the ceiling, once the release
/// has finished, the output is the input delayed by `L` frames, bit for bit
/// (`mix:LIMITER-TRANSPARENT`).
#[derive(Clone, Debug)]
pub struct Limiter {
    channels: usize,
    ceiling: f64,
    look: usize,
    release: f64,
    /// `L` frames of delayed sound.
    delay: Vec<f64>,
    /// Sliding-window minimum: a ring of (frame number, required gain) pairs
    /// with increasing gains, at most `L + 1` long.
    win_t: Vec<u64>,
    win_g: Vec<f64>,
    win_head: usize,
    win_len: usize,
    /// The last `L + 1` envelope values, their sum, and how many are below 1.
    window: Vec<f64>,
    sum: f64,
    below: usize,
    env: f64,
    gain: f64,
    t: u64,
}

impl Limiter {
    /// A limiter at sample rate `sr` for `channels` interleaved channels, with
    /// its ceiling at `ceiling_db` dBFS (at most 0, converted by
    /// `audio_safety_math::db_to_amplitude`), a look-ahead of `lookahead_s`
    /// seconds (rounded to whole frames, at least one) and a release time
    /// constant of `release_s` seconds (greater than 0, at most
    /// [`MAX_RELEASE_SECONDS`]).
    pub fn new(
        sr: u32,
        channels: usize,
        ceiling_db: f64,
        lookahead_s: f64,
        release_s: f64,
    ) -> Result<Self> {
        let channels = channel_count(channels)?;
        let ceiling_db = within("ceiling_db", ceiling_db, -200.0, 0.0, "between -200 and 0")?;
        let look = limiter_latency(sr, lookahead_s)?;
        require(
            release_s > 0.0 && release_s <= MAX_RELEASE_SECONDS,
            "release_s",
            release_s,
            "greater than 0 and at most MAX_RELEASE_SECONDS (10)",
        )?;
        let release = (-1.0 / (release_s * sample_rate(sr)?)).exp();
        let n = look + 1;
        Ok(Self {
            channels,
            ceiling: audio_safety_math::db_to_amplitude(ceiling_db)?,
            look,
            release,
            delay: vec![0.0; look * channels],
            win_t: vec![0; n],
            win_g: vec![1.0; n],
            win_head: 0,
            win_len: 0,
            window: vec![1.0; n],
            sum: n as f64,
            below: 0,
            env: 1.0,
            gain: 1.0,
            t: 0,
        })
    }

    /// The ceiling as an amplitude (1 is full scale).
    pub fn ceiling(&self) -> f64 {
        self.ceiling
    }

    /// The delay in frames, `L`.
    pub fn latency(&self) -> usize {
        self.look
    }

    /// The gain applied to the last frame (1 when not limiting), for a meter.
    pub fn gain(&self) -> f64 {
        self.gain
    }

    /// Limits the interleaved buffer `buf` in place (the output is the input of
    /// `L` frames earlier, limited).
    pub fn process(&mut self, buf: &mut [f64]) -> Result<()> {
        frames("buf", buf.len(), self.channels)?;
        let (ch, n) = (self.channels, self.look + 1);
        for frame in buf.chunks_exact_mut(ch) {
            // 1. The gain this frame needs.
            let mut peak = 0.0_f64;
            for v in frame.iter_mut() {
                if !v.is_finite() {
                    *v = 0.0;
                }
                peak = peak.max(v.abs());
            }
            let required = if peak > self.ceiling {
                self.ceiling / peak
            } else {
                1.0
            };
            // 2. The smallest required gain of the last L + 1 frames.
            let m = self.window_min(required);
            // 3. Down at once, back up with the release; exactly 1 once the
            //    release step stalls just below 1 with nothing to limit.
            let up = 1.0 - (1.0 - self.env) * self.release;
            self.env = if m == 1.0 && up == self.env {
                1.0
            } else {
                m.min(up)
            };
            // 4. The mean of the last L + 1 envelope values.
            let slot = (self.t % n as u64) as usize;
            let old = self.window[slot];
            self.below = self.below + usize::from(self.env < 1.0) - usize::from(old < 1.0);
            self.sum += self.env - old;
            self.window[slot] = self.env;
            if slot == self.look {
                // Re-add once per window, so rounding cannot build up.
                self.sum = self.window.iter().sum();
            }
            self.gain = if self.below == 0 {
                1.0
            } else {
                (self.sum / n as f64).min(1.0)
            };
            // 5. Out of the delay line, limited; in with the new frame.
            let d = (self.t % self.look as u64) as usize * ch;
            for (v, slot) in frame.iter_mut().zip(&mut self.delay[d..d + ch]) {
                let out = *slot * self.gain;
                *slot = *v;
                *v = out.clamp(-self.ceiling, self.ceiling);
            }
            self.t += 1;
        }
        Ok(())
    }

    /// Adds `g` (the gain of frame `t`) to the sliding window and returns the
    /// window's minimum. Gains that are no smaller than a newer one can never be
    /// the minimum again, so they are dropped; the front is always the minimum.
    #[inline]
    fn window_min(&mut self, g: f64) -> f64 {
        let cap = self.look + 1;
        while self.win_len > 0 && self.win_t[self.win_head] + (self.look as u64) < self.t {
            self.win_head = (self.win_head + 1) % cap;
            self.win_len -= 1;
        }
        while self.win_len > 0 {
            let back = (self.win_head + self.win_len - 1) % cap;
            if self.win_g[back] >= g {
                self.win_len -= 1;
            } else {
                break;
            }
        }
        let back = (self.win_head + self.win_len) % cap;
        (self.win_t[back], self.win_g[back]) = (self.t, g);
        self.win_len += 1;
        self.win_g[self.win_head]
    }
}

/// The look-ahead in whole frames for `lookahead_s` seconds at `sr`: the
/// limiter's latency.
pub fn limiter_latency(sr: u32, lookahead_s: f64) -> Result<usize> {
    let sr = sample_rate(sr)?;
    let s = within(
        "lookahead_s",
        lookahead_s,
        0.0,
        MAX_LOOKAHEAD_SECONDS,
        "between 0 and MAX_LOOKAHEAD_SECONDS (0.1)",
    )?;
    let look = (s * sr).round();
    require(
        look >= 1.0,
        "lookahead_s",
        s,
        "at least one frame at this sample rate",
    )?;
    Ok(look as usize)
}

/// The whole buffer `x` through a [`Limiter`], with the delay removed: the
/// result is as long as `x` and lines up with it (the limiter is fed `L` frames
/// of silence at the end, and its first `L` output frames are dropped).
pub fn limit(
    x: &[f64],
    channels: usize,
    sr: u32,
    ceiling_db: f64,
    lookahead_s: f64,
    release_s: f64,
) -> Result<Vec<f64>> {
    let mut lim = Limiter::new(sr, channels, ceiling_db, lookahead_s, release_s)?;
    frames("x", x.len(), channels)?;
    let skip = lim.latency() * channels;
    let mut y = x.to_vec();
    y.resize(x.len() + skip, 0.0);
    in_blocks(&mut y, channels, |b| lim.process(b))?;
    Ok(y.split_off(skip))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_single_peak_is_caught_and_the_delay_is_removed() {
        let mut x = vec![0.1; 200];
        x[100] = 4.0;
        let y = limit(&x, 1, 48_000, 0.0, 0.0005, 0.01).unwrap();
        assert_eq!(y.len(), x.len());
        assert!(y.iter().all(|v| v.abs() <= 1.0));
        assert!((y[100] - 1.0).abs() < 1e-12, "{}", y[100]);
        assert_eq!(y[..76], x[..76]); // untouched before the 24-frame look-ahead
        assert!(Limiter::new(48_000, 1, 1.0, 0.001, 0.05).is_err());
        for release in [0.0, -1.0, f64::NAN, MAX_RELEASE_SECONDS * 1.001, 1e300] {
            assert!(Limiter::new(48_000, 1, 0.0, 0.001, release).is_err());
        }
        assert!(Limiter::new(8000, 1, 0.0, 0.001, MAX_RELEASE_SECONDS).is_ok());
        assert!(limiter_latency(48_000, 0.00001).is_err());
        assert_eq!(limiter_latency(48_000, LOOKAHEAD_SECONDS).unwrap(), 72);
    }
}
