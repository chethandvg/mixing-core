// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! Speed change: a held track played at any rate, with exact position accounting.

use crate::{Result, channel_count, frames, require, unknown_name};

/// The largest play position accepted, in frames (2⁴⁸, over 186 years at 48 kHz),
/// so that a position keeps a fraction to better than 2⁻⁴ frames even far out.
pub const MAX_POSITION: f64 = 281_474_976_710_656.0;

/// How the player reads between two samples of the track.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Interpolation {
    /// Straight line between the two neighbouring samples.
    Linear,
    /// 4-point cubic Hermite with Catmull–Rom tangents (the slope at a sample is
    /// half the difference of its two neighbours); it passes through every
    /// sample and reproduces straight lines and parabolas exactly.
    Cubic,
}

impl Interpolation {
    /// The interpolation called `name`: `"linear"` or `"cubic"`.
    pub fn from_name(name: &str) -> Result<Self> {
        match name {
            "linear" => Ok(Self::Linear),
            "cubic" => Ok(Self::Cubic),
            _ => Err(unknown_name("interpolation", "\"linear\" or \"cubic\"")),
        }
    }
}

/// A sample type a track can be held in. 16-bit samples are scaled by 1/32768,
/// so that a track held in half the memory plays the same as its `f32` form.
pub trait Sample: Copy {
    /// The sample as an `f64` (full scale ±1).
    fn to_f64(self) -> f64;
}

impl Sample for f64 {
    #[inline]
    fn to_f64(self) -> f64 {
        self
    }
}

impl Sample for f32 {
    #[inline]
    fn to_f64(self) -> f64 {
        f64::from(self)
    }
}

impl Sample for i16 {
    #[inline]
    fn to_f64(self) -> f64 {
        f64::from(self) * (1.0 / 32768.0)
    }
}

fn position_arg(name: &'static str, p: f64) -> Result<f64> {
    require(
        p.is_finite() && p.abs() <= MAX_POSITION,
        name,
        p,
        "finite and at most MAX_POSITION (2^48) frames from 0",
    )
    .map(|()| p)
}

fn rate_arg(rate: f64) -> Result<f64> {
    require(
        rate.is_finite() && rate.abs() <= 1e6,
        "rate",
        rate,
        "finite and at most 1e6 in size",
    )
    .map(|()| rate)
}

/// `t` as a whole part and a fraction in `[0, 1)`; both exact.
#[inline]
fn whole_and_fraction(t: f64) -> (i64, f64) {
    let w = t.floor();
    (w as i64, t - w)
}

/// A play position in frames that moves by `rate` frames per output frame.
///
/// The position is kept as an anchor (a whole number of frames and a fraction)
/// plus the count `n` of output frames since the rate was last set, and is
/// worked out as `anchor + n·rate` each time; it is never summed step by step,
/// so rounding cannot build up. After `n` frames at one rate the position has
/// moved by `n·rate` to within `2⁻⁵²·(|n·rate| + 1)` frames, and over several
/// rates by the sum of those (`mix:SPEED-POSITION`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Playhead {
    whole: i64,
    frac: f64,
    rate: f64,
    n: u64,
}

impl Playhead {
    /// A playhead at `position` frames, rate 1.
    pub fn new(position: f64) -> Result<Self> {
        let (whole, frac) = whole_and_fraction(position_arg("position", position)?);
        Ok(Self {
            whole,
            frac,
            rate: 1.0,
            n: 0,
        })
    }

    /// The rate in frames per output frame (1 normal, 1.08 eight per cent
    /// faster, negative backwards, 0 stopped).
    pub fn rate(&self) -> f64 {
        self.rate
    }

    /// Sets the rate from the current position on.
    pub fn set_rate(&mut self, rate: f64) -> Result<()> {
        let rate = rate_arg(rate)?;
        (self.whole, self.frac) = self.position();
        (self.rate, self.n) = (rate, 0);
        Ok(())
    }

    /// Jumps to `position` frames, keeping the rate.
    pub fn seek(&mut self, position: f64) -> Result<()> {
        let rate = self.rate;
        *self = Self::new(position)?;
        self.rate = rate;
        Ok(())
    }

    /// The current position: whole frames and the fraction in `[0, 1)`.
    /// (Positions far beyond any track saturate instead of overflowing.)
    #[inline]
    pub fn position(&self) -> (i64, f64) {
        let (w, f) = whole_and_fraction(self.frac + self.n as f64 * self.rate);
        (self.whole.saturating_add(w), f)
    }

    /// Moves on by `frames` output frames without reading anything.
    pub fn advance(&mut self, frames: u64) {
        self.n = self.n.saturating_add(frames);
    }
}

/// Plays a held track at any rate, reading between samples with an
/// [`Interpolation`]. Positions before the start or after the end of the track
/// read as silence.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Player {
    /// Where the player is and how fast it moves.
    pub head: Playhead,
    interpolation: Interpolation,
    channels: usize,
}

impl Player {
    /// A player for interleaved tracks of `channels` channels, at frame 0, rate 1.
    pub fn new(channels: usize, interpolation: Interpolation) -> Result<Self> {
        Ok(Self {
            head: Playhead::new(0.0)?,
            interpolation,
            channels: channel_count(channels)?,
        })
    }

    /// Fills the interleaved buffer `out` with the track read from the current
    /// position on, moving the position by the rate for each frame.
    pub fn render<S: Sample>(&mut self, track: &[S], out: &mut [f64]) -> Result<()> {
        self.render_offset(track, 0, out)
    }

    /// [`render`](Self::render) from a piece of a longer track: `piece` holds
    /// the frames from frame `first` of the whole track on, and the play
    /// position counts frames of the whole track. Frames outside the piece read
    /// as silence. An engine that keeps its track in pieces copies the frames a
    /// block needs into `piece` and keeps one Playhead for the whole track, so
    /// the sound is the same bit for bit however the stream is cut into blocks
    /// (`mix:PLAYER-OFFSET`).
    pub fn render_offset<S: Sample>(
        &mut self,
        piece: &[S],
        first: i64,
        out: &mut [f64],
    ) -> Result<()> {
        let ch = self.channels;
        let len = frames("piece", piece.len(), ch)? as i64;
        frames("out", out.len(), ch)?;
        let at = |i: i64, c: usize| -> f64 {
            let k = i.saturating_sub(first);
            if (0..len).contains(&k) {
                piece[k as usize * ch + c].to_f64()
            } else {
                0.0
            }
        };
        for frame in out.chunks_exact_mut(ch) {
            let (i, f) = self.head.position();
            for (c, v) in frame.iter_mut().enumerate() {
                *v = match self.interpolation {
                    Interpolation::Linear => {
                        let (y0, y1) = (at(i, c), at(i.saturating_add(1), c));
                        y0 + f * (y1 - y0)
                    }
                    Interpolation::Cubic => {
                        let (ym1, y0, y1, y2) = (
                            at(i.saturating_sub(1), c),
                            at(i, c),
                            at(i.saturating_add(1), c),
                            at(i.saturating_add(2), c),
                        );
                        let c1 = 0.5 * (y1 - ym1);
                        let c2 = ym1 - 2.5 * y0 + 2.0 * y1 - 0.5 * y2;
                        let c3 = 0.5 * (y2 - ym1) + 1.5 * (y0 - y1);
                        ((c3 * f + c2) * f + c1) * f + y0
                    }
                };
            }
            self.head.advance(1);
        }
        Ok(())
    }
}

/// `frames` frames of `track` (interleaved, `channels` channels) played from
/// `start` at `rate` with `interpolation` (`"linear"` or `"cubic"`).
pub fn play(
    track: &[f64],
    channels: usize,
    start: f64,
    rate: f64,
    frames: usize,
    interpolation: &str,
) -> Result<Vec<f64>> {
    let mut p = Player::new(channels, Interpolation::from_name(interpolation)?)?;
    p.head = Playhead::new(start)?;
    p.head.set_rate(rate)?;
    let mut out = vec![0.0; frames * channels];
    p.render(track, &mut out)?;
    Ok(out)
}

/// The position after playing from `start` at `rates[i]` for `frames[i]` output
/// frames in turn: `(whole frames, fraction in [0, 1))`.
pub fn position_after(start: f64, rates: &[f64], frames: &[u64]) -> Result<(i64, f64)> {
    require(
        rates.len() == frames.len(),
        "frames",
        frames.len() as f64,
        "as long as rates",
    )?;
    let mut head = Playhead::new(start)?;
    for (&r, &n) in rates.iter().zip(frames) {
        head.set_rate(r)?;
        head.advance(n);
    }
    let end = head.position();
    position_arg("result", end.0 as f64)?;
    Ok(end)
}

/// The pitch change of playing at `rate`, in cents: `1200·log₂|rate|`, by
/// `pitch_math::cents` (a negative rate plays backwards at the pitch of `|rate|`).
/// 8 % faster is +133.24 cents, 8 % slower −144.35 cents.
pub fn rate_to_cents(rate: f64) -> Result<f64> {
    require(
        rate.is_finite() && rate != 0.0,
        "rate",
        rate,
        "finite and not 0",
    )?;
    Ok(pitch_math::cents(1.0, rate.abs())?)
}

/// The rate that plays a track of `track_bpm` at `target_bpm`, by rhythm-units:
/// `speedup_for(hz_from_bpm(track_bpm), hz_from_bpm(target_bpm))`.
pub fn rate_for_bpm(track_bpm: f64, target_bpm: f64) -> Result<f64> {
    use rhythm_units::{hz_from_bpm, speedup_for};
    Ok(speedup_for(
        hz_from_bpm(track_bpm)?,
        hz_from_bpm(target_bpm)?,
    )?)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rate_one_from_a_whole_frame_copies_the_track() {
        let track: Vec<f64> = (0..50).map(|i| ((i * 7) % 11) as f64 - 5.0).collect();
        for interp in ["linear", "cubic"] {
            assert_eq!(play(&track, 1, 0.0, 1.0, 50, interp).unwrap(), track);
            let back = play(&track, 1, 49.0, -1.0, 50, interp).unwrap();
            assert!(back.iter().rev().eq(track.iter()));
        }
        let y16 = Player::new(1, Interpolation::Cubic).and_then(|mut p| {
            let mut out = [0.0; 2];
            p.render(&[16384_i16, -32768], &mut out).map(|()| out)
        });
        assert_eq!(y16.unwrap(), [0.5, -1.0]);
        assert!(Interpolation::from_name("sinc").is_err());
        assert!(position_after(0.0, &[1.0], &[]).is_err());
        assert!(rate_to_cents(0.0).is_err());
        assert!((rate_to_cents(1.08).unwrap() - 133.237_6).abs() < 1e-3);
        assert!((rate_for_bpm(120.0, 126.0).unwrap() - 1.05).abs() < 1e-15);
    }

    #[test]
    fn a_track_read_in_pieces_plays_the_same_bit_for_bit() {
        // mix:PLAYER-OFFSET: one Playhead for the whole track, the frames each
        // block needs copied into a piece, blocks of random sizes and random
        // rate changes: the same samples as one render of the whole track.
        let mut rng = signal_core::SplitMix64::new(5);
        let track: Vec<f64> = (0..2 * 4000).map(|_| rng.uniform(-1.0, 1.0)).collect();
        for interp in [Interpolation::Cubic, Interpolation::Linear] {
            let mut whole = Player::new(2, interp).unwrap();
            let mut cut = whole;
            whole.head = Playhead::new(17.25).unwrap();
            cut.head = whole.head;
            let (mut a, mut b) = (vec![0.0; 2 * 3000], vec![0.0; 2 * 3000]);
            let mut piece = vec![0.0; 2 * 400];
            let mut done = 0;
            while done < 3000 {
                let n = ((rng.next_u64() % 97) as usize + 1).min(3000 - done);
                if rng.next_u64() % 3 == 0 {
                    let r = rng.uniform(-1.3, 1.3);
                    whole.head.set_rate(r).unwrap();
                    cut.head.set_rate(r).unwrap();
                }
                whole
                    .render(&track, &mut a[2 * done..2 * (done + n)])
                    .unwrap();
                let (w, _) = cut.head.position();
                let first = w - 140;
                for (f, v) in piece.chunks_exact_mut(2).enumerate() {
                    let k = first + f as i64;
                    let inside = (0..4000).contains(&k);
                    v[0] = if inside { track[2 * k as usize] } else { 0.0 };
                    v[1] = if inside {
                        track[2 * k as usize + 1]
                    } else {
                        0.0
                    };
                }
                cut.render_offset(&piece, first, &mut b[2 * done..2 * (done + n)])
                    .unwrap();
                done += n;
            }
            assert!(a.iter().zip(&b).all(|(u, v)| u.to_bits() == v.to_bits()));
            assert!(a.iter().any(|v| *v != 0.0));
        }
        let mut p = Player::new(2, Interpolation::Cubic).unwrap();
        assert!(p.render_offset(&[0.0; 3], 0, &mut [0.0; 2]).is_err());
    }

    #[test]
    fn positions_far_beyond_any_track_read_silence_without_panicking() {
        for rate in [1e6, -1e6] {
            let mut p = Player::new(1, Interpolation::Cubic).unwrap();
            p.head.set_rate(rate).unwrap();
            p.head.advance(u64::MAX - 1);
            let mut out = [1.0; 4];
            p.render(&[0.5; 8], &mut out).unwrap();
            assert_eq!(out, [0.0; 4]);
        }
    }
}
