// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! Crossfader laws.

use crate::ramp::Ramp;
use crate::{
    Result, channel_count, frames, ramp_frames, same_length, sample_rate, unknown_name, within,
};
use std::f64::consts::FRAC_PI_2;

/// The cut width of the sharp law: deck B reaches full level `1/16` of the way
/// from the A end (and A likewise from the B end). A power of two, so the
/// gains at the ends of the cut are exact.
pub const SHARP_CUT_WIDTH: f64 = 0.0625;

/// The shape of the crossfader.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Curve {
    /// Constant power: `a = sin(π/2·(1 − x))`, `b = sin(π/2·x)`, so `a² + b² = 1`;
    /// each deck is at −3.01 dB in the middle.
    Smooth,
    /// Cut: `a = min(1, (1 − x)/w)`, `b = min(1, x/w)` with `w = SHARP_CUT_WIDTH`;
    /// both decks at full level except near the ends.
    Sharp,
}

impl Curve {
    /// The curve called `name`: `"smooth"` or `"sharp"`.
    pub fn from_name(name: &str) -> Result<Self> {
        match name {
            "smooth" => Ok(Self::Smooth),
            "sharp" => Ok(Self::Sharp),
            _ => Err(unknown_name("curve", "\"smooth\" or \"sharp\"")),
        }
    }
}

/// The gains `[a, b]` of decks A and B at fader position `x` (0 = only A,
/// 1 = only B). Both ends are exact: `[1, 0]` at 0 and `[0, 1]` at 1.
pub fn crossfade_gains(x: f64, curve: Curve) -> Result<[f64; 2]> {
    let x = within("x", x, 0.0, 1.0, "between 0 and 1")?;
    Ok(gains(x, curve))
}

#[inline]
fn gains(x: f64, curve: Curve) -> [f64; 2] {
    match curve {
        Curve::Smooth => [(FRAC_PI_2 * (1.0 - x)).sin(), (FRAC_PI_2 * x).sin()],
        Curve::Sharp => [
            ((1.0 - x) / SHARP_CUT_WIDTH).min(1.0),
            (x / SHARP_CUT_WIDTH).min(1.0),
        ],
    }
}

/// A crossfader mixing two interleaved inputs into one output. Its two gains
/// glide over [`RAMP_SECONDS`](crate::RAMP_SECONDS) to the values of
/// [`crossfade_gains`], so a fast move or a change of curve makes no click.
#[derive(Clone, Debug)]
pub struct Crossfader {
    channels: usize,
    position: f64,
    curve: Curve,
    ramps: [Ramp; 2],
}

impl Crossfader {
    /// A crossfader at sample rate `sr` for `channels` channels, in the middle,
    /// with the smooth curve.
    pub fn new(sr: u32, channels: usize) -> Result<Self> {
        let len = ramp_frames(sample_rate(sr)?);
        let [a, b] = gains(0.5, Curve::Smooth);
        Ok(Self {
            channels: channel_count(channels)?,
            position: 0.5,
            curve: Curve::Smooth,
            ramps: [Ramp::new(a, len), Ramp::new(b, len)],
        })
    }

    fn update(&mut self) {
        let [a, b] = gains(self.position, self.curve);
        self.ramps[0].set(a);
        self.ramps[1].set(b);
    }

    /// Moves the fader to `x` (0 = only A, 1 = only B).
    pub fn set_position(&mut self, x: f64) -> Result<()> {
        self.position = within("x", x, 0.0, 1.0, "between 0 and 1")?;
        self.update();
        Ok(())
    }

    /// Chooses the curve.
    pub fn set_curve(&mut self, curve: Curve) {
        self.curve = curve;
        self.update();
    }

    /// Ends both glides at once (for a fresh crossfader, before the first block).
    pub fn snap(&mut self) {
        self.ramps.iter_mut().for_each(Ramp::snap);
    }

    /// `out = a·A + b·B`, frame by frame; all three buffers are interleaved and
    /// equally long.
    pub fn process(&mut self, a: &[f64], b: &[f64], out: &mut [f64]) -> Result<()> {
        frames("a", a.len(), self.channels)?;
        same_length("b", b.len(), a.len())?;
        same_length("out", out.len(), a.len())?;
        let ch = self.channels;
        for ((fa, fb), fo) in a
            .chunks_exact(ch)
            .zip(b.chunks_exact(ch))
            .zip(out.chunks_exact_mut(ch))
        {
            let (ga, gb) = (self.ramps[0].next_value(), self.ramps[1].next_value());
            for ((&va, &vb), vo) in fa.iter().zip(fb).zip(fo) {
                *vo = ga * va + gb * vb;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ends_are_exact_and_names_parse() {
        for c in [Curve::Smooth, Curve::Sharp] {
            assert_eq!(crossfade_gains(0.0, c).unwrap(), [1.0, 0.0]);
            assert_eq!(crossfade_gains(1.0, c).unwrap(), [0.0, 1.0]);
        }
        assert_eq!(crossfade_gains(0.5, Curve::Sharp).unwrap(), [1.0, 1.0]);
        assert_eq!(
            crossfade_gains(SHARP_CUT_WIDTH / 2.0, Curve::Sharp).unwrap(),
            [1.0, 0.5]
        );
        assert_eq!(Curve::from_name("sharp").unwrap(), Curve::Sharp);
        assert!(Curve::from_name("linear").is_err());
        assert!(crossfade_gains(1.5, Curve::Smooth).is_err());
        let mut x = Crossfader::new(48_000, 2).unwrap();
        assert!(x.process(&[0.0; 4], &[0.0; 2], &mut [0.0; 4]).is_err());
    }
}
