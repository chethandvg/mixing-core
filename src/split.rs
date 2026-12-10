// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! The three-band split and the EQ built on it.

use crate::biquad::{Biquad, C, Flush};
use crate::ramp::Ramp;
use crate::{
    Result, channel_count, finite_non_negative, frames, in_blocks, ramp_frames, require,
    same_length, sample_rate,
};

/// The crossover between the low and the mid band, in Hz.
pub const LOW_MID_HZ: f64 = 250.0;

/// The crossover between the mid and the high band, in Hz.
pub const MID_HIGH_HZ: f64 = 2500.0;

/// The quality factor of a Butterworth section, `1/√2`; two in a row make a
/// fourth-order Linkwitz–Riley crossover.
pub const BUTTERWORTH_Q: f64 = std::f64::consts::FRAC_1_SQRT_2;

/// The smallest band gain the EQ applies: a gain below it (1e-15, −300 dB) is
/// taken as 0, the same as a kill. Such a gain is far below anything audible,
/// and it would only scale the bands into subnormal numbers, which many
/// processors compute far more slowly (`mix:NO-SUBNORMALS`).
pub const MIN_BAND_GAIN: f64 = 1e-15;

/// The nine sections of one channel's split, and their state.
type State = [[f64; 2]; 9];

/// The two crossovers at one sample rate.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Crossovers {
    lp1: Biquad,
    hp1: Biquad,
    lp2: Biquad,
    hp2: Biquad,
    ap2: Biquad,
}

impl Crossovers {
    fn new(sr: u32) -> Result<Self> {
        let sr = sample_rate(sr)?;
        let (f1, f2, q) = (LOW_MID_HZ, MID_HIGH_HZ, BUTTERWORTH_Q);
        Ok(Self {
            lp1: Biquad::lowpass(sr, f1, q)?,
            hp1: Biquad::highpass(sr, f1, q)?,
            lp2: Biquad::lowpass(sr, f2, q)?,
            hp2: Biquad::highpass(sr, f2, q)?,
            ap2: Biquad::allpass(sr, f2, q)?,
        })
    }

    /// One sample split into `[low, mid, high]`:
    /// low = AP₂(LP₁²(x)), mid = LP₂²(HP₁²(x)), high = HP₂²(HP₁²(x)).
    #[inline]
    fn tick(&self, s: &mut State, x: f64) -> [f64; 3] {
        let l = self.lp1.tick(&mut s[0], x);
        let l = self.lp1.tick(&mut s[1], l);
        let low = self.ap2.tick(&mut s[2], l);
        let h = self.hp1.tick(&mut s[3], x);
        let h = self.hp1.tick(&mut s[4], h);
        let m = self.lp2.tick(&mut s[5], h);
        let mid = self.lp2.tick(&mut s[6], m);
        let hh = self.hp2.tick(&mut s[7], h);
        let high = self.hp2.tick(&mut s[8], hh);
        [low, mid, high]
    }

    /// The complex responses of the three bands at `f` Hz.
    fn response(&self, sr: f64, f: f64) -> [C; 3] {
        let r = |b: &Biquad| C::from(b.response(sr, f));
        let (lp1, hp1, lp2, hp2, ap2) = (
            r(&self.lp1),
            r(&self.hp1),
            r(&self.lp2),
            r(&self.hp2),
            r(&self.ap2),
        );
        let hp1sq = hp1.mul(hp1);
        [
            ap2.mul(lp1.mul(lp1)),
            lp2.mul(lp2).mul(hp1sq),
            hp2.mul(hp2).mul(hp1sq),
        ]
    }
}

/// The three-band split: fourth-order Linkwitz–Riley crossovers at
/// [`LOW_MID_HZ`] and [`MID_HIGH_HZ`], with the low band passed through the
/// upper crossover's allpass so that its phase matches the other two. Low +
/// mid + high is then an allpass: the bands add back to the whole sound with a
/// flat magnitude (proved in Lean for the exact transfer functions, `mix:SPLIT-FLAT`).
#[derive(Clone, Debug)]
pub struct Split {
    xo: Crossovers,
    channels: usize,
    state: Vec<State>,
    flush: Flush,
}

impl Split {
    /// A split at sample rate `sr` for interleaved buffers of `channels` channels.
    pub fn new(sr: u32, channels: usize) -> Result<Self> {
        Ok(Self {
            xo: Crossovers::new(sr)?,
            channels: channel_count(channels)?,
            state: vec![[[0.0; 2]; 9]; channels],
            flush: Flush::default(),
        })
    }

    /// The number of interleaved channels.
    pub fn channels(&self) -> usize {
        self.channels
    }

    /// Silence the filters' memory.
    pub fn reset(&mut self) {
        self.state.fill([[0.0; 2]; 9]);
        self.flush.reset();
    }

    /// Ends one frame: counts it towards the next flush of the filters' memory.
    #[inline]
    fn end_frame(&mut self) {
        self.flush.frame(self.state.as_flattened_mut());
    }

    /// The filters' memory, for the tests.
    #[cfg(test)]
    pub(crate) fn state(&self) -> &[[f64; 2]] {
        self.state.as_flattened()
    }

    /// Splits `x` into `low`, `mid` and `high`, each as long as `x`.
    pub fn process(
        &mut self,
        x: &[f64],
        low: &mut [f64],
        mid: &mut [f64],
        high: &mut [f64],
    ) -> Result<()> {
        frames("x", x.len(), self.channels)?;
        same_length("low", low.len(), x.len())?;
        same_length("mid", mid.len(), x.len())?;
        same_length("high", high.len(), x.len())?;
        let ch = self.channels;
        let bands = (low.chunks_exact_mut(ch))
            .zip(mid.chunks_exact_mut(ch))
            .zip(high.chunks_exact_mut(ch));
        for (frame, ((l, m), h)) in x.chunks_exact(ch).zip(bands) {
            let outs = l.iter_mut().zip(m.iter_mut()).zip(h.iter_mut());
            for ((&v, s), ((l, m), h)) in frame.iter().zip(&mut self.state).zip(outs) {
                [*l, *m, *h] = self.xo.tick(s, v);
            }
            self.end_frame();
        }
        Ok(())
    }
}

/// One band of the three-band split.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Band {
    /// Below 250 Hz.
    Low = 0,
    /// From 250 Hz to 2.5 kHz.
    Mid = 1,
    /// Above 2.5 kHz.
    High = 2,
}

/// A three-band EQ: the [`Split`] with a gain and a kill switch for each band.
/// Gains glide over [`RAMP_SECONDS`](crate::RAMP_SECONDS), so turning a knob or
/// hitting a kill makes no click. With every gain at 1 the output is the
/// split's sum, an allpass. A gain below [`MIN_BAND_GAIN`] works as a kill.
#[derive(Clone, Debug)]
pub struct ThreeBandEq {
    split: Split,
    gain: [f64; 3],
    kill: [bool; 3],
    ramps: [Ramp; 3],
}

impl ThreeBandEq {
    /// An EQ at sample rate `sr` for `channels` interleaved channels, every gain at 1.
    pub fn new(sr: u32, channels: usize) -> Result<Self> {
        let len = ramp_frames(sample_rate(sr)?);
        Ok(Self {
            split: Split::new(sr, channels)?,
            gain: [1.0; 3],
            kill: [false; 3],
            ramps: [Ramp::new(1.0, len); 3],
        })
    }

    /// Sends `band`'s glide towards its gain, or towards 0 if it is killed or
    /// its gain is below [`MIN_BAND_GAIN`].
    fn update(&mut self, band: Band) {
        let (b, g) = (band as usize, self.gain[band as usize]);
        let off = self.kill[b] || g < MIN_BAND_GAIN;
        self.ramps[b].set(if off { 0.0 } else { g });
    }

    /// Sets the gain of `band` as a factor (1 leaves it unchanged, 0 removes
    /// it, and so does any gain below [`MIN_BAND_GAIN`]).
    pub fn set_gain(&mut self, band: Band, gain: f64) -> Result<()> {
        self.gain[band as usize] = finite_non_negative("gain", gain)?;
        self.update(band);
        Ok(())
    }

    /// Sets the gain of `band` in decibels (0 dB leaves it unchanged; below
    /// [`MIN_BAND_GAIN`], about −300 dB, it works as a kill), converted by
    /// `audio_safety_math::db_to_amplitude`.
    pub fn set_gain_db(&mut self, band: Band, db: f64) -> Result<()> {
        self.set_gain(band, audio_safety_math::db_to_amplitude(db)?)
    }

    /// Kills `band` (removes it completely) or brings it back at its gain.
    pub fn set_kill(&mut self, band: Band, kill: bool) {
        self.kill[band as usize] = kill;
        self.update(band);
    }

    /// Ends every glide at once (for a fresh EQ, before the first block).
    pub fn snap(&mut self) {
        self.ramps.iter_mut().for_each(Ramp::snap);
    }

    /// Silence the filters' memory.
    pub fn reset(&mut self) {
        self.split.reset();
    }

    /// Equalises the interleaved buffer `buf` in place.
    pub fn process(&mut self, buf: &mut [f64]) -> Result<()> {
        let ch = self.split.channels;
        frames("buf", buf.len(), ch)?;
        for frame in buf.chunks_exact_mut(ch) {
            let g = [
                self.ramps[0].next_value(),
                self.ramps[1].next_value(),
                self.ramps[2].next_value(),
            ];
            for (v, s) in frame.iter_mut().zip(&mut self.split.state) {
                let [l, m, h] = self.split.xo.tick(s, *v);
                *v = g[0] * l + g[1] * m + g[2] * h;
            }
            self.split.end_frame();
        }
        Ok(())
    }

    /// The filters' memory, for the tests.
    #[cfg(test)]
    pub(crate) fn state(&self) -> &[[f64; 2]] {
        self.split.state()
    }
}

/// The magnitudes of the split's responses at `f` Hz (0 < f < sr/2):
/// `[|low|, |mid|, |high|, |low + mid + high|]`. The last is 1 in exact
/// arithmetic at every frequency (`mix:SPLIT-FLAT`).
pub fn split_response(sr: u32, f: f64) -> Result<[f64; 4]> {
    let xo = Crossovers::new(sr)?;
    let srf = sr as f64;
    require(
        f.is_finite() && f > 0.0 && f < srf / 2.0,
        "f",
        f,
        "greater than 0 and less than sr / 2",
    )?;
    let [l, m, h] = xo.response(srf, f);
    Ok([l.abs(), m.abs(), h.abs(), l.add(m).add(h).abs()])
}

/// The whole buffer `x` (interleaved, `channels` channels) split into
/// `[low, mid, high]`, from rest, in blocks of [`BLOCK_FRAMES`](crate::BLOCK_FRAMES).
pub fn split(x: &[f64], channels: usize, sr: u32) -> Result<[Vec<f64>; 3]> {
    let mut s = Split::new(sr, channels)?;
    frames("x", x.len(), channels)?;
    let (mut low, mut mid, mut high) = (vec![0.0; x.len()], vec![0.0; x.len()], vec![0.0; x.len()]);
    let n = crate::BLOCK_FRAMES * channels;
    for (i, block) in x.chunks(n).enumerate() {
        let r = i * n..i * n + block.len();
        s.process(
            block,
            &mut low[r.clone()],
            &mut mid[r.clone()],
            &mut high[r],
        )?;
    }
    Ok([low, mid, high])
}

/// The whole buffer `x` through a [`ThreeBandEq`] with the band gains `gains`
/// (three factors; 0 kills a band), from rest, in blocks of
/// [`BLOCK_FRAMES`](crate::BLOCK_FRAMES).
pub fn eq(x: &[f64], channels: usize, sr: u32, gains: &[f64]) -> Result<Vec<f64>> {
    require(
        gains.len() == 3,
        "gains",
        gains.len() as f64,
        "three gains (low, mid, high)",
    )?;
    let mut e = ThreeBandEq::new(sr, channels)?;
    for (band, &g) in [Band::Low, Band::Mid, Band::High].into_iter().zip(gains) {
        e.set_gain(band, g)?;
    }
    e.snap();
    let mut y = x.to_vec();
    in_blocks(&mut y, channels, |b| e.process(b))?;
    Ok(y)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bands_meet_at_minus_six_db_and_sum_flat() {
        let [l, m, _, sum] = split_response(48_000, LOW_MID_HZ).unwrap();
        assert!((l - 0.5).abs() < 1e-3 && (m - 0.5).abs() < 2e-2, "{l} {m}");
        assert!((sum - 1.0).abs() < 1e-12);
        assert!(split_response(48_000, 24_000.0).is_err());
        assert!(eq(&[0.0; 4], 1, 48_000, &[1.0, 1.0]).is_err());
        let mut s = Split::new(48_000, 2).unwrap();
        let (mut a, mut b, mut c) = ([0.0; 4], [0.0; 4], [0.0; 3]);
        assert!(s.process(&[0.0; 4], &mut a, &mut b, &mut c).is_err());
    }

    /// A gain below MIN_BAND_GAIN gives the killed band's output bit for bit;
    /// a gain at MIN_BAND_GAIN is applied.
    #[test]
    fn a_gain_below_the_floor_is_a_kill() {
        let mut rng = signal_core::SplitMix64::new(3);
        let x: Vec<f64> = (0..2 * 1000).map(|_| rng.uniform(-1.0, 1.0)).collect();
        let run = |set: &dyn Fn(&mut ThreeBandEq)| {
            let mut e = ThreeBandEq::new(48_000, 2).unwrap();
            set(&mut e);
            e.snap();
            let mut y = x.clone();
            e.process(&mut y).unwrap();
            y
        };
        let killed = run(&|e| e.set_kill(Band::Mid, true));
        let bits = |y: &[f64]| y.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        for g in [0.0, 1e-300, 1e-16, MIN_BAND_GAIN * (1.0 - f64::EPSILON)] {
            assert_eq!(
                bits(&run(&|e| e.set_gain(Band::Mid, g).unwrap())),
                bits(&killed),
                "{g}"
            );
        }
        for db in [-6000.0, -301.0] {
            let y = run(&|e| e.set_gain_db(Band::Mid, db).unwrap());
            assert_eq!(bits(&y), bits(&killed), "{db} dB");
        }
        assert_ne!(
            bits(&run(&|e| e.set_gain(Band::Mid, MIN_BAND_GAIN).unwrap())),
            bits(&killed)
        );
    }
}
