// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! The DJ filter: one control, low-pass to one side, high-pass to the other.

use crate::biquad::Flush;
use crate::ramp::Ramp;
use crate::{Result, channel_count, frames, in_blocks, ramp_frames, sample_rate, within};
use std::f64::consts::PI;

/// The lowest cutoff of the sweep, in Hz (the low-pass at −1, the high-pass near 0).
pub const FILTER_LOW_HZ: f64 = 20.0;

/// The highest cutoff of the sweep, in Hz (the low-pass near 0, the high-pass at
/// +1), unless [`FILTER_MAX_FRACTION`] of the sample rate is lower.
pub const FILTER_HIGH_HZ: f64 = 20_000.0;

/// The cutoff never goes above this fraction of the sample rate.
pub const FILTER_MAX_FRACTION: f64 = 0.45;

/// Over `|control| ≤ FILTER_BLEND` the filtered sound is blended in from the dry
/// sound, so that leaving the middle position makes no click.
pub const FILTER_BLEND: f64 = 0.05;

/// The quality factor at full Edge (resonance); Edge 0 is `1/√2`, no peak.
pub const EDGE_MAX_Q: f64 = 4.0;

const CONTROL: &str = "between -1 and 1";
const EDGE: &str = "between 0 and 1";

/// The cutoff in Hz at control `k` (−1 … 1) and sample rate `sr`: for `k ≤ 0`
/// the low-pass, sweeping down from the top to [`FILTER_LOW_HZ`] as `k` goes to
/// −1; for `k > 0` the high-pass, sweeping up from [`FILTER_LOW_HZ`] to the top
/// as `k` goes to +1. Both sweeps are even in pitch (exponential in Hz).
pub fn filter_cutoff(k: f64, sr: u32) -> Result<f64> {
    let k = within("k", k, -1.0, 1.0, CONTROL)?;
    let top = FILTER_HIGH_HZ.min(FILTER_MAX_FRACTION * sample_rate(sr)?);
    Ok(if k <= 0.0 {
        top * (FILTER_LOW_HZ / top).powf(-k)
    } else {
        FILTER_LOW_HZ * (top / FILTER_LOW_HZ).powf(k)
    })
}

/// The quality factor at Edge `edge` (0 … 1): `1/√2 · (EDGE_MAX_Q·√2)^edge`.
pub fn filter_q(edge: f64) -> Result<f64> {
    let e = within("edge", edge, 0.0, 1.0, EDGE)?;
    let q0 = std::f64::consts::FRAC_1_SQRT_2;
    Ok(q0 * (EDGE_MAX_Q / q0).powf(e))
}

/// The share of filtered sound at control `k`: `min(1, |k| / FILTER_BLEND)`;
/// exactly 0 in the middle, where the sound passes unchanged.
pub fn filter_mix(k: f64) -> Result<f64> {
    let k = within("k", k, -1.0, 1.0, CONTROL)?;
    Ok((k.abs() / FILTER_BLEND).min(1.0))
}

/// The coefficients of the state-variable filter at one setting.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Setting {
    a1: f64,
    a2: f64,
    a3: f64,
    damping: f64,
    mix: f64,
    high: bool,
}

impl Setting {
    /// The setting for control `k` and Edge `edge`.
    fn new(k: f64, edge: f64, sr: u32) -> Self {
        // Both come from ramps between checked values; the clamp removes a
        // glide's last rounding, so the fallbacks below are never used.
        let (k, edge) = (k.clamp(-1.0, 1.0), edge.clamp(0.0, 1.0));
        let f = filter_cutoff(k, sr).unwrap_or(FILTER_LOW_HZ);
        let q = filter_q(edge).unwrap_or(std::f64::consts::FRAC_1_SQRT_2);
        let g = (PI * f / sr as f64).tan();
        let damping = 1.0 / q;
        let a1 = 1.0 / (1.0 + g * (g + damping));
        Self {
            a1,
            a2: g * a1,
            a3: g * g * a1,
            damping,
            mix: filter_mix(k).unwrap_or(1.0),
            high: k > 0.0,
        }
    }
}

/// The DJ filter. One control `k` from −1 to +1: below 0 a low-pass, above 0 a
/// high-pass, each sweeping by [`filter_cutoff`]; at exactly 0 the sound passes
/// unchanged, sample for sample. Near 0 the filtered sound is blended in
/// ([`filter_mix`]). Edge (0 … 1) raises the resonance ([`filter_q`]).
///
/// The filter is the trapezoidal (zero-delay feedback) state-variable filter,
/// which stays well behaved while its cutoff moves every sample; at a fixed
/// setting its low- and high-pass equal the bilinear-transform sections of
/// [`Biquad`](crate::Biquad) with the same cutoff and `Q` (checked by the
/// golden vectors against `scipy.signal.lfilter`). Its state runs all the time,
/// also in the middle, so moving the control never starts it cold.
#[derive(Clone, Debug)]
pub struct DjFilter {
    sr: u32,
    channels: usize,
    control: Ramp,
    edge: Ramp,
    setting: Setting,
    state: Vec<[f64; 2]>,
    flush: Flush,
}

impl DjFilter {
    /// A filter at sample rate `sr` for `channels` interleaved channels, in the
    /// middle (passing the sound unchanged) with Edge 0.
    pub fn new(sr: u32, channels: usize) -> Result<Self> {
        let len = ramp_frames(sample_rate(sr)?);
        Ok(Self {
            sr,
            channels: channel_count(channels)?,
            control: Ramp::new(0.0, len),
            edge: Ramp::new(0.0, len),
            setting: Setting::new(0.0, 0.0, sr),
            state: vec![[0.0; 2]; channels],
            flush: Flush::default(),
        })
    }

    /// Moves the control to `k` (−1 … 1); it glides there.
    pub fn set_control(&mut self, k: f64) -> Result<()> {
        self.control.set(within("k", k, -1.0, 1.0, CONTROL)?);
        Ok(())
    }

    /// Sets Edge (resonance, 0 … 1); it glides there.
    pub fn set_edge(&mut self, edge: f64) -> Result<()> {
        self.edge.set(within("edge", edge, 0.0, 1.0, EDGE)?);
        Ok(())
    }

    /// Ends every glide at once (for a fresh filter, before the first block).
    pub fn snap(&mut self) {
        self.control.snap();
        self.edge.snap();
        self.setting = Setting::new(self.control.target(), self.edge.target(), self.sr);
    }

    /// Silence the filter's memory.
    pub fn reset(&mut self) {
        self.state.fill([0.0; 2]);
        self.flush.reset();
    }

    /// The filter's memory, for the tests.
    #[cfg(test)]
    pub(crate) fn state(&self) -> &[[f64; 2]] {
        &self.state
    }

    /// Filters the interleaved buffer `buf` in place.
    pub fn process(&mut self, buf: &mut [f64]) -> Result<()> {
        frames("buf", buf.len(), self.channels)?;
        for frame in buf.chunks_exact_mut(self.channels) {
            if !(self.control.steady() && self.edge.steady()) {
                let (k, e) = (self.control.next_value(), self.edge.next_value());
                self.setting = Setting::new(k, e, self.sr);
            }
            let s = self.setting;
            for (v, st) in frame.iter_mut().zip(&mut self.state) {
                let x = *v;
                // One step of the trapezoidal state-variable filter.
                let v3 = x - st[1];
                let v1 = s.a1 * st[0] + s.a2 * v3;
                let v2 = st[1] + s.a2 * st[0] + s.a3 * v3;
                st[0] = 2.0 * v1 - st[0];
                st[1] = 2.0 * v2 - st[1];
                let wet = if s.high { x - s.damping * v1 - v2 } else { v2 };
                if s.mix != 0.0 {
                    *v = (1.0 - s.mix) * x + s.mix * wet;
                }
            }
            self.flush.frame(&mut self.state);
        }
        Ok(())
    }
}

/// The whole buffer `x` through a [`DjFilter`] held at control `k` and Edge
/// `edge`, from rest, in blocks of [`BLOCK_FRAMES`](crate::BLOCK_FRAMES).
pub fn dj_filter(x: &[f64], channels: usize, sr: u32, k: f64, edge: f64) -> Result<Vec<f64>> {
    let mut f = DjFilter::new(sr, channels)?;
    f.set_control(k)?;
    f.set_edge(edge)?;
    f.snap();
    let mut y = x.to_vec();
    in_blocks(&mut y, channels, |b| f.process(b))?;
    Ok(y)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_control_maps_as_documented() {
        assert_eq!(filter_cutoff(-1.0, 48_000).unwrap(), FILTER_LOW_HZ);
        assert!((filter_cutoff(1.0, 48_000).unwrap() - FILTER_HIGH_HZ).abs() < 1e-9);
        assert_eq!(filter_cutoff(0.0, 48_000).unwrap(), FILTER_HIGH_HZ);
        assert!((filter_cutoff(1.0, 8000).unwrap() - 3600.0).abs() < 1e-9);
        assert_eq!(filter_mix(0.0).unwrap(), 0.0);
        assert_eq!(filter_mix(-0.5).unwrap(), 1.0);
        assert!((filter_q(1.0).unwrap() - EDGE_MAX_Q).abs() < 1e-12);
        assert!(filter_cutoff(1.5, 48_000).is_err() && filter_q(f64::NAN).is_err());
        let mut f = DjFilter::new(48_000, 1).unwrap();
        assert!(f.set_control(-1.01).is_err() && f.process(&mut []).is_ok());
    }
}
