// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! # Mixing core
//!
//! The maths of a DJ mixer: three-band split, EQ, filter, crossfade, limiter and speed change, proved or tested.
//!
//! Part of [Frequencies of Life](https://chethandvg.github.io/frequencies-of-life/). Each public function corresponds to
//! claims in `claims.yaml`; the README lists what is proved and how.
//!
//! * **Three-band split** ([`Split`]): fourth-order Linkwitz–Riley crossovers at
//!   [`LOW_MID_HZ`] (250 Hz) and [`MID_HIGH_HZ`] (2.5 kHz); low + mid + high is an
//!   allpass, so the three bands add back to the whole sound at a flat level
//!   ([`split_response`]).
//! * **EQ** ([`ThreeBandEq`]): a gain and a kill for each band of that split.
//! * **DJ filter** ([`DjFilter`]): one control from −1 (low-pass) through 0
//!   (the sound passes exactly unchanged) to +1 (high-pass), with an Edge
//!   (resonance) control.
//! * **Crossfader** ([`crossfade_gains`], [`Crossfader`]): the smooth law keeps
//!   the power constant (a² + b² = 1), the sharp law cuts.
//! * **Limiter** ([`Limiter`]): brickwall, with look-ahead; no output sample is
//!   ever larger than the ceiling.
//! * **Speed change** ([`Player`], [`Playhead`]): a held track played at any rate,
//!   forwards or backwards, with 4-point cubic Hermite (Catmull–Rom) or linear
//!   interpolation and exact position accounting; [`rate_to_cents`] and
//!   [`rate_for_bpm`] give the pitch and tempo of a rate.
//! * **Keeping the key** ([`KeyLock`], [`key_lock`]): a held track from half to
//!   double speed with its pitch kept, in real time, with onset handling for
//!   sharp beats; [`key_lock_timing`] gives its delays.
//! * **Effects** ([`FxUnit`], [`Echo`], [`Reverb`], [`Flanger`]): echo,
//!   reverb and flanger with their times in beats of the desk's tempo; the
//!   echo's delay is the beat fraction in whole frames ([`echo_delay`]), every
//!   feedback is below 1, and an effect that is out and at rest passes the
//!   sound bit for bit.
//! * **Control glide** ([`Ramp`], [`ramp_frames`]): the straight glide over
//!   [`RAMP_SECONDS`] that every processor uses, for an engine's own controls.
//!
//! **Real-time safe.** Every processor is set up by its `new` (which allocates
//! all its state) and then works in place on interleaved buffers through
//! `process` or `render`, which never allocate, never lock and never panic on
//! bad input (they return a [`MixError`]). The audio engine calls them with
//! blocks of [`BLOCK_FRAMES`] frames, but any whole number of frames works, and
//! the output does not depend on how the stream is cut into blocks: control
//! changes glide over a fixed time ([`RAMP_SECONDS`]), not over a block. When
//! the input falls silent, every filter comes to rest at exactly 0 instead of
//! decaying through slow subnormal numbers ([`FLUSH_BELOW`]).
//!
//! ```
//! use mixing_core::{BLOCK_FRAMES, Band, Curve, Limiter, ThreeBandEq, crossfade_gains};
//!
//! // Stereo EQ at 48 kHz with the low band killed.
//! let mut eq = ThreeBandEq::new(48_000, 2)?;
//! eq.set_kill(Band::Low, true);
//! let mut block = vec![0.25; 2 * BLOCK_FRAMES];
//! eq.process(&mut block)?;
//!
//! // A limiter at -1 dBFS with 1.5 ms of look-ahead never lets a sample past its ceiling.
//! let mut limiter = Limiter::new(48_000, 2, -1.0, 0.0015, 0.05)?;
//! let mut loud = vec![3.0; 2 * BLOCK_FRAMES];
//! limiter.process(&mut loud)?;
//! assert!(loud.iter().all(|v| v.abs() <= limiter.ceiling()));
//!
//! // The smooth crossfader keeps the power constant.
//! let [a, b] = crossfade_gains(0.3, Curve::Smooth)?;
//! assert!((a * a + b * b - 1.0).abs() < 1e-15);
//! # Ok::<(), mixing_core::MixError>(())
//! ```

use std::fmt;

mod biquad;
mod crossfade;
mod filter;
mod fx;
mod keylock;
mod limiter;
mod ramp;
mod speed;
mod split;

pub use biquad::{
    Biquad, FLUSH_BELOW, allpass_coefficients, highpass_coefficients, lowpass_coefficients,
};
pub use crossfade::{Crossfader, Curve, SHARP_CUT_WIDTH, crossfade_gains};
pub use filter::{
    DjFilter, EDGE_MAX_Q, FILTER_BLEND, FILTER_HIGH_HZ, FILTER_LOW_HZ, FILTER_MAX_FRACTION,
    dj_filter, filter_cutoff, filter_mix, filter_q,
};
pub use fx::{
    ECHO_FEEDBACK, Echo, Effect, FLANGER_FEEDBACK, FLANGER_MAX_SECONDS, FLANGER_MIN_SECONDS,
    FLANGER_SWEEP_PER_BEAT, FX_MAX_BEATS, FX_MAX_BPM, FX_MAX_SR, FX_MIN_BEATS, FX_MIN_BPM,
    FX_TIMES, Flanger, FxUnit, MAX_FEEDBACK, REVERB_DAMP_HZ, REVERB_MAX_SECONDS,
    REVERB_MIN_SECONDS, REVERB_TAIL_PER_BEAT, Reverb, beat_frames, echo, echo_delay, echo_repeats,
    exp2, flanger, fx_unit, reverb,
};
pub use keylock::{
    KEYLOCK_MAX_RATE, KEYLOCK_MAX_SR, KEYLOCK_MIN_RATE, KeyLock, KeyLockTiming, key_lock,
    key_lock_timing,
};
pub use limiter::{
    LOOKAHEAD_SECONDS, Limiter, MAX_LOOKAHEAD_SECONDS, MAX_RELEASE_SECONDS, RELEASE_SECONDS, limit,
    limiter_latency,
};
pub use ramp::{Ramp, ramp_frames};
pub use speed::{
    Interpolation, MAX_POSITION, Player, Playhead, Sample, play, position_after, rate_for_bpm,
    rate_to_cents,
};
pub use split::{
    BUTTERWORTH_Q, Band, LOW_MID_HZ, MID_HIGH_HZ, MIN_BAND_GAIN, Split, ThreeBandEq, eq, split,
    split_response,
};

/// The block size of the audio engine, in frames (one Web Audio render quantum):
/// 2.67 ms at 48 kHz, 2.90 ms at 44.1 kHz.
pub const BLOCK_FRAMES: usize = 128;

/// The lowest sample rate the processors accept: the 2.5 kHz crossover needs a
/// Nyquist frequency well above it.
pub const MIN_SR: u32 = 8000;

/// The most channels a processor accepts.
pub const MAX_CHANNELS: usize = 32;

/// How long a control change (a gain, a fader, the filter) takes to glide to its
/// new value, in seconds, so that a jump of the control makes no click.
pub const RAMP_SECONDS: f64 = 0.005;

/// An argument (or a buffer) outside the range the function accepts.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MixError {
    name: &'static str,
    value: Option<f64>,
    requirement: &'static str,
}

impl MixError {
    /// The parameter that was out of range.
    pub fn name(&self) -> &'static str {
        self.name
    }

    /// The offending value (for a length, the number as an `f64`); `None` for a
    /// choice by name, such as an unknown curve.
    pub fn value(&self) -> Option<f64> {
        self.value
    }
}

impl fmt::Display for MixError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} must be {}", self.name, self.requirement)?;
        match self.value {
            Some(v) => write!(f, ", got {v}"),
            None => Ok(()),
        }
    }
}

impl std::error::Error for MixError {}

/// Errors of the crates this one builds on. Arguments are checked before they
/// are passed on, so these are fallbacks.
macro_rules! from_error {
    ($($t:ty => $crate_name:literal),*) => {$(
        impl From<$t> for MixError {
            fn from(e: $t) -> Self {
                Self { name: e.name(), value: Some(e.value()), requirement: concat!("accepted by ", $crate_name) }
            }
        }
    )*};
}
from_error!(
    audio_safety_math::SafetyError => "audio-safety-math",
    pitch_math::PitchError => "pitch-math",
    rhythm_units::RhythmError => "rhythm-units"
);

/// The result type of this crate.
pub type Result<T> = std::result::Result<T, MixError>;

fn require(ok: bool, name: &'static str, value: f64, requirement: &'static str) -> Result<()> {
    if ok {
        Ok(())
    } else {
        Err(MixError {
            name,
            value: Some(value),
            requirement,
        })
    }
}

/// An error for a choice made by name (a curve, an interpolation).
fn unknown_name(name: &'static str, requirement: &'static str) -> MixError {
    MixError {
        name,
        value: None,
        requirement,
    }
}

/// `x` if it lies in `[lo, hi]` (and is not NaN).
fn within(name: &'static str, x: f64, lo: f64, hi: f64, requirement: &'static str) -> Result<f64> {
    require((lo..=hi).contains(&x), name, x, requirement).map(|()| x)
}

fn positive(name: &'static str, x: f64) -> Result<f64> {
    require(
        x.is_finite() && x > 0.0,
        name,
        x,
        "a finite number greater than 0",
    )
    .map(|()| x)
}

fn finite_non_negative(name: &'static str, x: f64) -> Result<f64> {
    require(
        x.is_finite() && x >= 0.0,
        name,
        x,
        "a finite number of at least 0",
    )
    .map(|()| x)
}

/// A sample rate of at least MIN_SR and at most `max` (whose name and value `requirement` gives), as an `f64`:
/// the processors whose memory grows with the rate cap it (key keeping, the effects).
fn sample_rate_upto(sr: u32, max: u32, requirement: &'static str) -> Result<f64> {
    require(sr <= max, "sr", sr as f64, requirement)?;
    sample_rate(sr)
}

/// A sample rate the processors accept, as an `f64`.
fn sample_rate(sr: u32) -> Result<f64> {
    require(sr >= MIN_SR, "sr", sr as f64, "at least MIN_SR (8000)").map(|()| sr as f64)
}

/// A channel count the processors accept.
fn channel_count(channels: usize) -> Result<usize> {
    require(
        (1..=MAX_CHANNELS).contains(&channels),
        "channels",
        channels as f64,
        "between 1 and MAX_CHANNELS (32)",
    )
    .map(|()| channels)
}

/// The number of frames in an interleaved buffer of `channels` channels.
fn frames(name: &'static str, len: usize, channels: usize) -> Result<usize> {
    channel_count(channels)?;
    require(
        len % channels == 0,
        name,
        len as f64,
        "a whole number of frames long (a multiple of channels)",
    )
    .map(|()| len / channels)
}

/// A buffer that must be as long as the input buffer.
fn same_length(name: &'static str, len: usize, expected: usize) -> Result<()> {
    require(
        len == expected,
        name,
        len as f64,
        "as long as the input buffer",
    )
}

/// The frames of a ramp of [`RAMP_SECONDS`] at `sr` (at least 1).
fn ramp_len(sr: f64) -> u32 {
    (sr * RAMP_SECONDS).round().max(1.0) as u32
}

/// Runs `process` over `buf` in blocks of [`BLOCK_FRAMES`] frames, as the audio
/// engine does; used by the whole-buffer functions (`split`, `eq`, …).
fn in_blocks(
    buf: &mut [f64],
    channels: usize,
    mut process: impl FnMut(&mut [f64]) -> Result<()>,
) -> Result<()> {
    frames("x", buf.len(), channels)?;
    buf.chunks_mut(BLOCK_FRAMES * channels)
        .try_for_each(&mut process)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn errors_name_the_argument() {
        assert_eq!(
            frames("x", 3, 2).unwrap_err().to_string(),
            "x must be a whole number of frames long (a multiple of channels), got 3"
        );
        assert_eq!(channel_count(0).unwrap_err().name(), "channels");
        assert_eq!(sample_rate(4000).unwrap_err().value(), Some(4000.0));
        assert_eq!(positive("q", f64::NAN).unwrap_err().name(), "q");
        assert!(within("x", f64::NAN, 0.0, 1.0, "in [0, 1]").is_err());
        assert_eq!(
            unknown_name("curve", "\"smooth\" or \"sharp\"").to_string(),
            "curve must be \"smooth\" or \"sharp\""
        );
        assert_eq!(ramp_len(48_000.0), 240);
        let e: MixError = pitch_math::cents(0.0, 1.0).unwrap_err().into();
        assert!(e.to_string().contains("accepted by pitch-math"));
    }
}
