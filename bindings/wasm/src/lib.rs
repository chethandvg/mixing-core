// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! WebAssembly bindings for `mixing-core`. Every function keeps the Rust name, so
//! the golden vectors can call it by name; invalid input throws a JS `Error`.
//! These are the whole-buffer forms, for tools, tests and pages that render
//! offline; the audio engine on the audio thread compiles the crate's
//! processors into its own module. Signals cross the boundary as `Float64Array`
//! (plain arrays of numbers are accepted too), interleaved with the channel
//! count as an argument. Channel counts, sample rates and frame counts are
//! ordinary JS numbers that must be whole, so JavaScript never sees a `BigInt`.

use mixing_core_rs as imp;
use wasm_bindgen::prelude::*;

/// The largest whole number a JS number holds exactly, 2⁵³ − 1.
const MAX_SAFE_INTEGER: f64 = 9_007_199_254_740_991.0;

/// `x` as a whole number of type `T`, or an error naming the parameter.
fn whole<T: TryFrom<u64>>(name: &str, x: f64) -> Result<T, JsError> {
    if (0.0..=MAX_SAFE_INTEGER).contains(&x)
        && x.fract() == 0.0
        && let Ok(v) = T::try_from(x as u64)
    {
        return Ok(v);
    }
    Err(JsError::new(&format!(
        "{name} must be a whole number in range, got {x}"
    )))
}

/// The crate version.
#[wasm_bindgen]
pub fn version() -> String {
    env!("CARGO_PKG_VERSION").to_owned()
}

/// Low-pass section coefficients `[b0, b1, b2, a1, a2]` (bilinear transform, prewarped).
#[wasm_bindgen]
pub fn lowpass_coefficients(sr: f64, f: f64, q: f64) -> Result<Vec<f64>, JsError> {
    Ok(imp::lowpass_coefficients(sr, f, q)?.to_vec())
}

/// High-pass section coefficients `[b0, b1, b2, a1, a2]` (bilinear transform, prewarped).
#[wasm_bindgen]
pub fn highpass_coefficients(sr: f64, f: f64, q: f64) -> Result<Vec<f64>, JsError> {
    Ok(imp::highpass_coefficients(sr, f, q)?.to_vec())
}

/// Allpass section coefficients `[b0, b1, b2, a1, a2]` (bilinear transform, prewarped).
#[wasm_bindgen]
pub fn allpass_coefficients(sr: f64, f: f64, q: f64) -> Result<Vec<f64>, JsError> {
    Ok(imp::allpass_coefficients(sr, f, q)?.to_vec())
}

/// The split's magnitudes at `f` Hz: `[|low|, |mid|, |high|, |low + mid + high|]`.
#[wasm_bindgen]
pub fn split_response(sr: f64, f: f64) -> Result<Vec<f64>, JsError> {
    Ok(imp::split_response(whole("sr", sr)?, f)?.to_vec())
}

/// `x` split into `[low, mid, high]` at 250 Hz and 2.5 kHz (Linkwitz–Riley, fourth order).
#[wasm_bindgen]
pub fn split(x: &[f64], channels: f64, sr: f64) -> Result<Vec<JsValue>, JsError> {
    let bands = imp::split(x, whole("channels", channels)?, whole("sr", sr)?)?;
    Ok(bands.into_iter().map(JsValue::from).collect())
}

/// `x` through the three-band EQ with band gains `[low, mid, high]` (factors; 0 kills a band).
#[wasm_bindgen]
pub fn eq(x: &[f64], channels: f64, sr: f64, gains: &[f64]) -> Result<Vec<f64>, JsError> {
    Ok(imp::eq(
        x,
        whole("channels", channels)?,
        whole("sr", sr)?,
        gains,
    )?)
}

/// The DJ filter's cutoff in Hz at control `k` (−1 low-pass … 0 … +1 high-pass).
#[wasm_bindgen]
pub fn filter_cutoff(k: f64, sr: f64) -> Result<f64, JsError> {
    Ok(imp::filter_cutoff(k, whole("sr", sr)?)?)
}

/// The DJ filter's quality factor at Edge `edge` (0 … 1).
#[wasm_bindgen]
pub fn filter_q(edge: f64) -> Result<f64, JsError> {
    Ok(imp::filter_q(edge)?)
}

/// The share of filtered sound at control `k`: `min(1, |k| / FILTER_BLEND)`.
#[wasm_bindgen]
pub fn filter_mix(k: f64) -> Result<f64, JsError> {
    Ok(imp::filter_mix(k)?)
}

/// `x` through the DJ filter held at control `k` and Edge `edge`; `k = 0` returns `x` unchanged.
#[wasm_bindgen]
pub fn dj_filter(
    x: &[f64],
    channels: f64,
    sr: f64,
    k: f64,
    edge: f64,
) -> Result<Vec<f64>, JsError> {
    Ok(imp::dj_filter(
        x,
        whole("channels", channels)?,
        whole("sr", sr)?,
        k,
        edge,
    )?)
}

/// The crossfader gains `[a, b]` at position `x` (0 = only A, 1 = only B), `curve` `"smooth"` or `"sharp"`.
#[wasm_bindgen]
pub fn crossfade_gains(x: f64, curve: &str) -> Result<Vec<f64>, JsError> {
    Ok(imp::crossfade_gains(x, imp::Curve::from_name(curve)?)?.to_vec())
}

/// `x` through the brickwall limiter, with its delay removed (the result lines up with `x`).
#[wasm_bindgen]
pub fn limit(
    x: &[f64],
    channels: f64,
    sr: f64,
    ceiling_db: f64,
    lookahead_s: f64,
    release_s: f64,
) -> Result<Vec<f64>, JsError> {
    Ok(imp::limit(
        x,
        whole("channels", channels)?,
        whole("sr", sr)?,
        ceiling_db,
        lookahead_s,
        release_s,
    )?)
}

/// The limiter's look-ahead (its delay) in whole frames.
#[wasm_bindgen]
pub fn limiter_latency(sr: f64, lookahead_s: f64) -> Result<f64, JsError> {
    Ok(imp::limiter_latency(whole("sr", sr)?, lookahead_s)? as f64)
}

/// `frames` frames of `track` played from `start` at `rate`, `interpolation` `"linear"` or `"cubic"`.
#[wasm_bindgen]
pub fn play(
    track: &[f64],
    channels: f64,
    start: f64,
    rate: f64,
    frames: f64,
    interpolation: &str,
) -> Result<Vec<f64>, JsError> {
    Ok(imp::play(
        track,
        whole("channels", channels)?,
        start,
        rate,
        whole("frames", frames)?,
        interpolation,
    )?)
}

/// The position `[whole frames, fraction]` after `frames[i]` output frames at `rates[i]` in turn.
#[wasm_bindgen]
pub fn position_after(start: f64, rates: &[f64], frames: &[f64]) -> Result<Vec<f64>, JsError> {
    let frames = frames
        .iter()
        .map(|&n| whole("frames", n))
        .collect::<Result<Vec<u64>, _>>()?;
    let (w, f) = imp::position_after(start, rates, &frames)?;
    Ok(vec![w as f64, f])
}

/// `x` played at `rate` (0.5 to 2) with its pitch kept, through the real-time
/// key-keeping stage in blocks of 128 frames, lined up with `x`:
/// `round(frames / rate)` frames.
#[wasm_bindgen]
pub fn key_lock(x: &[f64], channels: f64, sr: f64, rate: f64) -> Result<Vec<f64>, JsError> {
    Ok(imp::key_lock(
        x,
        whole("channels", channels)?,
        whole("sr", sr)?,
        rate,
    )?)
}

/// The key-keeping stage's `[start_frames, lookahead_frames, rate_change_frames]` at `sr` and `rate`.
#[wasm_bindgen]
pub fn key_lock_timing(sr: f64, rate: f64) -> Result<Vec<f64>, JsError> {
    let t = imp::key_lock_timing(whole("sr", sr)?, rate)?;
    Ok(vec![
        t.start_frames as f64,
        t.lookahead_frames as f64,
        t.rate_change_frames as f64,
    ])
}

/// The pitch change of playing at `rate`, in cents: `1200·log₂|rate|`.
#[wasm_bindgen]
pub fn rate_to_cents(rate: f64) -> Result<f64, JsError> {
    Ok(imp::rate_to_cents(rate)?)
}

/// The rate that plays a track of `track_bpm` at `target_bpm`.
#[wasm_bindgen]
pub fn rate_for_bpm(track_bpm: f64, target_bpm: f64) -> Result<f64, JsError> {
    Ok(imp::rate_for_bpm(track_bpm, target_bpm)?)
}

/// A beat fraction at a tempo, in frames: `beats · 60 · sr / bpm`.
#[wasm_bindgen]
pub fn beat_frames(beats: f64, bpm: f64, sr: f64) -> Result<f64, JsError> {
    Ok(imp::beat_frames(beats, bpm, whole("sr", sr)?)?)
}

/// The echo's delay: `beat_frames` rounded to the nearest whole frame.
#[wasm_bindgen]
pub fn echo_delay(beats: f64, bpm: f64, sr: f64) -> Result<f64, JsError> {
    Ok(imp::echo_delay(beats, bpm, whole("sr", sr)?)? as f64)
}

/// How many repeats an echo with this feedback needs before a repeat is `db` (negative) below the first.
#[wasm_bindgen]
pub fn echo_repeats(feedback: f64, db: f64) -> Result<f64, JsError> {
    Ok(f64::from(imp::echo_repeats(feedback, db)?))
}

/// `x` (1 or 2 channels) through the effects unit with `effect` (`"echo"`, `"reverb"` or
/// `"flanger"`) engaged from the first frame, at `bpm`, with time `beats` and `amount` (0 to 1);
/// as long as `x`.
#[wasm_bindgen]
pub fn fx_unit(
    x: &[f64],
    channels: f64,
    sr: f64,
    effect: &str,
    bpm: f64,
    beats: f64,
    amount: f64,
) -> Result<Vec<f64>, JsError> {
    Ok(imp::fx_unit(
        x,
        whole("channels", channels)?,
        whole("sr", sr)?,
        effect,
        bpm,
        beats,
        amount,
    )?)
}

/// `fx_unit` with the echo.
#[wasm_bindgen]
pub fn echo(
    x: &[f64],
    channels: f64,
    sr: f64,
    bpm: f64,
    beats: f64,
    amount: f64,
) -> Result<Vec<f64>, JsError> {
    fx_unit(x, channels, sr, "echo", bpm, beats, amount)
}

/// `fx_unit` with the reverb.
#[wasm_bindgen]
pub fn reverb(
    x: &[f64],
    channels: f64,
    sr: f64,
    bpm: f64,
    beats: f64,
    amount: f64,
) -> Result<Vec<f64>, JsError> {
    fx_unit(x, channels, sr, "reverb", bpm, beats, amount)
}

/// `fx_unit` with the flanger.
#[wasm_bindgen]
pub fn flanger(
    x: &[f64],
    channels: f64,
    sr: f64,
    bpm: f64,
    beats: f64,
    amount: f64,
) -> Result<Vec<f64>, JsError> {
    fx_unit(x, channels, sr, "flanger", bpm, beats, amount)
}
