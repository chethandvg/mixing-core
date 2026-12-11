// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! Python bindings for `mixing-core`. Every function keeps the Rust name and
//! argument order, so the golden vectors can call it by name. These are the
//! whole-buffer forms: each runs the crate's real-time processor over a buffer
//! in blocks of 128 frames. Signals are accepted as numpy arrays or any
//! sequence of numbers (interleaved, with the channel count as an argument) and
//! come back as float64 numpy arrays; invalid input raises `ValueError`
//! (`OverflowError` for a negative or too-large integer argument such as a
//! channel count or sample rate, `TypeError` for a non-integer one).

use pyo3::prelude::*;

#[pymodule]
mod mixing_core {
    use mixing_core_rs as imp;
    use numpy::{AllowTypeChange, IntoPyArray, PyArray1, PyArrayLike1};
    use pyo3::exceptions::PyValueError;
    use pyo3::prelude::*;
    use std::borrow::Cow;

    /// A signal or list argument: a float64 numpy array, or anything numpy can convert to one.
    type Samples<'py> = PyArrayLike1<'py, f64, AllowTypeChange>;
    /// A signal result.
    type Array<'py> = Bound<'py, PyArray1<f64>>;

    fn ok<T>(r: imp::Result<T>) -> PyResult<T> {
        r.map_err(|e| PyValueError::new_err(e.to_string()))
    }

    fn array<'py>(py: Python<'py>, r: imp::Result<Vec<f64>>) -> PyResult<Array<'py>> {
        Ok(ok(r)?.into_pyarray(py))
    }

    /// The elements of `x`, borrowed when the array is contiguous.
    fn slice<'a>(x: &'a Samples<'_>) -> Cow<'a, [f64]> {
        x.as_slice()
            .map_or_else(|_| Cow::Owned(x.as_array().to_vec()), Cow::Borrowed)
    }

    #[pymodule_init]
    fn init(m: &Bound<'_, PyModule>) -> PyResult<()> {
        m.add("__version__", env!("CARGO_PKG_VERSION"))?;
        m.add("BLOCK_FRAMES", imp::BLOCK_FRAMES)?;
        m.add("MIN_SR", imp::MIN_SR)?;
        m.add("MAX_CHANNELS", imp::MAX_CHANNELS)?;
        m.add("RAMP_SECONDS", imp::RAMP_SECONDS)?;
        m.add("FLUSH_BELOW", imp::FLUSH_BELOW)?;
        m.add("LOW_MID_HZ", imp::LOW_MID_HZ)?;
        m.add("MID_HIGH_HZ", imp::MID_HIGH_HZ)?;
        m.add("BUTTERWORTH_Q", imp::BUTTERWORTH_Q)?;
        m.add("FILTER_LOW_HZ", imp::FILTER_LOW_HZ)?;
        m.add("FILTER_HIGH_HZ", imp::FILTER_HIGH_HZ)?;
        m.add("FILTER_MAX_FRACTION", imp::FILTER_MAX_FRACTION)?;
        m.add("FILTER_BLEND", imp::FILTER_BLEND)?;
        m.add("EDGE_MAX_Q", imp::EDGE_MAX_Q)?;
        m.add("SHARP_CUT_WIDTH", imp::SHARP_CUT_WIDTH)?;
        m.add("LOOKAHEAD_SECONDS", imp::LOOKAHEAD_SECONDS)?;
        m.add("MAX_LOOKAHEAD_SECONDS", imp::MAX_LOOKAHEAD_SECONDS)?;
        m.add("RELEASE_SECONDS", imp::RELEASE_SECONDS)?;
        m.add("MAX_RELEASE_SECONDS", imp::MAX_RELEASE_SECONDS)?;
        m.add("MIN_BAND_GAIN", imp::MIN_BAND_GAIN)?;
        m.add("MAX_POSITION", imp::MAX_POSITION)?;
        m.add("KEYLOCK_MIN_RATE", imp::KEYLOCK_MIN_RATE)?;
        m.add("KEYLOCK_MAX_RATE", imp::KEYLOCK_MAX_RATE)?;
        m.add("KEYLOCK_MAX_SR", imp::KEYLOCK_MAX_SR)?;
        m.add("FX_MIN_BPM", imp::FX_MIN_BPM)?;
        m.add("FX_MAX_BPM", imp::FX_MAX_BPM)?;
        m.add("FX_MIN_BEATS", imp::FX_MIN_BEATS)?;
        m.add("FX_MAX_BEATS", imp::FX_MAX_BEATS)?;
        m.add("FX_TIMES", imp::FX_TIMES.to_vec())?;
        m.add("MAX_FEEDBACK", imp::MAX_FEEDBACK)?;
        m.add("ECHO_FEEDBACK", imp::ECHO_FEEDBACK)?;
        m.add("FLANGER_FEEDBACK", imp::FLANGER_FEEDBACK)?;
        m.add("REVERB_TAIL_PER_BEAT", imp::REVERB_TAIL_PER_BEAT)?;
        m.add("FLANGER_SWEEP_PER_BEAT", imp::FLANGER_SWEEP_PER_BEAT)
    }

    /// Low-pass section coefficients [b0, b1, b2, a1, a2] (bilinear transform, prewarped).
    #[pyfunction]
    fn lowpass_coefficients(sr: f64, f: f64, q: f64) -> PyResult<[f64; 5]> {
        ok(imp::lowpass_coefficients(sr, f, q))
    }

    /// High-pass section coefficients [b0, b1, b2, a1, a2] (bilinear transform, prewarped).
    #[pyfunction]
    fn highpass_coefficients(sr: f64, f: f64, q: f64) -> PyResult<[f64; 5]> {
        ok(imp::highpass_coefficients(sr, f, q))
    }

    /// Allpass section coefficients [b0, b1, b2, a1, a2] (bilinear transform, prewarped).
    #[pyfunction]
    fn allpass_coefficients(sr: f64, f: f64, q: f64) -> PyResult<[f64; 5]> {
        ok(imp::allpass_coefficients(sr, f, q))
    }

    /// The split's magnitudes at f Hz: [|low|, |mid|, |high|, |low + mid + high|].
    #[pyfunction]
    fn split_response(sr: u32, f: f64) -> PyResult<[f64; 4]> {
        ok(imp::split_response(sr, f))
    }

    /// x split into (low, mid, high) at 250 Hz and 2.5 kHz (Linkwitz-Riley, 4th order).
    #[pyfunction]
    fn split<'py>(
        py: Python<'py>,
        x: Samples<'py>,
        channels: usize,
        sr: u32,
    ) -> PyResult<(Array<'py>, Array<'py>, Array<'py>)> {
        let [l, m, h] = ok(imp::split(&slice(&x), channels, sr))?;
        Ok((l.into_pyarray(py), m.into_pyarray(py), h.into_pyarray(py)))
    }

    /// x through the three-band EQ with band gains [low, mid, high] (factors; 0 kills a band).
    #[pyfunction]
    fn eq<'py>(
        py: Python<'py>,
        x: Samples<'py>,
        channels: usize,
        sr: u32,
        gains: Samples<'py>,
    ) -> PyResult<Array<'py>> {
        array(py, imp::eq(&slice(&x), channels, sr, &slice(&gains)))
    }

    /// The DJ filter's cutoff in Hz at control k (-1 low-pass ... 0 ... +1 high-pass).
    #[pyfunction]
    fn filter_cutoff(k: f64, sr: u32) -> PyResult<f64> {
        ok(imp::filter_cutoff(k, sr))
    }

    /// The DJ filter's quality factor at Edge edge (0 ... 1).
    #[pyfunction]
    fn filter_q(edge: f64) -> PyResult<f64> {
        ok(imp::filter_q(edge))
    }

    /// The share of filtered sound at control k: min(1, |k| / FILTER_BLEND).
    #[pyfunction]
    fn filter_mix(k: f64) -> PyResult<f64> {
        ok(imp::filter_mix(k))
    }

    /// x through the DJ filter held at control k and Edge edge; k = 0 returns x unchanged.
    #[pyfunction]
    fn dj_filter<'py>(
        py: Python<'py>,
        x: Samples<'py>,
        channels: usize,
        sr: u32,
        k: f64,
        edge: f64,
    ) -> PyResult<Array<'py>> {
        array(py, imp::dj_filter(&slice(&x), channels, sr, k, edge))
    }

    /// The crossfader gains [a, b] at position x (0 = only A, 1 = only B), curve "smooth" or "sharp".
    #[pyfunction]
    fn crossfade_gains(x: f64, curve: &str) -> PyResult<[f64; 2]> {
        ok(imp::Curve::from_name(curve).and_then(|c| imp::crossfade_gains(x, c)))
    }

    /// x through the brickwall limiter, with its delay removed (the result lines up with x).
    #[pyfunction]
    fn limit<'py>(
        py: Python<'py>,
        x: Samples<'py>,
        channels: usize,
        sr: u32,
        ceiling_db: f64,
        lookahead_s: f64,
        release_s: f64,
    ) -> PyResult<Array<'py>> {
        array(
            py,
            imp::limit(&slice(&x), channels, sr, ceiling_db, lookahead_s, release_s),
        )
    }

    /// The limiter's look-ahead (its delay) in whole frames.
    #[pyfunction]
    fn limiter_latency(sr: u32, lookahead_s: f64) -> PyResult<usize> {
        ok(imp::limiter_latency(sr, lookahead_s))
    }

    /// frames frames of track played from start at rate, interpolation "linear" or "cubic".
    #[pyfunction]
    fn play<'py>(
        py: Python<'py>,
        track: Samples<'py>,
        channels: usize,
        start: f64,
        rate: f64,
        frames: usize,
        interpolation: &str,
    ) -> PyResult<Array<'py>> {
        array(
            py,
            imp::play(&slice(&track), channels, start, rate, frames, interpolation),
        )
    }

    /// The position (whole frames, fraction) after frames[i] output frames at rates[i] in turn.
    #[pyfunction]
    fn position_after(start: f64, rates: Samples<'_>, frames: Vec<u64>) -> PyResult<(i64, f64)> {
        ok(imp::position_after(start, &slice(&rates), &frames))
    }

    /// x played at rate (0.5 to 2) with its pitch kept, through the real-time key-keeping
    /// stage in blocks of 128 frames, lined up with x: round(frames / rate) frames.
    #[pyfunction]
    fn key_lock<'py>(
        py: Python<'py>,
        x: Samples<'py>,
        channels: usize,
        sr: u32,
        rate: f64,
    ) -> PyResult<Array<'py>> {
        array(py, imp::key_lock(&slice(&x), channels, sr, rate))
    }

    /// The key-keeping stage's (start_frames, lookahead_frames, rate_change_frames) at sr and rate.
    #[pyfunction]
    fn key_lock_timing(sr: u32, rate: f64) -> PyResult<(usize, usize, usize)> {
        let t = ok(imp::key_lock_timing(sr, rate))?;
        Ok((t.start_frames, t.lookahead_frames, t.rate_change_frames))
    }

    /// The pitch change of playing at rate, in cents: 1200 log2 |rate|.
    #[pyfunction]
    fn rate_to_cents(rate: f64) -> PyResult<f64> {
        ok(imp::rate_to_cents(rate))
    }

    /// The rate that plays a track of track_bpm at target_bpm.
    #[pyfunction]
    fn rate_for_bpm(track_bpm: f64, target_bpm: f64) -> PyResult<f64> {
        ok(imp::rate_for_bpm(track_bpm, target_bpm))
    }

    /// A beat fraction at a tempo, in frames: beats * 60 * sr / bpm.
    #[pyfunction]
    fn beat_frames(beats: f64, bpm: f64, sr: u32) -> PyResult<f64> {
        ok(imp::beat_frames(beats, bpm, sr))
    }

    /// The echo's delay: beat_frames rounded to the nearest whole frame.
    #[pyfunction]
    fn echo_delay(beats: f64, bpm: f64, sr: u32) -> PyResult<usize> {
        ok(imp::echo_delay(beats, bpm, sr))
    }

    /// How many repeats an echo with this feedback needs before a repeat is db (negative) below the first.
    #[pyfunction]
    fn echo_repeats(feedback: f64, db: f64) -> PyResult<u32> {
        ok(imp::echo_repeats(feedback, db))
    }

    /// x (1 or 2 channels) through the effects unit with effect ("echo", "reverb" or "flanger")
    /// engaged from the first frame, at bpm, with time beats and amount (0 to 1); as long as x.
    #[pyfunction]
    #[allow(clippy::too_many_arguments)]
    fn fx_unit<'py>(
        py: Python<'py>,
        x: Samples<'py>,
        channels: usize,
        sr: u32,
        effect: &str,
        bpm: f64,
        beats: f64,
        amount: f64,
    ) -> PyResult<Array<'py>> {
        array(
            py,
            imp::fx_unit(&slice(&x), channels, sr, effect, bpm, beats, amount),
        )
    }

    /// fx_unit with the echo.
    #[pyfunction]
    fn echo<'py>(
        py: Python<'py>,
        x: Samples<'py>,
        channels: usize,
        sr: u32,
        bpm: f64,
        beats: f64,
        amount: f64,
    ) -> PyResult<Array<'py>> {
        array(py, imp::echo(&slice(&x), channels, sr, bpm, beats, amount))
    }

    /// fx_unit with the reverb.
    #[pyfunction]
    fn reverb<'py>(
        py: Python<'py>,
        x: Samples<'py>,
        channels: usize,
        sr: u32,
        bpm: f64,
        beats: f64,
        amount: f64,
    ) -> PyResult<Array<'py>> {
        array(
            py,
            imp::reverb(&slice(&x), channels, sr, bpm, beats, amount),
        )
    }

    /// fx_unit with the flanger.
    #[pyfunction]
    fn flanger<'py>(
        py: Python<'py>,
        x: Samples<'py>,
        channels: usize,
        sr: u32,
        bpm: f64,
        beats: f64,
        amount: f64,
    ) -> PyResult<Array<'py>> {
        array(
            py,
            imp::flanger(&slice(&x), channels, sr, bpm, beats, amount),
        )
    }
}
