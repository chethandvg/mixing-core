// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! The effects unit: echo, reverb and flanger, with their times in beats of
//! the desk's tempo.
//!
//! Every effect adds to the sound that passes through it and never changes it
//! otherwise: when an effect is out (not engaged) and its memory has come to
//! rest, the output is the input, bit for bit. Each effect's memory is fed
//! through a gain that glides (its send), so bringing an effect in or taking it
//! out makes no click, and an echo's repeats and a reverb's tail ring out after
//! it is taken out. Only `+ − × /`, `floor` and `sqrt` touch the sound (and
//! [`exp2`], built from them), so a native build and a WebAssembly build give
//! the same bits.

use crate::biquad::FLUSH_BELOW;
use crate::ramp::Ramp;
use crate::{
    BLOCK_FRAMES, Result, frames, in_blocks, ramp_len, require, sample_rate, sample_rate_upto,
    unknown_name, within,
};

/// The highest sample rate an effects unit takes: its echo's memory grows with the rate (3 s of
/// sound), so the rate has a bound, as key keeping's has (384 kHz).
pub const FX_MAX_SR: u32 = 384_000;
/// The slowest desk tempo the effects keep time with, in beats per minute.
pub const FX_MIN_BPM: f64 = 40.0;
/// The fastest desk tempo the effects keep time with, in beats per minute.
pub const FX_MAX_BPM: f64 = 300.0;
/// The shortest time of an effect, in beats (a sixteenth of a beat).
pub const FX_MIN_BEATS: f64 = 0.0625;
/// The longest time of an effect, in beats.
pub const FX_MAX_BEATS: f64 = 2.0;
/// The times a DJ picks from, in beats: a quarter, a half, three quarters, one and two.
pub const FX_TIMES: [f64; 5] = [0.25, 0.5, 0.75, 1.0, 2.0];
/// The largest feedback [`Echo`] and [`Flanger`] accept: below 1, so every
/// repeat is smaller than the one before (`mix:FEEDBACK-BOUNDED`).
pub const MAX_FEEDBACK: f64 = 0.95;
/// The echo's feedback at full amount: each repeat is 0.6 of the one before.
pub const ECHO_FEEDBACK: f64 = 0.6;
/// The reverb's tail falls by 60 dB in this many beats per beat of its time:
/// a quarter beat gives a tail of one beat, two beats a tail of two bars.
pub const REVERB_TAIL_PER_BEAT: f64 = 4.0;
/// The flanger's comb goes up and back down once in this many beats per beat
/// of its time: a quarter beat sweeps once a beat, one beat once a bar.
pub const FLANGER_SWEEP_PER_BEAT: f64 = 4.0;
/// The flanger's feedback at full amount.
pub const FLANGER_FEEDBACK: f64 = 0.7;
/// The flanger's shortest delay, in seconds: its first notch at 2 kHz.
pub const FLANGER_MIN_SECONDS: f64 = 0.000_25;
/// The flanger's longest delay, in seconds: its first notch at 100 Hz.
pub const FLANGER_MAX_SECONDS: f64 = 0.005;
/// Where the reverb's damping (a one-pole low-pass inside its loop) cuts, in Hz.
pub const REVERB_DAMP_HZ: f64 = 10_000.0;
/// The shortest reverb tail [`Reverb::set_time`] accepts, in seconds.
pub const REVERB_MIN_SECONDS: f64 = 0.01;
/// The longest reverb tail [`Reverb::set_time`] accepts, in seconds.
pub const REVERB_MAX_SECONDS: f64 = 60.0;

const BEATS: &str = "between FX_MIN_BEATS (0.0625) and FX_MAX_BEATS (2)";
const BPM: &str = "between FX_MIN_BPM (40) and FX_MAX_BPM (300)";
const UNIT: &str = "between 0 and 1";

/// `log2(1000)`: a gain of `2^(−LOG2_1000)` is −60 dB.
const LOG2_1000: f64 = 9.965_784_284_662_087;
/// `log2(FLANGER_MIN_SECONDS / FLANGER_MAX_SECONDS) = log2(1/20)`.
const FLANGER_LOG2_RANGE: f64 = -4.321_928_094_887_363;
/// The reverb's delay lines at 48 kHz, in frames: eight primes from 31 to 63 ms
/// (a geometric spread), scaled to the sample rate.
const REVERB_LINES: [usize; 8] = [1511, 1657, 1831, 2027, 2237, 2467, 2719, 3001];
/// The reverb's four input allpasses at 48 kHz, in frames (3 to 10 ms, primes).
const REVERB_DIFFUSERS: [usize; 4] = [149, 211, 331, 457];
/// The gain of each input allpass.
const DIFFUSE_GAIN: f64 = 0.6;
/// `1/√8`: each line takes the input and gives to each side with this weight and a sign.
const SIDE: f64 = 0.353_553_390_593_273_7;
/// The signs of three rows of the 8 × 8 Hadamard matrix, each summing to 0:
/// how the input goes into the lines, and how the left and the right output are taken.
const INTO: [f64; 8] = [1.0, -1.0, -1.0, 1.0, -1.0, 1.0, 1.0, -1.0];
const LEFT: [f64; 8] = [1.0, -1.0, 1.0, -1.0, 1.0, -1.0, 1.0, -1.0];
const RIGHT: [f64; 8] = [1.0, 1.0, -1.0, -1.0, 1.0, 1.0, -1.0, -1.0];
/// `√8`: the first pass through the lines gives each side 1/8 of what entered;
/// this brings it to 1, so that the tail of the low and mid bands has about the
/// energy of what entered it at every time setting (measured: tests/fx.rs).
const REVERB_CAL: f64 = 2.828_427_124_746_190_3;
/// `1/n` for the Taylor series of [`exp2`].
const INV: [f64; 13] = [
    0.0,
    1.0,
    1.0 / 2.0,
    1.0 / 3.0,
    1.0 / 4.0,
    1.0 / 5.0,
    1.0 / 6.0,
    1.0 / 7.0,
    1.0 / 8.0,
    1.0 / 9.0,
    1.0 / 10.0,
    1.0 / 11.0,
    1.0 / 12.0,
];

/// `2^x` from `floor`, `+ − × /` and the bits of a power of two, so that every
/// platform gives the same bits (a maths library's `exp2` may differ in the
/// last bit between a native and a WebAssembly build). Relative error below
/// 1e-15 for `−1022 < x < 1024` (checked against `f64::exp2`); 0 below, and
/// for NaN; infinity from 1024 up.
pub fn exp2(x: f64) -> f64 {
    if x.is_nan() || x <= -1022.0 {
        return 0.0;
    }
    if x >= 1024.0 {
        return f64::INFINITY;
    }
    let k = (x + 0.5).floor();
    let t = (x - k) * std::f64::consts::LN_2; // |t| ≤ ln 2 / 2
    // e^t = 1 + t(1 + t/2(1 + t/3(… (1 + t/12)))): the Taylor series to t^12.
    let mut p = 1.0;
    for inv in INV[1..].iter().rev() {
        p = 1.0 + t * p * inv;
    }
    // From 1023.5 up, k is 1024, whose power of two is not a finite number: 2 · p · 2^1023.
    let k = k as i64;
    let top = k.min(1023);
    p * f64::from_bits(((top + 1023) as u64) << 52) * if k > top { 2.0 } else { 1.0 }
}

/// Exactly 0 for a value too small to hear (below [`FLUSH_BELOW`]) and for a
/// value that is not finite, so that no effect's memory ever holds a subnormal
/// number, NaN or infinity.
#[inline(always)]
fn flush(v: f64) -> f64 {
    if v.is_finite() && v.abs() >= FLUSH_BELOW {
        v
    } else {
        0.0
    }
}

/// A ring of `len` frames of `ch` interleaved channels, starting at sample
/// `at` of a memory. The frame written next is `pos`; it moves one frame a step.
/// The reverb keeps its twelve rings in one memory; the echo and the flanger
/// each keep one in a [`Line`].
#[derive(Clone, Copy, Debug)]
struct Ring {
    at: usize,
    len: usize,
    ch: usize,
    pos: usize,
}

impl Ring {
    /// The first sample of the frame `d` frames before the one written next (`d ≤ len`).
    #[inline(always)]
    fn back(&self, d: usize) -> usize {
        let p = if self.pos >= d {
            self.pos - d
        } else {
            self.pos + self.len - d
        };
        self.at + p * self.ch
    }

    /// The first sample of the frame written next.
    #[inline(always)]
    fn here(&self) -> usize {
        self.at + self.pos * self.ch
    }

    /// One frame on.
    #[inline(always)]
    fn step(&mut self) {
        self.pos = if self.pos + 1 == self.len {
            0
        } else {
            self.pos + 1
        };
    }

    /// `n` frames on.
    fn skip(&mut self, n: usize) {
        self.pos = (self.pos + n % self.len) % self.len;
    }

    /// One channel: the sample written `len` frames ago; then `v` takes its place and the ring moves on.
    #[inline(always)]
    fn swap(&mut self, mem: &mut [f64], v: f64) -> f64 {
        let i = self.here();
        let old = mem[i];
        mem[i] = v;
        self.step();
        old
    }

    /// One channel: the sample written `len` frames ago.
    #[inline(always)]
    fn peek(&self, mem: &[f64]) -> f64 {
        mem[self.here()]
    }
}

/// Counts the frames in a row whose writes into a memory were all exactly 0:
/// from its longest ring's length on, every sample of that memory is 0.
#[derive(Clone, Copy, Debug)]
struct Quiet {
    frames: usize,
    longest: usize,
}

impl Quiet {
    /// A memory that starts silent, whose longest ring is `longest` frames.
    fn new(longest: usize) -> Self {
        Self {
            frames: longest,
            longest,
        }
    }

    /// The whole memory is 0.
    fn silent(self) -> bool {
        self.frames >= self.longest
    }

    /// One frame written: all of its writes were 0 (`silent`) or not.
    #[inline(always)]
    fn note(&mut self, silent: bool) {
        self.frames = if silent {
            self.frames.saturating_add(1)
        } else {
            0
        };
    }

    /// `n` frames at rest.
    fn rest(&mut self, n: usize) {
        self.frames = self.frames.saturating_add(n);
    }

    /// Sets `mem` to 0 (only when it is not already).
    fn clear(&mut self, mem: &mut [f64]) {
        if !self.silent() {
            mem.fill(0.0);
        }
        self.frames = self.longest;
    }
}

/// The interleaved delay line of the echo and the flanger: one ring with its
/// own memory, and whether that memory is all 0.
#[derive(Clone, Debug)]
struct Line {
    mem: Box<[f64]>,
    ring: Ring,
    quiet: Quiet,
}

impl Line {
    /// A silent line of `len` frames of `ch` channels; its memory is set up here.
    fn new(len: usize, ch: usize) -> Self {
        Self {
            mem: vec![0.0; len * ch].into_boxed_slice(),
            ring: Ring {
                at: 0,
                len,
                ch,
                pos: 0,
            },
            quiet: Quiet::new(len),
        }
    }

    /// Frames in the ring.
    fn len(&self) -> usize {
        self.ring.len
    }

    /// The whole line is 0.
    fn silent(&self) -> bool {
        self.quiet.silent()
    }

    /// The frame written next is done: all of its writes were 0 (`silent`) or not.
    #[inline(always)]
    fn advance(&mut self, silent: bool) {
        self.quiet.note(silent);
        self.ring.step();
    }

    /// `n` frames at rest: only the place in the ring moves.
    fn skip(&mut self, n: usize) {
        self.ring.skip(n);
        self.quiet.rest(n);
    }

    /// Silences the line.
    fn clear(&mut self) {
        self.quiet.clear(&mut self.mem);
    }
}

/// The frames of `x` (`ch` interleaved channels), when `out` is as long as it.
fn frames_out(x: &[f64], out: &[f64], ch: usize) -> Result<usize> {
    let n = frames("x", x.len(), ch)?;
    crate::same_length("out", out.len(), x.len())?;
    Ok(n)
}

/// A feedback gain the effects accept: 0 to [`MAX_FEEDBACK`].
fn feedback_value(g: f64) -> Result<f64> {
    within(
        "feedback",
        g,
        0.0,
        MAX_FEEDBACK,
        "between 0 and MAX_FEEDBACK (0.95)",
    )
}

/// Sets glide `r` to `v`, a value between 0 and 1 called `name`.
fn glide_unit(r: &mut Ramp, name: &'static str, v: f64) -> Result<()> {
    r.set(unit_value(name, v)?);
    Ok(())
}

/// A sample rate the effects whose memory grows with it accept (the reverb,
/// the flanger, the unit), as an `f64`: at most [`FX_MAX_SR`], so a huge rate
/// is a plain error, never a huge allocation.
fn fx_rate(sr: u32) -> Result<f64> {
    sample_rate_upto(sr, FX_MAX_SR, "at most FX_MAX_SR (384000)")
}

/// A channel count the effects accept: 1 or 2.
fn fx_channels(channels: usize) -> Result<usize> {
    require(
        (1..=2).contains(&channels),
        "channels",
        channels as f64,
        "1 (mono) or 2 (stereo)",
    )
    .map(|()| channels)
}

fn unit_value(name: &'static str, x: f64) -> Result<f64> {
    within(name, x, 0.0, 1.0, UNIT)
}

/// A beat fraction at a tempo, in frames: `beats · 60 · sr / bpm`, the exact
/// number (whole when the tempo allows: 1/4 beat at 128 BPM and 48 kHz is
/// 5625 frames).
pub fn beat_frames(beats: f64, bpm: f64, sr: u32) -> Result<f64> {
    let beats = within("beats", beats, FX_MIN_BEATS, FX_MAX_BEATS, BEATS)?;
    let bpm = within("bpm", bpm, FX_MIN_BPM, FX_MAX_BPM, BPM)?;
    Ok(beats * 60.0 * sample_rate(sr)? / bpm)
}

/// The echo's delay in whole frames: [`beat_frames`] rounded to the nearest
/// frame, so it is the beat fraction exactly whenever that is a whole number
/// of frames, and within half a frame otherwise (`mix:ECHO-TIME`).
pub fn echo_delay(beats: f64, bpm: f64, sr: u32) -> Result<usize> {
    Ok(beat_frames(beats, bpm, sr)?.round() as usize)
}

/// How many times an echo with feedback `feedback` must repeat before a
/// repeat is `db` decibels (negative) below the first: the smallest `k` with
/// `feedback^k ≤ 10^(db/20)` (1 for a feedback of 0). At [`ECHO_FEEDBACK`]
/// and −90 dB: 21.
pub fn echo_repeats(feedback: f64, db: f64) -> Result<u32> {
    let g = feedback_value(feedback)?;
    require(
        db.is_finite() && db < 0.0,
        "db",
        db,
        "a finite number below 0",
    )?;
    if g == 0.0 {
        return Ok(1);
    }
    let k = ((db / 20.0) / g.log10()).ceil();
    // Rounding of the logarithms aside, check the count itself.
    let floor = 10f64.powf(db / 20.0);
    let mut k = k.max(1.0) as u32;
    while k > 1 && g.powi(k as i32 - 1) <= floor {
        k -= 1;
    }
    while g.powi(k as i32) > floor {
        k += 1;
    }
    Ok(k)
}

/// The three effects of the effects unit.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Effect {
    /// Repeats of the sound on the beat, each [`ECHO_FEEDBACK`] times the last at full amount.
    Echo,
    /// A tail of the sound (a feedback delay network of eight lines).
    Reverb,
    /// A comb of notches that sweeps up and down the spectrum in time with the beat.
    Flanger,
}

impl Effect {
    /// Every effect, in the order of their numbers (0, 1, 2).
    pub const ALL: [Effect; 3] = [Effect::Echo, Effect::Reverb, Effect::Flanger];

    /// The effect's name: `"echo"`, `"reverb"` or `"flanger"`.
    pub fn name(self) -> &'static str {
        match self {
            Effect::Echo => "echo",
            Effect::Reverb => "reverb",
            Effect::Flanger => "flanger",
        }
    }

    /// The effect called `name`.
    pub fn from_name(name: &str) -> Result<Self> {
        Self::ALL
            .into_iter()
            .find(|e| e.name() == name)
            .ok_or_else(|| unknown_name("effect", "\"echo\", \"reverb\" or \"flanger\""))
    }

    /// The effect with number `i` (0 echo, 1 reverb, 2 flanger).
    pub fn from_index(i: usize) -> Option<Self> {
        Self::ALL.get(i).copied()
    }

    fn index(self) -> usize {
        self as usize
    }
}

/// An echo: the sound comes back after a delay, again and again, each repeat
/// `feedback` times the last. Its delay is a whole number of frames
/// ([`echo_delay`]); a new delay crossfades from the old one over the glide
/// (5 ms), so a change of time or tempo makes no click. What enters its delay
/// line is the input times the send, which glides; the repeats it adds are
/// times the level, which glides too.
#[derive(Clone, Debug)]
pub struct Echo {
    channels: usize,
    /// The ring holds the longest delay plus one frame.
    line: Line,
    delay: usize,
    /// The delay taking over in a crossfade, and the one asked for.
    next: usize,
    want: usize,
    fade: Ramp,
    fading: bool,
    feedback: Ramp,
    level: Ramp,
    send: Ramp,
}

impl Echo {
    /// An echo at `sr` for 1 or 2 interleaved channels whose delay can be up
    /// to `max_delay` frames; its memory is set up here. It starts with that
    /// delay, feedback 0, level 1 and send 0 (out).
    pub fn new(sr: u32, channels: usize, max_delay: usize) -> Result<Self> {
        let n = ramp_len(sample_rate(sr)?);
        let channels = fx_channels(channels)?;
        require(
            (1..=1 << 26).contains(&max_delay),
            "max_delay",
            max_delay as f64,
            "between 1 and 2^26 frames",
        )?;
        Ok(Self {
            channels,
            line: Line::new(max_delay + 1, channels),
            delay: max_delay,
            next: max_delay,
            want: max_delay,
            fade: Ramp::new(0.0, n),
            fading: false,
            feedback: Ramp::new(0.0, n),
            level: Ramp::new(1.0, n),
            send: Ramp::new(0.0, n),
        })
    }

    /// The longest delay, in frames.
    pub fn max_delay(&self) -> usize {
        self.line.len() - 1
    }

    /// The delay heard now (the old one until a crossfade ends), in frames.
    pub fn delay(&self) -> usize {
        self.delay
    }

    /// Sets the delay to `frames` (1 to the longest): a crossfade from the old
    /// delay over the glide, or at once while the line is silent.
    pub fn set_delay(&mut self, frames: usize) -> Result<()> {
        require(
            (1..self.line.len()).contains(&frames),
            "frames",
            frames as f64,
            "between 1 and the echo's longest delay",
        )?;
        self.want = frames;
        if self.line.silent() {
            (self.delay, self.next, self.fading) = (frames, frames, false);
            self.fade.reset(0.0);
        } else if !self.fading {
            self.aim();
        }
        Ok(())
    }

    /// Sets the feedback (0 to [`MAX_FEEDBACK`]); it glides.
    pub fn set_feedback(&mut self, g: f64) -> Result<()> {
        self.feedback.set(feedback_value(g)?);
        Ok(())
    }

    /// Sets the level of the repeats (0 to 1); it glides.
    pub fn set_level(&mut self, v: f64) -> Result<()> {
        glide_unit(&mut self.level, "level", v)
    }

    /// Sets the send, what of the input enters the delay line (0 to 1); it glides.
    pub fn set_send(&mut self, v: f64) -> Result<()> {
        glide_unit(&mut self.send, "send", v)
    }

    /// Ends every glide and crossfade at once.
    pub fn snap(&mut self) {
        for r in [&mut self.feedback, &mut self.level, &mut self.send] {
            r.snap();
        }
        (self.delay, self.next, self.fading) = (self.want, self.want, false);
        self.fade.reset(0.0);
    }

    /// Silences the delay line (the controls keep their values; glides end).
    pub fn reset(&mut self) {
        self.line.clear();
        self.snap();
    }

    /// Nothing to compute: the line is silent, the send rests at 0 and no glide runs.
    pub fn idle(&self) -> bool {
        self.line.silent()
            && self.send.steady()
            && self.send.value() == 0.0
            && self.feedback.steady()
            && self.level.steady()
            && !self.fading
    }

    fn aim(&mut self) {
        if self.want != self.delay {
            (self.next, self.fading) = (self.want, true);
            self.fade.reset(0.0);
            self.fade.set(1.0);
        }
    }

    /// Adds the repeats of `x` (interleaved) to `out` (as long as `x`). While
    /// idle it adds nothing and only counts the frames, which gives the same
    /// state as computing them.
    pub fn add(&mut self, x: &[f64], out: &mut [f64]) -> Result<()> {
        let ch = self.channels;
        let n = frames_out(x, out, ch)?;
        if self.idle() {
            self.line.skip(n);
            return Ok(());
        }
        for (xf, of) in x.chunks_exact(ch).zip(out.chunks_exact_mut(ch)) {
            let t = if self.fading {
                self.fade.next_value()
            } else {
                0.0
            };
            let g = self.feedback.next_value();
            let lv = self.level.next_value();
            let s = self.send.next_value();
            let ring = self.line.ring;
            let (rd, rn, wr) = (ring.back(self.delay), ring.back(self.next), ring.here());
            let mem = &mut self.line.mem;
            let mut silent = true;
            for c in 0..ch {
                let old = mem[rd + c];
                let r = if self.fading {
                    old + t * (mem[rn + c] - old)
                } else {
                    old
                };
                let w = flush(s * xf[c] + g * r);
                silent &= w == 0.0;
                mem[wr + c] = w;
                let wet = lv * r;
                if wet != 0.0 {
                    of[c] += wet;
                }
            }
            self.line.advance(silent);
            if self.fading && self.fade.steady() {
                (self.delay, self.fading) = (self.next, false);
                self.aim();
            }
        }
        Ok(())
    }
}

/// A reverb: the input (its two channels summed) goes through four allpasses
/// that spread it, then into a feedback delay network of eight delay lines
/// whose outputs are mixed by a Householder reflection `I − (2/8)·11ᵀ` (which
/// keeps their energy exactly: `mix:REVERB-HOUSEHOLDER`) and fed back, each
/// line through a gain that makes the tail fall by 60 dB in the time set and a
/// one-pole low-pass at [`REVERB_DAMP_HZ`] (the high end fades sooner). Every
/// gain in the loop is below 1, so the tail always dies away (`mix:REVERB-STABLE`).
/// The left and right outputs are two orthogonal mixes of the lines, taken as
/// they leave them. In the low and mid bands the tail has about the energy of
/// what entered it at every time setting; the high band fades sooner in a long
/// tail, as in a room (`mix:REVERB-LEVEL`). That level correction is applied
/// to what enters the reverb, so a new time changes how fast the tail already
/// in its lines falls, never its level (`mix:REVERB-TIME-CHANGE`).
#[derive(Clone, Debug)]
pub struct Reverb {
    channels: usize,
    sr: f64,
    mem: Box<[f64]>,
    lines: [Ring; 8],
    diffusers: [Ring; 4],
    damp: f64,
    lp: [f64; 8],
    gains: [Ramp; 8],
    norm: Ramp,
    level: Ramp,
    send: Ramp,
    quiet: Quiet,
}

impl Reverb {
    /// A reverb at `sr` for 1 or 2 interleaved channels; its memory is set up
    /// here. It starts with a 2 s tail, level 1 and send 0 (out). `sr` is at
    /// most [`FX_MAX_SR`].
    pub fn new(sr: u32, channels: usize) -> Result<Self> {
        let rate = fx_rate(sr)?;
        let channels = fx_channels(channels)?;
        let n = ramp_len(rate);
        let scale = |base: usize| ((base as f64 * rate / 48_000.0).round() as usize).max(1);
        let mut at = 0;
        let mut ring = |base: usize| {
            let len = scale(base);
            at += len;
            Ring {
                at: at - len,
                len,
                ch: 1,
                pos: 0,
            }
        };
        let lines = REVERB_LINES.map(&mut ring);
        let diffusers = REVERB_DIFFUSERS.map(&mut ring);
        let longest = lines
            .iter()
            .chain(&diffusers)
            .map(|r| r.len)
            .max()
            .unwrap_or(1);
        let mut rev = Self {
            channels,
            sr: rate,
            mem: vec![0.0; at].into_boxed_slice(),
            lines,
            diffusers,
            damp: exp2(-std::f64::consts::TAU * REVERB_DAMP_HZ / rate * std::f64::consts::LOG2_E),
            lp: [0.0; 8],
            gains: [Ramp::new(0.0, n); 8],
            norm: Ramp::new(0.0, n),
            level: Ramp::new(1.0, n),
            send: Ramp::new(0.0, n),
            quiet: Quiet::new(longest),
        };
        rev.set_time(2.0)?;
        rev.snap();
        Ok(rev)
    }

    /// Sets the time the tail takes to fall by 60 dB (at low frequencies), in
    /// seconds ([`REVERB_MIN_SECONDS`] to [`REVERB_MAX_SECONDS`]); the gains glide there.
    pub fn set_time(&mut self, seconds: f64) -> Result<()> {
        let t = within(
            "seconds",
            seconds,
            REVERB_MIN_SECONDS,
            REVERB_MAX_SECONDS,
            "between REVERB_MIN_SECONDS (0.01) and REVERB_MAX_SECONDS (60)",
        )?;
        let frames = t * self.sr;
        let mut kept = 0.0;
        for (g, line) in self.gains.iter_mut().zip(&self.lines) {
            let v = exp2(-LOG2_1000 * line.len as f64 / frames);
            g.set(v);
            kept += v * v;
        }
        // Each pass through the lines keeps about the mean of the gains' squares of the energy, so
        // the tail's energy is about 1 / (1 − that) times that of its first pass: this evens it out.
        // It scales what enters (only the new sound's tail), never the tail already in the lines.
        self.norm.set((1.0 - kept / 8.0).sqrt() * REVERB_CAL);
        Ok(())
    }

    /// Sets the level of the tail (0 to 1); it glides.
    pub fn set_level(&mut self, v: f64) -> Result<()> {
        glide_unit(&mut self.level, "level", v)
    }

    /// Sets the send, what of the input enters the reverb (0 to 1); it glides.
    pub fn set_send(&mut self, v: f64) -> Result<()> {
        glide_unit(&mut self.send, "send", v)
    }

    /// Ends every glide at once.
    pub fn snap(&mut self) {
        self.gains.iter_mut().for_each(Ramp::snap);
        for r in [&mut self.norm, &mut self.level, &mut self.send] {
            r.snap();
        }
    }

    /// Silences the reverb's memory (the controls keep their values; glides end).
    pub fn reset(&mut self) {
        self.quiet.clear(&mut self.mem);
        self.lp = [0.0; 8];
        self.snap();
    }

    /// Nothing to compute: the memory is silent, the send rests at 0 and no glide runs.
    pub fn idle(&self) -> bool {
        self.quiet.silent()
            && self.send.steady()
            && self.send.value() == 0.0
            && self.gains.iter().all(Ramp::steady)
            && self.norm.steady()
            && self.level.steady()
    }

    /// `n` frames at rest: only the places in the rings move.
    fn skip(&mut self, n: usize) {
        for r in self.lines.iter_mut().chain(&mut self.diffusers) {
            r.skip(n);
        }
        self.quiet.rest(n);
    }

    /// Adds the tail of `x` (interleaved) to `out` (as long as `x`). While
    /// idle it adds nothing and only counts the frames.
    pub fn add(&mut self, x: &[f64], out: &mut [f64]) -> Result<()> {
        let ch = self.channels;
        let n = frames_out(x, out, ch)?;
        if self.idle() {
            self.skip(n);
            return Ok(());
        }
        let mem = &mut self.mem;
        for (xf, of) in x.chunks_exact(ch).zip(out.chunks_exact_mut(ch)) {
            let s = self.send.next_value() * self.norm.next_value();
            let lv = self.level.next_value();
            let mut u = s * if ch == 2 {
                0.5 * (xf[0] + xf[1])
            } else {
                xf[0]
            };
            let mut silent = true;
            // The input allpasses: v = u + g·v(n − M), y = v(n − M) − g·v.
            for d in &mut self.diffusers {
                let old = d.peek(mem);
                let v = flush(u + DIFFUSE_GAIN * old);
                silent &= v == 0.0;
                d.swap(mem, v);
                u = old - DIFFUSE_GAIN * v;
            }
            // The lines' outputs, each through its gain and the damping low-pass.
            let mut c = [0.0; 8];
            let mut sum = 0.0;
            let (mut left, mut right) = (0.0, 0.0);
            for i in 0..8 {
                let a = self.lines[i].peek(mem);
                left += LEFT[i] * a;
                right += RIGHT[i] * a;
                let b = self.gains[i].next_value() * a;
                let y = flush(b + self.damp * (self.lp[i] - b));
                self.lp[i] = y;
                c[i] = y;
                sum += y;
            }
            // Mixed by the Householder reflection, fed back with the input.
            let h = sum * 0.25;
            for i in 0..8 {
                let w = flush(c[i] - h + SIDE * INTO[i] * u);
                silent &= w == 0.0;
                self.lines[i].swap(mem, w);
            }
            self.quiet.note(silent);
            let wet = [lv * SIDE * left, lv * SIDE * right];
            for (o, w) in of.iter_mut().zip(wet) {
                if w != 0.0 {
                    *o += w;
                }
            }
        }
        Ok(())
    }
}

/// A flanger: the sound plus a copy of itself delayed by
/// [`FLANGER_MIN_SECONDS`] to [`FLANGER_MAX_SECONDS`], with feedback. The delay
/// sweeps evenly in pitch up and down once a period (a triangle), so the comb of
/// notches moves through the spectrum; the sweep's place is counted as an
/// anchor plus frames times its speed, never summed step by step. The delayed
/// copy is read between frames by straight-line interpolation, whose weights
/// are never negative, so the feedback never adds energy (`mix:FEEDBACK-BOUNDED`).
/// What it adds is `mix · (delayed − input)`: at mix ½ dry and delayed in equal
/// parts, the deepest notches.
#[derive(Clone, Debug)]
pub struct Flanger {
    channels: usize,
    line: Line,
    /// The longest delay, in frames.
    max: f64,
    /// The sweep: its place is the fraction of `anchor + count · step`.
    anchor: f64,
    count: u64,
    step: f64,
    feedback: Ramp,
    mix: Ramp,
    send: Ramp,
}

impl Flanger {
    /// A flanger at `sr` for 1 or 2 interleaved channels, sweeping once every
    /// second, with feedback 0, mix 0 and send 0 (out). `sr` is at most
    /// [`FX_MAX_SR`].
    pub fn new(sr: u32, channels: usize) -> Result<Self> {
        let rate = fx_rate(sr)?;
        let channels = fx_channels(channels)?;
        let n = ramp_len(rate);
        let max = FLANGER_MAX_SECONDS * rate;
        Ok(Self {
            channels,
            line: Line::new(max.ceil() as usize + 2, channels),
            max,
            anchor: 0.0,
            count: 0,
            step: 1.0 / rate,
            feedback: Ramp::new(0.0, n),
            mix: Ramp::new(0.0, n),
            send: Ramp::new(0.0, n),
        })
    }

    /// Sets the sweep's period, in frames (finite, at least 1): the sweep goes
    /// on from where it is, at the new speed.
    pub fn set_period(&mut self, frames: f64) -> Result<()> {
        require(
            frames.is_finite() && frames >= 1.0,
            "frames",
            frames,
            "a finite number of at least 1",
        )?;
        self.anchor = self.phase();
        self.count = 0;
        self.step = 1.0 / frames;
        Ok(())
    }

    /// Sets the feedback (0 to [`MAX_FEEDBACK`]); it glides.
    pub fn set_feedback(&mut self, g: f64) -> Result<()> {
        self.feedback.set(feedback_value(g)?);
        Ok(())
    }

    /// Sets the mix, the share of the delayed copy in the output (0 to ½); it glides.
    pub fn set_mix(&mut self, v: f64) -> Result<()> {
        self.mix
            .set(within("mix", v, 0.0, 0.5, "between 0 and 0.5")?);
        Ok(())
    }

    /// Sets the send, what of the input enters the delay line (0 to 1); it glides.
    pub fn set_send(&mut self, v: f64) -> Result<()> {
        glide_unit(&mut self.send, "send", v)
    }

    /// Ends every glide at once.
    pub fn snap(&mut self) {
        for r in [&mut self.feedback, &mut self.mix, &mut self.send] {
            r.snap();
        }
    }

    /// Silences the delay line and starts the sweep at its foot (the controls keep their values).
    pub fn reset(&mut self) {
        self.line.clear();
        (self.anchor, self.count) = (0.0, 0);
        self.snap();
    }

    /// The sweep's place in its period, 0 to 1.
    fn phase(&self) -> f64 {
        let p = self.anchor + self.count as f64 * self.step;
        p - p.floor()
    }

    /// Where the comb is: 0 at the longest delay (the notches lowest), 1 at
    /// the shortest (highest), along a triangle over the period.
    pub fn sweep(&self) -> f64 {
        1.0 - (2.0 * self.phase() - 1.0).abs()
    }

    /// Nothing to compute: the line is silent, the send and the mix rest at 0
    /// and no glide runs.
    pub fn idle(&self) -> bool {
        self.line.silent()
            && self.send.steady()
            && self.send.value() == 0.0
            && self.mix.steady()
            && self.mix.value() == 0.0
            && self.feedback.steady()
    }

    /// `n` frames at rest: the place in the ring and the sweep move.
    fn skip(&mut self, n: usize) {
        self.line.skip(n);
        self.count += n as u64;
    }

    /// Adds `mix · (delayed − x)` to `out` (as long as `x`). While idle it adds
    /// nothing; the sweep moves on all the same.
    pub fn add(&mut self, x: &[f64], out: &mut [f64]) -> Result<()> {
        let ch = self.channels;
        let n = frames_out(x, out, ch)?;
        if self.idle() {
            self.skip(n);
            return Ok(());
        }
        for (xf, of) in x.chunks_exact(ch).zip(out.chunks_exact_mut(ch)) {
            let d = self.max * exp2(self.sweep() * FLANGER_LOG2_RANGE);
            let k = d.floor();
            let f = d - k;
            let k = k as usize;
            let g = self.feedback.next_value();
            let m = self.mix.next_value();
            let s = self.send.next_value();
            let ring = self.line.ring;
            let (ra, rb, wr) = (ring.back(k), ring.back(k + 1), ring.here());
            let mem = &mut self.line.mem;
            let mut silent = true;
            for c in 0..ch {
                let a = mem[ra + c];
                let wet = a + f * (mem[rb + c] - a);
                let w = flush(s * xf[c] + g * wet);
                silent &= w == 0.0;
                mem[wr + c] = w;
                let add = m * (wet - xf[c]);
                if add != 0.0 {
                    of[c] += add;
                }
            }
            self.line.advance(silent);
            self.count += 1;
        }
        Ok(())
    }
}

/// The effects unit of the DJ desk: one effect at a time (echo, reverb or
/// flanger), its time in beats of the desk's tempo, an amount, and On. The
/// effect chosen is engaged while On is on and the unit has power; the others
/// are out, and an echo's repeats or a reverb's tail ring out after it leaves.
/// Time and amount belong to the effect chosen (one that leaves keeps its own,
/// so its tail rings out as it was); a newly chosen effect takes the unit's
/// present time and amount. Amount 0 to 1 sets:
///
/// * echo: the repeats' level (the amount) and the feedback, [`ECHO_FEEDBACK`]
///   times the amount; delay [`echo_delay`]`(time, bpm)`;
/// * reverb: the tail's level (the amount); the tail falls by 60 dB in
///   [`REVERB_TAIL_PER_BEAT`] times the time;
/// * flanger: the mix (half the amount) and the feedback, [`FLANGER_FEEDBACK`]
///   times the amount; one sweep in [`FLANGER_SWEEP_PER_BEAT`] times the time.
///
/// With every effect out and at rest, the output is the input, bit for bit.
#[derive(Clone, Debug)]
pub struct FxUnit {
    sr: u32,
    channels: usize,
    effect: Effect,
    beats: [f64; 3],
    amount: [f64; 3],
    bpm: f64,
    engaged: bool,
    power: bool,
    echo: Echo,
    reverb: Reverb,
    flanger: Flanger,
    x: Box<[f64]>,
}

impl FxUnit {
    /// An effects unit at `sr` for 1 or 2 interleaved channels: echo, half a
    /// beat, amount ½, 120 BPM, On off, with power. Its memory (the echo's
    /// longest delay, 2 beats at 40 BPM: 3 s) is set up here.
    pub fn new(sr: u32, channels: usize) -> Result<Self> {
        fx_rate(sr)?;
        let longest = echo_delay(FX_MAX_BEATS, FX_MIN_BPM, sr)?;
        let mut unit = Self {
            sr,
            channels: fx_channels(channels)?,
            effect: Effect::Echo,
            beats: [0.5; 3],
            amount: [0.5; 3],
            bpm: 120.0,
            engaged: false,
            power: true,
            echo: Echo::new(sr, channels, longest)?,
            reverb: Reverb::new(sr, channels)?,
            flanger: Flanger::new(sr, channels)?,
            x: vec![0.0; BLOCK_FRAMES * channels].into_boxed_slice(),
        };
        for e in Effect::ALL {
            unit.apply(e)?;
        }
        unit.snap();
        Ok(unit)
    }

    /// The effect chosen.
    pub fn effect(&self) -> Effect {
        self.effect
    }

    /// Chooses the effect: it takes the present time and amount, and comes in
    /// if On is on, while the one before goes out.
    pub fn set_effect(&mut self, effect: Effect) -> Result<()> {
        if effect == self.effect {
            return Ok(());
        }
        let (old, new) = (self.effect.index(), effect.index());
        (self.beats[new], self.amount[new]) = (self.beats[old], self.amount[old]);
        let before = self.effect;
        self.effect = effect;
        self.apply(before)?;
        self.apply(effect)
    }

    /// Sets the time of the effect chosen, in beats ([`FX_MIN_BEATS`] to [`FX_MAX_BEATS`]).
    pub fn set_beats(&mut self, beats: f64) -> Result<()> {
        self.beats[self.effect.index()] =
            within("beats", beats, FX_MIN_BEATS, FX_MAX_BEATS, BEATS)?;
        self.apply(self.effect)
    }

    /// Sets the desk's tempo ([`FX_MIN_BPM`] to [`FX_MAX_BPM`]): every effect keeps time with it.
    pub fn set_bpm(&mut self, bpm: f64) -> Result<()> {
        let bpm = within("bpm", bpm, FX_MIN_BPM, FX_MAX_BPM, BPM)?;
        if bpm != self.bpm {
            self.bpm = bpm;
            for e in Effect::ALL {
                self.apply(e)?;
            }
        }
        Ok(())
    }

    /// Sets the amount of the effect chosen (0 to 1); an amount too small to hear (below
    /// [`FLUSH_BELOW`]) is 0, so that the effects never send out subnormal numbers.
    pub fn set_amount(&mut self, amount: f64) -> Result<()> {
        self.amount[self.effect.index()] = flush(unit_value("amount", amount)?);
        self.apply(self.effect)
    }

    /// On: the effect chosen comes in (true) or goes out (false).
    pub fn set_engaged(&mut self, on: bool) -> Result<()> {
        self.engaged = on;
        self.apply(self.effect)
    }

    /// Power: without it every effect goes out, as with On off (the engine
    /// switches a block off this way, so that its tail stops growing).
    pub fn set_power(&mut self, on: bool) -> Result<()> {
        self.power = on;
        self.apply(self.effect)
    }

    /// Where the flanger's comb is (0 to 1; see [`Flanger::sweep`]).
    pub fn sweep(&self) -> f64 {
        self.flanger.sweep()
    }

    /// Every effect is out and at rest: the output is the input.
    pub fn idle(&self) -> bool {
        self.echo.idle() && self.reverb.idle() && self.flanger.idle()
    }

    /// Ends every glide at once (a new unit, before its first block).
    pub fn snap(&mut self) {
        self.echo.snap();
        self.reverb.snap();
        self.flanger.snap();
    }

    /// Silences every effect's memory (the controls keep their values).
    pub fn reset(&mut self) {
        self.echo.reset();
        self.reverb.reset();
        self.flanger.reset();
    }

    /// Sends the controls of effect `e` to it.
    fn apply(&mut self, e: Effect) -> Result<()> {
        let i = e.index();
        let (beats, amount) = (self.beats[i], self.amount[i]);
        let open = if e == self.effect && self.engaged && self.power {
            1.0
        } else {
            0.0
        };
        let seconds = beats * 60.0 / self.bpm;
        match e {
            Effect::Echo => {
                self.echo.set_delay(echo_delay(beats, self.bpm, self.sr)?)?;
                self.echo.set_feedback(ECHO_FEEDBACK * amount)?;
                self.echo.set_level(amount)?;
                self.echo.set_send(open)
            }
            Effect::Reverb => {
                self.reverb.set_time(REVERB_TAIL_PER_BEAT * seconds)?;
                self.reverb.set_level(amount)?;
                self.reverb.set_send(open)
            }
            Effect::Flanger => {
                self.flanger
                    .set_period(FLANGER_SWEEP_PER_BEAT * seconds * f64::from(self.sr))?;
                self.flanger.set_feedback(FLANGER_FEEDBACK * amount)?;
                self.flanger.set_mix(0.5 * amount * open)?;
                self.flanger.set_send(open)
            }
        }
    }

    /// Runs the unit over the interleaved buffer `buf` in place: the input
    /// plus what every effect that is not at rest adds.
    pub fn process(&mut self, buf: &mut [f64]) -> Result<()> {
        let ch = self.channels;
        frames("buf", buf.len(), ch)?;
        if self.idle() {
            let n = buf.len() / ch;
            self.echo.line.skip(n);
            self.reverb.skip(n);
            self.flanger.skip(n);
            return Ok(());
        }
        for chunk in buf.chunks_mut(BLOCK_FRAMES * ch) {
            let x = &mut self.x[..chunk.len()];
            x.copy_from_slice(chunk);
            self.echo.add(x, chunk)?;
            self.reverb.add(x, chunk)?;
            self.flanger.add(x, chunk)?;
        }
        Ok(())
    }
}

/// The whole buffer `x` (1 or 2 interleaved channels) through an [`FxUnit`]
/// with `effect` engaged from the first frame (every glide ended), at `bpm`,
/// with time `beats` and amount `amount`, in blocks of [`BLOCK_FRAMES`]. The
/// result is as long as `x`: a tail that goes on after it is not included.
pub fn fx_unit(
    x: &[f64],
    channels: usize,
    sr: u32,
    effect: &str,
    bpm: f64,
    beats: f64,
    amount: f64,
) -> Result<Vec<f64>> {
    let effect = Effect::from_name(effect)?;
    let mut unit = FxUnit::new(sr, channels)?;
    unit.set_bpm(bpm)?;
    unit.set_effect(effect)?;
    unit.set_beats(beats)?;
    unit.set_amount(amount)?;
    unit.set_engaged(true)?;
    unit.snap();
    let mut y = x.to_vec();
    in_blocks(&mut y, channels, |b| unit.process(b))?;
    Ok(y)
}

/// [`fx_unit`] with the echo.
pub fn echo(
    x: &[f64],
    channels: usize,
    sr: u32,
    bpm: f64,
    beats: f64,
    amount: f64,
) -> Result<Vec<f64>> {
    fx_unit(x, channels, sr, "echo", bpm, beats, amount)
}

/// [`fx_unit`] with the reverb.
pub fn reverb(
    x: &[f64],
    channels: usize,
    sr: u32,
    bpm: f64,
    beats: f64,
    amount: f64,
) -> Result<Vec<f64>> {
    fx_unit(x, channels, sr, "reverb", bpm, beats, amount)
}

/// [`fx_unit`] with the flanger.
pub fn flanger(
    x: &[f64],
    channels: usize,
    sr: u32,
    bpm: f64,
    beats: f64,
    amount: f64,
) -> Result<Vec<f64>> {
    fx_unit(x, channels, sr, "flanger", bpm, beats, amount)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exp2_matches_the_library_closely_and_is_exact_on_whole_numbers() {
        let mut worst: f64 = 0.0;
        for i in -40_000..40_000 {
            let x = i as f64 * 0.025_37;
            let (a, b) = (exp2(x), x.exp2());
            worst = worst.max(((a - b) / b).abs());
        }
        assert!(worst < 1e-15, "{worst:e}");
        for k in -1021..1024 {
            assert_eq!(exp2(k as f64), (k as f64).exp2(), "{k}");
        }
        assert_eq!(
            (exp2(-1e9), exp2(f64::NAN), exp2(2000.0)),
            (0.0, 0.0, f64::INFINITY)
        );
        // Up to just under 1024 (where k rounds to 1024), finite and as close.
        for x in [1014.8, 1023.0, 1023.4999, 1023.5, 1023.7, 1023.999999] {
            let (a, b) = (exp2(x), x.exp2());
            assert!(
                a.is_finite() && ((a - b) / b).abs() < 1e-15,
                "{x}: {a:e} against {b:e}"
            );
        }
    }

    #[test]
    fn beat_fractions_and_repeats() {
        assert_eq!(beat_frames(0.25, 128.0, 48_000).unwrap(), 5625.0);
        assert_eq!(echo_delay(0.75, 128.0, 48_000).unwrap(), 16_875);
        assert_eq!(echo_delay(0.25, 124.0, 48_000).unwrap(), 5806); // 5806.45…
        assert_eq!(
            echo_delay(FX_MAX_BEATS, FX_MIN_BPM, 48_000).unwrap(),
            144_000
        );
        assert_eq!(echo_repeats(ECHO_FEEDBACK, -90.0).unwrap(), 21);
        assert_eq!(echo_repeats(0.0, -90.0).unwrap(), 1);
        assert_eq!(echo_repeats(0.1, -20.0).unwrap(), 1);
        assert!(echo_repeats(1.0, -90.0).is_err() && echo_repeats(0.5, 0.0).is_err());
        assert!(
            beat_frames(3.0, 120.0, 48_000).is_err() && beat_frames(1.0, 20.0, 48_000).is_err()
        );
        assert_eq!(Effect::from_name("reverb").unwrap(), Effect::Reverb);
        assert!(Effect::from_name("chorus").is_err() && Effect::from_index(3).is_none());
    }

    #[test]
    fn an_echo_repeats_an_impulse_on_the_beat_by_the_feedback() {
        let d = echo_delay(0.25, 128.0, 8000).unwrap(); // 937.5 → 938
        let mut x = vec![0.0; 8 * d];
        x[0] = 1.0;
        let y = echo(&x, 1, 8000, 128.0, 0.25, 0.8).unwrap();
        let g = ECHO_FEEDBACK * 0.8;
        for (i, v) in y.iter().enumerate() {
            let want = if i == 0 {
                1.0
            } else if i % d == 0 {
                0.8 * g.powi((i / d - 1) as i32)
            } else {
                0.0
            };
            assert!((v - want).abs() <= 1e-15, "frame {i}: {v} against {want}");
        }
    }

    #[test]
    fn out_and_at_rest_the_unit_passes_its_input_bit_for_bit() {
        let x: Vec<f64> = (0..4000)
            .map(|i| ((i * 37 % 101) as f64 - 50.0) / 60.0)
            .collect();
        let mut u = FxUnit::new(8000, 2).unwrap();
        let mut y = x.clone();
        u.process(&mut y).unwrap();
        assert!(y.iter().zip(&x).all(|(a, b)| a.to_bits() == b.to_bits()));
        assert!(u.idle());
        let neg = [-0.0, -0.0];
        let mut z = neg;
        u.process(&mut z).unwrap();
        assert!(z.iter().all(|v| v.to_bits() == (-0.0f64).to_bits()));
        for e in Effect::ALL {
            assert_eq!(
                fx_unit(&x, 2, 8000, e.name(), 120.0, 0.5, 0.0).unwrap(),
                x,
                "{e:?} at amount 0"
            );
        }
    }
}
