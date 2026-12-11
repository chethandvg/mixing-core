// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! Keeping the key while the tempo changes: a real-time time stretch.
//!
//! The method of Driedger, Müller and Ewert (2014), as a stream:
//!
//! 1. **Split** the sound into a harmonic and a percussive part by median
//!    filtering (Fitzgerald 2010): an STFT of 2048 frames with hop 512 (at
//!    44.1 and 48 kHz), medians over 11 frames in time and 11 bins in
//!    frequency, one binary mask for all channels from their summed magnitudes.
//!    The percussive part is the input minus the harmonic part.
//! 2. **Harmonic part:** a phase vocoder with identity phase locking (Laroche
//!    and Dolson 1999), frames of 4096 with synthesis hop 1024, one phase
//!    rotation per peak region applied to every channel, so the stereo image
//!    stays whole. The peak's phase advance comes from all channels, each
//!    weighted by its power (the angle of the sum of `X · conj(X_prev)`), so
//!    channels that cancel in their sum (R = −L) keep their pitch too.
//! 3. **Percussive part:** overlap-add of short frames (512, hop 256).
//! 4. **Level:** the output is scaled so that its energy over 4097 frames
//!    follows the input's at the matching time (gain within 0.5 to 2).
//!
//! What this crate adds for sharp beats (`mix:KEYLOCK-TRANSIENTS`):
//!
//! * **Onsets** are found in the input above 1 kHz, by a rise of its energy
//!   over blocks of 64 frames: 6 dB over the mean of the eight blocks before,
//!   and 1.8 dB over the most that any 64 frames held in the 35 ms before, so
//!   that a low bright bass, whose harmonics pulse once per period (up to
//!   35 ms, a bass down to 29 Hz), gives no onsets. The hold and the gap are
//!   whole blocks spanning at least 35 ms at every sample rate (25 blocks,
//!   36.3 ms, at 44.1 kHz; 27 blocks, 36.0 ms, at 48 kHz). The percussive part
//!   above 1 kHz must carry at least 1/1000 (−30 dB) of the block's whole
//!   energy, and onsets are at least 35 ms apart (energy-based detection,
//!   Bello et al. 2005). Not in the percussive part itself: the split's pre-echo there
//!   would place them early.
//! * **No doubled attacks:** around each onset the overlap-add's analysis hop
//!   equals its synthesis hop for the percussive part above 1 kHz, so the
//!   attack is copied unchanged instead of being summed from frames read at
//!   different places (the transient handling of Grofit and Lavner 2008). The
//!   small timing difference this leaves is moved into the frames before and
//!   after (at most 5 ms), and it is zero at the onset itself, so beats stay on
//!   time. Below 1 kHz the percussive part stays lined up with the harmonic
//!   part, whose pre-echo from the split it cancels.
//! * **Phase reset at onsets** in the phase vocoder (after Röbel 2003): in the
//!   frame nearest an onset, every peak region whose power at least doubled
//!   since the last frame takes the input's own phases, so a new note or the
//!   body of a kick starts in phase with its attack; in the frame on the
//!   onset's other side, such a region does so only where its phase stays
//!   within a quarter turn of the first frame's (`ω·|ha − hs| ≤ π/2`, so less
//!   of the spectrum the further the rate is from 1). Steady sounds keep their
//!   phase continuity.
//!
//! The stage plays a held track: it reads the input it needs ahead of the
//! position it plays (see [`KeyLockTiming`]), from a source that hands out the
//! next frames in order.

mod fft;
mod ring;

use crate::{
    BLOCK_FRAMES, BUTTERWORTH_Q, Biquad, FLUSH_BELOW, Result, channel_count, frames, require,
    sample_rate, within,
};
use fft::{Bin, Fft, hann};
use ring::{Ring, TimeMap};

/// The slowest tempo the stage plays: half speed.
pub const KEYLOCK_MIN_RATE: f64 = 0.5;
/// The fastest tempo the stage plays: double speed.
pub const KEYLOCK_MAX_RATE: f64 = 2.0;
/// The highest sample rate the stage accepts, in Hz.
pub const KEYLOCK_MAX_SR: u32 = 384_000;

/// Medians run over `2·HALF + 1` frames or bins.
const HALF: usize = 5;
const MEDIAN: usize = 2 * HALF + 1;
/// A phase-vocoder peak is louder than this many bins on each side.
const REACH: usize = 2;
/// Heavy units of work (a split frame or a phase-vocoder frame) done ahead of
/// need in one call once the sound runs, so the cost of a block stays even
/// (a block needs 0.4 to 0.6 of one on average). During the start delay a
/// call does its share of the start-up work instead (`Sizes::start_units`).
const WORK_AHEAD: usize = 1;
/// Onset: the input's energy above `LOCK_ABOVE_HZ` in a block (64 frames at
/// 44.1 and 48 kHz) exceeds this many times the mean of the blocks before it
/// (6 dB) ...
const ONSET_RISE: f64 = 4.0;
/// ... over this many blocks ...
const ONSET_HISTORY: usize = 8;
/// ... and a mean square of at least this (−60 dBFS) ...
const ONSET_FLOOR: f64 = 1e-6;
/// ... carrying at least this share of the block's whole energy (−30 dB),
/// so that a quiet shimmer under sustained sound is no onset ...
const ONSET_SHARE: f64 = 1e-3;
/// ... at least this many times (1.8 dB) the most energy any 64 frames held
/// in the last `Sizes::hold` blocks: a bass's harmonics above 1 kHz pulse once
/// per period, and a pulse is no onset when the one a period before was about
/// as loud (1.5 rather than 2 keeps a closed hat a sixteenth after an open
/// hat, whose tail is in the hold; measured on the beat loop) ...
const ONSET_OVER_HELD: f64 = 1.5;
/// ... blocks that span at least this long (s): the period of a 29 Hz bass;
/// an onset also comes at least this long after the last one
/// (`Sizes::hold` counts the blocks) ...
const ONSET_HOLD_S: f64 = 0.035;
/// ... which are at most this many: a block is 64 frames times the power of
/// two nearest to `sr / 44100`, so `sr / block` is below `44100·√2 / 64` and
/// `0.035 · sr / block` below 34.1.
const HOLD_MAX: usize = 35;
/// The most onsets that can wait between detection and use.
const ONSETS: usize = 256;
/// A phase-vocoder peak region takes the input's phases at an onset when its
/// power at least doubled since the last frame.
const RESET_RISE: f32 = 2.0;
/// The second reset frame of an onset resets a region only where its phase
/// stays within this of the first's (a quarter turn).
const RESET_TURN: f64 = std::f64::consts::FRAC_PI_2;
/// The ramp before and after an onset lock spans at most this many frames.
const RAMP_FRAMES: usize = 4;
/// The onset lock moves only the percussive part above this frequency (Hz),
/// where a doubled attack is heard as comb filtering; below it the
/// percussive part stays lined up with the harmonic part, whose pre-echo it
/// cancels.
const LOCK_ABOVE_HZ: f64 = 1000.0;
/// Input samples are clamped to this (180 dB above full scale), so that no sum
/// in the stage's 32-bit spectra can overflow.
const SAMPLE_LIMIT: f64 = 1e9;

/// The frame sizes at one sample rate: those of 44.1 kHz times the power of
/// two nearest to `sr / 44100` (so 48 kHz uses the same sizes).
#[derive(Clone, Copy, Debug)]
struct Sizes {
    split_n: usize,
    split_hop: usize,
    pv_n: usize,
    pv_hop: usize,
    ola_n: usize,
    ola_hop: usize,
    level_half: usize,
    block: usize,
    /// The onset hold and gap in blocks: `ceil(ONSET_HOLD_S · sr / block)`.
    hold: usize,
    lead: usize,
    start: usize,
    guard: usize,
    attack: usize,
    step: f64,
    max_dev: f64,
}

impl Sizes {
    fn new(sr: f64) -> Self {
        let shift = (sr / 44_100.0).log2().round() as i32;
        let s = |base: usize| {
            if shift >= 0 {
                base << shift
            } else {
                base >> -shift
            }
        };
        Self {
            split_n: s(2048),
            split_hop: s(512),
            pv_n: s(4096),
            pv_hop: s(1024),
            ola_n: s(512),
            ola_hop: s(256),
            level_half: s(2048),
            block: s(64),
            hold: (ONSET_HOLD_S * sr / s(64) as f64).ceil() as usize,
            lead: s(512),
            start: s(2048),
            guard: s(64),
            attack: s(256),
            step: s(32) as f64,
            max_dev: (0.005 * sr).round(),
        }
    }

    /// Input frames the onset lock looks ahead of an overlap-add frame.
    fn horizon(&self, rate: f64) -> f64 {
        (RAMP_FRAMES * self.ola_hop) as f64 * rate
            + (self.ola_n / 2 + self.attack + self.guard) as f64
    }

    /// The most input frames the stage reads beyond the position it plays at
    /// the end of a call, at `rate`; an upper bound.
    fn lookahead(&self, rate: f64) -> usize {
        let (half_p, half_o) = ((self.pv_n / 2) as f64, (self.ola_n / 2) as f64);
        let ahead = (self.lead + self.level_half) as f64;
        // The input position of the last frame each branch may plan.
        let pv = (ahead + half_p + 1.0) * rate + 1.0 + half_p + self.pv_hop as f64;
        let ola = (ahead + half_o + 1.0) * rate + self.horizon(rate) + 2.0 * self.block as f64;
        // The split's medians and windows beyond the harmonic part it finishes.
        let split = (self.split_n + (HALF + 2) * self.split_hop) as f64;
        (pv.max(ola + self.max_dev) + split).ceil() as usize
    }

    /// Heavy units of work after a reset before the first 128 frames of sound
    /// at `rate`: the phase-vocoder frames that finish them, and the split
    /// frames that finish the harmonic part the last of those reads (the
    /// overlap-add and the onsets need less). 28 at rate 1 at 44.1 and 48 kHz;
    /// the tests check it against the stage's own count.
    fn start_units(&self, rate: f64) -> usize {
        let (lh, half_p, ph) = (
            self.level_half as i64,
            (self.pv_n / 2) as i64,
            self.pv_hop as i64,
        );
        let (half_s, sh) = ((self.split_n / 2) as i64, self.split_hop as i64);
        let up = |v: i64, d: i64| (v + d - 1).div_euclid(d);
        // As `reset` and `pv_step`: frame m finishes up to (m + 1)·ph − half_p.
        let m_first = (-lh - half_p).div_euclid(ph) + 1;
        let m_last = up(BLOCK_FRAMES as i64 + lh + half_p - ph, ph);
        // Its centre, and the split frame k that finishes the harmonic part
        // to its end: (k − HALF + 1)·sh − half_s.
        let a = (m_last as f64 * ph as f64 * rate).round() as i64;
        let k_first = -(half_s / sh) + 1;
        let k_last = up(a + half_p + half_s - sh, sh) + HALF as i64;
        (m_last - m_first + 1 + k_last - k_first + 1) as usize
    }

    /// Output frames after a call before which a rate change takes effect: the
    /// furthest frame the planning of a call may have reached, rounded up.
    fn control_delay(&self) -> usize {
        let half_o = self.ola_n / 2;
        let ola_reach = RAMP_FRAMES * self.ola_hop
            + 2 * (half_o + self.attack + self.guard)
            + self.attack
            + half_o;
        let ola_reach = ola_reach + 2 * self.max_dev as usize;
        let reach = self.lead + self.level_half + 2 + (self.pv_n / 2).max(half_o + ola_reach);
        reach.div_ceil(self.ola_hop) * self.ola_hop + self.ola_hop
    }
}

/// When the stage's sound comes, and how far ahead it reads.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct KeyLockTiming {
    /// After a reset the stage gives this many frames of silence while it
    /// starts up; the next frame plays input frame 0. 2048 at 44.1 and 48 kHz.
    pub start_frames: usize,
    /// The most input frames the stage has read beyond the input position it
    /// plays, at a steady rate (an upper bound; `mix:KEYLOCK-LOOKAHEAD`).
    /// Right after the rate falls, what was read at the old rate can stay
    /// beyond the new rate's bound for a while (up to the old rate's bound,
    /// falling as the track plays). Size a read-ahead buffer by
    /// `key_lock_timing(sr, KEYLOCK_MAX_RATE)`, which bounds every case:
    /// 17 923 frames at 48 kHz.
    pub lookahead_frames: usize,
    /// A rate set between two calls applies from this many output frames
    /// after the end of the first call, rounded up to a whole hop of the
    /// overlap-add: so the sound does not depend on how the stream is cut
    /// into blocks.
    pub rate_change_frames: usize,
}

/// The timing of a stage at sample rate `sr` playing at `rate`.
pub fn key_lock_timing(sr: u32, rate: f64) -> Result<KeyLockTiming> {
    let z = Sizes::new(keylock_sr(sr)?);
    let rate = rate_arg(rate)?;
    Ok(KeyLockTiming {
        start_frames: z.start,
        lookahead_frames: z.lookahead(rate),
        rate_change_frames: z.control_delay(),
    })
}

fn keylock_sr(sr: u32) -> Result<f64> {
    require(
        sr <= KEYLOCK_MAX_SR,
        "sr",
        sr as f64,
        "at most KEYLOCK_MAX_SR (384000)",
    )?;
    sample_rate(sr)
}

fn rate_arg(rate: f64) -> Result<f64> {
    within(
        "rate",
        rate,
        KEYLOCK_MIN_RATE,
        KEYLOCK_MAX_RATE,
        "between KEYLOCK_MIN_RATE (0.5) and KEYLOCK_MAX_RATE (2)",
    )
}

/// Inserts `v` into the sorted `win[..*n]`.
fn sorted_insert(win: &mut [f32], n: &mut usize, v: f32) {
    let at = win[..*n].partition_point(|w| w.total_cmp(&v).is_lt());
    win.copy_within(at..*n, at + 1);
    win[at] = v;
    *n += 1;
}

/// Removes one `v` from the sorted `win[..*n]` (it must be there).
fn sorted_remove(win: &mut [f32], n: &mut usize, v: f32) {
    let at = win[..*n].partition_point(|w| w.total_cmp(&v).is_lt());
    win.copy_within(at + 1..*n, at);
    *n -= 1;
}

/// Replaces one `old` in the sorted `win` by `new`, keeping it sorted: only
/// the values between the two places move.
fn sorted_replace(win: &mut [f32], old: f32, new: f32) {
    let mut i = win.partition_point(|w| w.total_cmp(&old).is_lt());
    if new.total_cmp(&old).is_gt() {
        while i + 1 < win.len() && win[i + 1].total_cmp(&new).is_lt() {
            win[i] = win[i + 1];
            i += 1;
        }
    } else {
        while i > 0 && win[i - 1].total_cmp(&new).is_gt() {
            win[i] = win[i - 1];
            i -= 1;
        }
    }
    win[i] = new;
}

/// Medians of `vals` over the windows `[i − HALF, i + HALF]` cut short at the
/// ends (the upper middle of an even window), into `out`. The window is kept
/// sorted: each step removes one value and inserts one.
fn sliding_median(vals: &[f32], out: &mut [f32]) {
    let len = vals.len();
    let (mut win, mut n) = ([0.0f32; MEDIAN + 1], 0);
    for &v in &vals[..(HALF + 1).min(len)] {
        sorted_insert(&mut win, &mut n, v);
    }
    for i in 0..len {
        out[i] = win[n / 2];
        match (i + HALF + 1 < len, i >= HALF) {
            (true, true) => sorted_replace(&mut win[..n], vals[i - HALF], vals[i + HALF + 1]),
            (true, false) => sorted_insert(&mut win, &mut n, vals[i + HALF + 1]),
            (false, true) => sorted_remove(&mut win, &mut n, vals[i - HALF]),
            (false, false) => {}
        }
    }
}

/// `p` wrapped into `[−π, π]`.
fn princarg(p: f64) -> f64 {
    p - std::f64::consts::TAU * (p / std::f64::consts::TAU).round()
}

/// `v` moved towards `to` by at most `step`.
fn toward(v: f64, to: f64, step: f64) -> f64 {
    v + (to - v).clamp(-step, step)
}

/// The overlap-add frames from `q0` to `q1` copy the input with one offset
/// `c` (input position minus output frame), so an attack inside is unchanged.
#[derive(Clone, Copy, Debug)]
struct Lock {
    c: f64,
    q0: i64,
    q1: i64,
}

/// What one step of work did.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Step {
    Done,
    Light,
    Heavy,
}

/// The real-time key-keeping stage: plays a held track at a tempo from 0.5 to
/// 2 times with its pitch kept. Set up by [`new`](Self::new), which allocates
/// everything; [`render`](Self::render) then allocates nothing, takes no lock
/// and handles no text, for blocks of any size (the engine's are 128 frames),
/// and its output does not depend on how the stream is cut into blocks
/// (`mix:KEYLOCK-REALTIME`).
///
/// ```
/// use mixing_core::{BLOCK_FRAMES, KeyLock};
///
/// // A 440 Hz stereo tone played 8 % faster, its key kept.
/// let mut stage = KeyLock::new(48_000, 2)?;
/// stage.set_rate(1.08)?;
/// let mut t = 0u64;
/// let mut tone = |buf: &mut [f64]| {
///     for frame in buf.chunks_exact_mut(2) {
///         let v = 0.5 * (std::f64::consts::TAU * 440.0 * t as f64 / 48_000.0).sin();
///         frame.fill(v);
///         t += 1;
///     }
/// };
/// let mut block = vec![0.0; 2 * BLOCK_FRAMES];
/// for _ in 0..40 {
///     stage.render(&mut tone, &mut block)?; // the first 2048 frames are the start delay
/// }
/// assert!(block.iter().any(|v| v.abs() > 0.1));
/// # Ok::<(), mixing_core::MixError>(())
/// ```
pub struct KeyLock {
    ch: usize,
    z: Sizes,
    map: TimeMap,
    transients: bool,
    transients_next: bool,
    /// The next output frame to give, counted from the first sound (the
    /// start delay runs from `−start` to 0).
    j: i64,

    // Input: samples and their energy per frame.
    x: Vec<Ring<f32>>,
    ex: Ring<f64>,
    in_hi: i64,
    pull: Vec<f64>,

    // The split.
    fft_s: Fft,
    win_s: Vec<f32>,
    /// Spectra of the frames waiting for their mask: 8 slots × channels × bins.
    spec: Vec<Bin>,
    /// Summed magnitudes of the last 16 frames.
    mags: Vec<f32>,
    /// Per bin, the sorted magnitudes of the last 11 frames.
    sorted: Vec<f32>,
    fmed: Vec<f32>,
    frame_s: Vec<f32>,
    h: Vec<Ring<f32>>,
    /// The percussive part above `LOCK_ABOVE_HZ`, final before `ph_hi`.
    ph: Vec<Ring<f32>>,
    hp: Biquad,
    /// The high-pass filters' memory: the percussive part's for each channel,
    /// then the input's.
    hp_state: Vec<[f64; 2]>,
    ph_hi: i64,
    k_first: i64,
    k_next: i64,
    /// The harmonic part is final before this input frame.
    h_final: i64,

    // Onsets.
    /// Onsets are known before this input frame; the block from here is
    /// being filled: the input's energy above `LOCK_ABOVE_HZ` per frame (the
    /// frames of the block before where this one's are not yet), and the
    /// block's percussive energy above it and whole energy.
    od_hi: i64,
    od_e: Vec<f64>,
    od_perc: f64,
    od_whole: f64,
    /// The energy of the last 64 frames above `LOCK_ABOVE_HZ` (a running
    /// sum), its most in this block, and its most in each of the last
    /// `Sizes::hold` blocks (the first `hold` places).
    od_run: f64,
    od_peak: f64,
    od_held: [f64; HOLD_MAX],
    od_hist: [f64; ONSET_HISTORY],
    od_blocks: i64,
    od_last: i64,
    onsets: [i64; ONSETS],
    on_hi: usize,
    on_pv: usize,
    on_ola: usize,

    // The phase vocoder.
    fft_p: Fft,
    win_p: Vec<f32>,
    /// Every channel's spectrum of this frame.
    pspec: Vec<Bin>,
    frame_p: Vec<f32>,
    /// Every channel's spectrum of the last frame, before its rotation.
    pprev: Vec<Bin>,
    rot: Vec<f32>,
    prev_rot: Vec<f32>,
    power: Vec<f32>,
    prev_power: Vec<f32>,
    peaks: Vec<usize>,
    prev_a: Option<i64>,
    pv_plan: Option<i64>,
    m_next: i64,
    pv: Vec<Ring<f32>>,
    pv_final: i64,

    // The overlap-add.
    win_o: Vec<f32>,
    frame_o: Vec<f32>,
    frame_h: Vec<f32>,
    ola: Vec<Ring<f32>>,
    q_next: i64,
    ola_final: i64,
    dev: f64,
    lock: Option<Lock>,

    // The sum and the level.
    ey: Ring<f64>,
    y_final: i64,
    sy: f64,
    sx: f64,
    sx_at: i64,
    level_at: i64,
}

impl KeyLock {
    /// A stage for interleaved audio of `channels` channels at `sr` Hz
    /// (8 to 384 kHz), at rate 1, with the onset handling on. All memory is
    /// set up here: about 1.9 MB for stereo at 44.1 or 48 kHz, FFT plans and
    /// scratch included (measured natively at 48 kHz: 1 936 680 bytes in 72
    /// allocations).
    pub fn new(sr: u32, channels: usize) -> Result<Self> {
        let z = Sizes::new(keylock_sr(sr)?);
        let ch = channel_count(channels)?;
        let in_cap = z.lookahead(KEYLOCK_MAX_RATE)
            + z.level_half
            + z.max_dev as usize
            + z.ola_n
            + z.split_n
            + 4 * BLOCK_FRAMES;
        let out_cap = 2 * BLOCK_FRAMES + z.lead + 2 * z.level_half + 2 * z.pv_n + z.ola_n;
        let (ks, kp) = (z.split_n / 2 + 1, z.pv_n / 2 + 1);
        let rings = |cap: usize| (0..ch).map(|_| Ring::new(cap)).collect::<Vec<_>>();
        let mut s = Self {
            ch,
            z,
            map: TimeMap::new(1.0),
            transients: true,
            transients_next: true,
            j: 0,
            x: rings(in_cap),
            ex: Ring::new(in_cap),
            in_hi: 0,
            pull: vec![0.0; BLOCK_FRAMES * ch],
            fft_s: Fft::new(z.split_n),
            win_s: hann(z.split_n),
            spec: vec![Bin::default(); 8 * ch * ks],
            mags: vec![0.0; 16 * ks],
            sorted: vec![0.0; MEDIAN * ks],
            fmed: vec![0.0; ks],
            frame_s: vec![0.0; z.split_n],
            h: rings(in_cap),
            ph: rings(in_cap),
            hp: Biquad::highpass(f64::from(sr), LOCK_ABOVE_HZ, BUTTERWORTH_Q)?,
            hp_state: vec![[0.0; 2]; 2 * ch],
            ph_hi: 0,
            k_first: 0,
            k_next: 0,
            h_final: 0,
            od_hi: 0,
            od_e: vec![0.0; z.block],
            od_perc: 0.0,
            od_whole: 0.0,
            od_run: 0.0,
            od_peak: 0.0,
            od_held: [0.0; HOLD_MAX],
            od_hist: [0.0; ONSET_HISTORY],
            od_blocks: 0,
            od_last: 0,
            onsets: [0; ONSETS],
            on_hi: 0,
            on_pv: 0,
            on_ola: 0,
            fft_p: Fft::new(z.pv_n),
            win_p: hann(z.pv_n),
            pspec: vec![Bin::default(); ch * kp],
            frame_p: vec![0.0; z.pv_n],
            pprev: vec![Bin::default(); ch * kp],
            rot: vec![0.0; kp],
            prev_rot: vec![0.0; kp],
            power: vec![0.0; kp],
            prev_power: vec![0.0; kp],
            peaks: Vec::with_capacity(kp),
            prev_a: None,
            pv_plan: None,
            m_next: 0,
            pv: rings(out_cap),
            pv_final: 0,
            win_o: hann(z.ola_n),
            frame_o: vec![0.0; z.ola_n],
            frame_h: vec![0.0; z.ola_n],
            ola: rings(out_cap),
            q_next: 0,
            ola_final: 0,
            dev: 0.0,
            lock: None,
            ey: Ring::new(out_cap),
            y_final: 0,
            sy: 0.0,
            sx: 0.0,
            sx_at: 0,
            level_at: i64::MIN,
        };
        s.reset();
        Ok(s)
    }

    /// Starts again from nothing: the next frames are the start delay, then
    /// the sound of the input from the source's next frame on. The rate stays;
    /// a pending change of the onset handling takes effect.
    pub fn reset(&mut self) {
        let z = self.z;
        self.map.reset(self.map.newest_rate());
        self.transients = self.transients_next;
        self.j = -(z.start as i64);
        for r in self.x.iter_mut().chain(&mut self.h).chain(&mut self.ph) {
            r.clear_all();
        }
        for r in self.pv.iter_mut().chain(&mut self.ola) {
            r.clear_all();
        }
        self.ex.clear_all();
        self.ey.clear_all();
        self.in_hi = 0;
        // The first split frame is the first that reaches input frame 0.
        let (sn, sh) = (z.split_n as i64, z.split_hop as i64);
        self.k_first = -(sn / 2 / sh) + 1;
        self.k_next = self.k_first;
        // Before input frame 0 everything is silence: the split's frames that
        // reach back there leave nothing that is read (every read of the
        // harmonic part starts at frame 0).
        self.h_final = self.k_first * sh - sn / 2;
        self.ph_hi = 0;
        self.hp_state.fill([0.0; 2]);
        self.sorted.fill(0.0);
        self.mags.fill(0.0);
        (self.od_hi, self.od_perc, self.od_whole) = (0, 0.0, 0.0);
        self.od_e.fill(0.0);
        (self.od_run, self.od_peak) = (0.0, 0.0);
        self.od_held = [0.0; HOLD_MAX];
        self.od_hist = [0.0; ONSET_HISTORY];
        self.od_blocks = 0;
        self.od_last = i64::MIN / 2;
        (self.on_hi, self.on_pv, self.on_ola) = (0, 0, 0);
        // The first frames of each branch are those that reach the first
        // output frame the level match reads.
        let lh = z.level_half as i64;
        let (pn, ph) = (z.pv_n as i64, z.pv_hop as i64);
        self.m_next = (-lh - pn / 2).div_euclid(ph) + 1;
        self.pv_final = self.m_next * ph - pn / 2;
        let (on, oh) = (z.ola_n as i64, z.ola_hop as i64);
        self.q_next = (-lh - on / 2).div_euclid(oh) + 1;
        self.ola_final = self.q_next * oh - on / 2;
        self.y_final = self.pv_final.min(self.ola_final);
        self.pprev.fill(Bin::default());
        for v in [
            &mut self.rot,
            &mut self.prev_rot,
            &mut self.power,
            &mut self.prev_power,
        ] {
            v.fill(0.0);
        }
        (self.prev_a, self.pv_plan) = (None, None);
        (self.dev, self.lock) = (0.0, None);
        (self.sy, self.sx, self.sx_at, self.level_at) = (0.0, 0.0, 0, i64::MIN);
    }

    /// The tempo: 1.08 plays 8 % faster with the same pitch. Before the first
    /// [`render`](Self::render) after a reset it applies from the start;
    /// later, from [`KeyLockTiming::rate_change_frames`] after the last call.
    pub fn set_rate(&mut self, rate: f64) -> Result<()> {
        let rate = rate_arg(rate)?;
        let hop = self.z.ola_hop as i64;
        let at = (self.j + self.z.control_delay() as i64).div_euclid(hop) * hop + hop;
        self.map.set_rate(at, rate);
        Ok(())
    }

    /// The last rate set.
    pub fn rate(&self) -> f64 {
        self.map.newest_rate()
    }

    /// Switches the onset handling (on by default). Off, the stage is the
    /// method of the trial's prototype. Before the first render after a reset
    /// it applies at once; later, from the next reset.
    pub fn set_transients(&mut self, on: bool) {
        self.transients_next = on;
        if self.j == -(self.z.start as i64) && self.in_hi == 0 {
            self.transients = on;
        }
    }

    /// Whether the onset handling is on now.
    pub fn transients(&self) -> bool {
        self.transients
    }

    /// The channel count.
    pub fn channels(&self) -> usize {
        self.ch
    }

    /// The timing at this sample rate and the last rate set (its look-ahead
    /// bound holds once that rate has played a while; see
    /// [`KeyLockTiming::lookahead_frames`]).
    pub fn timing(&self) -> KeyLockTiming {
        KeyLockTiming {
            start_frames: self.z.start,
            lookahead_frames: self.z.lookahead(self.rate()),
            rate_change_frames: self.z.control_delay(),
        }
    }

    /// The input position the next output frame plays, in input frames since
    /// the reset: whole frames and the fraction in `[0, 1)`. Negative during
    /// the start delay.
    pub fn position(&self) -> (i64, f64) {
        self.map.head(self.j)
    }

    /// Input frames taken from the source since the reset.
    pub fn pulled(&self) -> u64 {
        self.in_hi as u64
    }

    /// Onsets found in the input since the reset (a diagnostic).
    pub fn onsets_found(&self) -> u64 {
        self.on_hi as u64
    }

    /// The input frames of the last onsets found (at most 256), oldest first
    /// (a diagnostic; allocates nothing).
    pub fn recent_onsets(&self) -> impl Iterator<Item = i64> + '_ {
        (self.on_hi.saturating_sub(ONSETS)..self.on_hi).map(|i| self.onsets[i % ONSETS])
    }

    /// Fills the interleaved buffer `out` with the next frames of the
    /// stretched sound. `source` is called whenever the stage needs more
    /// input, with an interleaved buffer to fill with the next frames in order
    /// (it comes in zeroed; what is left zero is silence). Non-finite input
    /// samples are taken as 0, and samples beyond ±1e9 (180 dB above full
    /// scale) as ±1e9, so that the output stays finite.
    pub fn render<F: FnMut(&mut [f64])>(&mut self, mut source: F, out: &mut [f64]) -> Result<()> {
        let ch = self.ch;
        frames("out", out.len(), ch)?;
        for chunk in out.chunks_mut(BLOCK_FRAMES * ch) {
            let (from, end) = (self.j, self.j + (chunk.len() / ch) as i64);
            if end > 0 {
                while self.step(&mut source, end) != Step::Done {}
            }
            self.emit(chunk, from);
            self.j = end;
        }
        // During the start delay, a call does its share of the start-up work,
        // spread evenly over the delay: 2 units per 128 frames at rates up to
        // 1.5 at 44.1 and 48 kHz, 3 above.
        let cap = if self.j <= 0 {
            let z = self.z;
            (z.start_units(self.map.rate_at(0)) * (out.len() / ch)).div_ceil(z.start)
        } else {
            WORK_AHEAD
        };
        let mut heavy = 0;
        while heavy < cap {
            match self.step(&mut source, self.j + self.z.lead as i64) {
                Step::Done => break,
                Step::Heavy => heavy += 1,
                Step::Light => {}
            }
        }
        self.map.forget_before(self.j);
        Ok(())
    }

    /// One unit of work towards giving every output frame before `goal`.
    fn step<F: FnMut(&mut [f64])>(&mut self, src: &mut F, goal: i64) -> Step {
        let z = self.z;
        let need_y = goal + z.level_half as i64;
        if self.y_final >= need_y {
            return Step::Done;
        }
        if self.pv_final < need_y {
            let a = match self.pv_plan {
                Some(a) => a,
                None => {
                    let a = self.map.pos(self.m_next * z.pv_hop as i64).round() as i64;
                    self.pv_plan = Some(a);
                    a
                }
            };
            let half = (z.pv_n / 2) as i64;
            if self.h_final < a + half || self.od_hi < a + z.pv_hop as i64 {
                self.split_step(src);
            } else {
                self.pv_step(a);
                self.pv_plan = None;
                self.finish_y();
            }
            return Step::Heavy;
        }
        let s = self.q_next * z.ola_hop as i64;
        let (n, r) = (self.map.pos(s), self.map.rate_at(s));
        let need_h = n + z.max_dev + (z.ola_n / 2) as f64 + 1.0;
        let need_od = n + z.horizon(r) + 1.0;
        if (self.h_final as f64) < need_h || (self.od_hi as f64) < need_od {
            self.split_step(src);
            return Step::Heavy;
        }
        let d = self.deviation(s, n, r);
        self.ola_step(s, n.round() as i64, (n + d).round() as i64);
        self.finish_y();
        Step::Light
    }

    /// Reads input from the source up to (not including) frame `upto`.
    fn pull_to<F: FnMut(&mut [f64])>(&mut self, src: &mut F, upto: i64) {
        let ch = self.ch;
        while self.in_hi < upto {
            let n = ((upto - self.in_hi) as usize).min(BLOCK_FRAMES);
            let buf = &mut self.pull[..n * ch];
            buf.fill(0.0);
            src(buf);
            for (f, frame) in buf.chunks_exact(ch).enumerate() {
                let t = self.in_hi + f as i64;
                let mut e = 0.0;
                for (c, &v) in frame.iter().enumerate() {
                    // Clamped before the cast: a finite f64 beyond the f32
                    // range would become infinite.
                    let v = if v.is_finite() {
                        v.clamp(-SAMPLE_LIMIT, SAMPLE_LIMIT) as f32
                    } else {
                        0.0
                    };
                    self.x[c].set(t, v);
                    e += f64::from(v) * f64::from(v);
                }
                self.ex.set(t, e);
            }
            self.in_hi += n as i64;
        }
    }

    /// One frame of the split: the spectrum of the newest frame, then the mask
    /// and the harmonic part of the frame five hops back, then onsets.
    fn split_step<F: FnMut(&mut [f64])>(&mut self, src: &mut F) {
        let (z, ch) = (self.z, self.ch);
        let (n, hop) = (z.split_n, z.split_hop as i64);
        let kb = n / 2 + 1;
        let k = self.k_next;
        let c = k * hop;
        self.pull_to(src, c + (n / 2) as i64);
        let slot = (k & 7) as usize;
        let mslot = (k & 15) as usize;
        self.mags[mslot * kb..(mslot + 1) * kb].fill(0.0);
        for chan in 0..ch {
            self.x[chan].read(c - (n / 2) as i64, 0, &mut self.frame_s);
            for (v, w) in self.frame_s.iter_mut().zip(&self.win_s) {
                *v *= w;
            }
            let at = (slot * ch + chan) * kb;
            let spec = &mut self.spec[at..at + kb];
            self.fft_s.forward(&mut self.frame_s, spec);
            for (m, s) in self.mags[mslot * kb..(mslot + 1) * kb]
                .iter_mut()
                .zip(spec.iter())
            {
                *m += s.norm_sqr().sqrt();
            }
        }
        // Time medians: frame k − 11 leaves each bin's window, frame k enters.
        let old = k - MEDIAN as i64;
        let oslot = (old & 15) as usize;
        for b in 0..kb {
            let out = if old >= self.k_first {
                self.mags[oslot * kb + b]
            } else {
                0.0
            };
            let win = &mut self.sorted[b * MEDIAN..(b + 1) * MEDIAN];
            sorted_replace(win, out, self.mags[mslot * kb + b]);
        }
        self.k_next += 1;
        let km = k - HALF as i64;
        if km < self.k_first {
            return;
        }
        // Mask frame km: harmonic where the time median is at least the
        // frequency median.
        let kmslot = (km & 15) as usize;
        sliding_median(&self.mags[kmslot * kb..(kmslot + 1) * kb], &mut self.fmed);
        let cm = km * hop;
        let start = cm - (n / 2) as i64;
        let new = cm + (n / 2) as i64 - hop;
        let sslot = (km & 7) as usize;
        // The synthesis window's gain (mix:HANN-OLA) and the inverse's 1/n.
        let g = 2.0 / 3.0 / n as f32;
        for chan in 0..ch {
            let at = (sslot * ch + chan) * kb;
            for b in 0..kb {
                if self.sorted[b * MEDIAN + HALF] < self.fmed[b] {
                    self.spec[at + b] = Bin::default();
                }
            }
            self.fft_s
                .inverse(&mut self.spec[at..at + kb], &mut self.frame_s);
            for (v, w) in self.frame_s.iter_mut().zip(&self.win_s) {
                *v *= w * g;
            }
            self.h[chan].clear(new, hop as usize);
            self.h[chan].add(start, &self.frame_s);
        }
        self.h_final = cm + hop - (n / 2) as i64;
        self.find_onsets();
    }

    /// The percussive sample of channel `c` at input frame `t`.
    fn perc(&self, c: usize, t: i64) -> f32 {
        let x = if t >= 0 { self.x[c].at(t) } else { 0.0 };
        let h = if t >= 0 { self.h[c].at(t) } else { 0.0 };
        x - h
    }

    /// The high band of the percussive part (for the onset lock), and onset
    /// detection, frame by frame as far as the harmonic part is final.
    ///
    /// Onsets are found in the input's own band above `LOCK_ABOVE_HZ`: the
    /// percussive part is the input minus a harmonic part that its frames
    /// smear up to half a split frame ahead of each attack, so a rise there
    /// comes early (by 12 to 30 ms for a snare or an open hat, measured).
    /// The percussive part only gates: it must carry `ONSET_SHARE` of the
    /// block's whole energy. The running sum of the last 64 frames' energy
    /// keeps the most any 64 frames held, wherever the blocks cut them: a
    /// bass's pulse that a block boundary splits in two is still held whole.
    fn find_onsets(&mut self) {
        let (ch, b) = (self.ch, self.z.block);
        while self.ph_hi < self.h_final {
            let t = self.ph_hi;
            let (mut e_in, mut e_perc) = (0.0, 0.0);
            for c in 0..ch {
                let p = f64::from(self.perc(c, t));
                let p = self.hp.tick(&mut self.hp_state[c], p);
                self.ph[c].set(t, p as f32);
                e_perc += p * p;
                let v = self
                    .hp
                    .tick(&mut self.hp_state[ch + c], f64::from(self.x[c].at(t)));
                e_in += v * v;
            }
            if t % BLOCK_FRAMES as i64 == 0 {
                for v in self.hp_state.iter_mut().flatten() {
                    if v.abs() < FLUSH_BELOW {
                        *v = 0.0;
                    }
                }
            }
            let f = (t - self.od_hi) as usize;
            // od_e[f] still holds frame t − 64.
            self.od_run += e_in - self.od_e[f];
            self.od_peak = self.od_peak.max(self.od_run);
            self.od_e[f] = e_in;
            self.od_perc += e_perc;
            self.od_whole += self.ex.at(t);
            self.ph_hi += 1;
            if f + 1 == b {
                self.onset_block();
            }
        }
    }

    /// Decides whether the block just filled holds an onset.
    fn onset_block(&mut self) {
        let b = self.z.block;
        let e: f64 = self.od_e.iter().sum();
        // The running sum is exactly this block's again (no drift).
        self.od_run = e;
        let peak = self.od_e.iter().fold(0.0f64, |m, &v| m.max(v));
        let mean = self.od_hist.iter().sum::<f64>() / ONSET_HISTORY as f64;
        let hold = self.z.hold;
        let held = self.od_held[..hold].iter().fold(0.0f64, |m, &v| m.max(v));
        if e > ONSET_RISE * mean
            && e > ONSET_OVER_HELD * held
            && e > ONSET_FLOOR * b as f64
            && self.od_perc >= ONSET_SHARE * self.od_whole
            && self.od_blocks - self.od_last >= hold as i64
        {
            let first = self
                .od_e
                .iter()
                .position(|&v| v >= 0.25 * peak)
                .unwrap_or(0);
            if self.on_hi - self.on_pv.min(self.on_ola) < ONSETS {
                self.onsets[self.on_hi % ONSETS] = self.od_hi + first as i64;
                self.on_hi += 1;
            }
            self.od_last = self.od_blocks;
        }
        self.od_hist[(self.od_blocks as usize) % ONSET_HISTORY] = e;
        self.od_held[(self.od_blocks as usize) % hold] = self.od_peak.max(e);
        self.od_peak = 0.0;
        self.od_blocks += 1;
        self.od_hi += b as i64;
        (self.od_perc, self.od_whole) = (0.0, 0.0);
    }

    fn onset(&self, i: usize) -> Option<i64> {
        (i < self.on_hi).then(|| self.onsets[i % ONSETS])
    }

    /// One phase-vocoder frame of the harmonic part, centred at input frame
    /// `a`, into the output at frame `m · hop`.
    fn pv_step(&mut self, a: i64) {
        let (z, ch) = (self.z, self.ch);
        let (n, hs) = (z.pv_n, z.pv_hop);
        let kb = n / 2 + 1;
        let half = (n / 2) as i64;
        let s = self.m_next * hs as i64;
        for chan in 0..ch {
            self.h[chan].read(a - half, 0, &mut self.frame_p);
            for (v, w) in self.frame_p.iter_mut().zip(&self.win_p) {
                *v *= w;
            }
            let at = chan * kb;
            self.fft_p
                .forward(&mut self.frame_p, &mut self.pspec[at..at + kb]);
        }
        for b in 0..kb {
            self.power[b] = (0..ch).map(|c| self.pspec[c * kb + b].norm_sqr()).sum();
        }
        self.peaks.clear();
        for (b, &p) in self.power.iter().enumerate() {
            let (lo, hi) = (b.saturating_sub(REACH), (b + REACH + 1).min(kb));
            if p > 0.0 && (lo..hi).all(|j| j == b || p > self.power[j]) {
                self.peaks.push(b);
            }
        }
        // Reset frames. The frame nearest an onset resets every peak region
        // whose power at least doubled. The frame on the onset's other side
        // resets such a region only where it stays within RESET_TURN of the
        // first: frames taken as they are, a hop of `ha` apart and laid `hs`
        // apart, differ in phase by ω·|ha − hs|, which grows with the rate.
        let ha = self
            .prev_a
            .map_or(hs as f64, |pa| ((a - pa) as f64).max(1.0));
        while self
            .onset(self.on_pv)
            .is_some_and(|t| (t as f64) <= a as f64 - ha)
        {
            self.on_pv += 1;
        }
        let (mut near, mut next, mut i) = (false, false, self.on_pv);
        while let Some(t) = self.onset(i).filter(|&t| (t as f64) <= a as f64 + ha) {
            let d = (t - a) as f64;
            if d > -ha / 2.0 && d <= ha / 2.0 {
                near = true;
            } else {
                next = true;
            }
            i += 1;
        }
        let (near, next) = (self.transients && near, self.transients && next);
        let reset_below = if near {
            f64::INFINITY
        } else if next {
            RESET_TURN / (ha - hs as f64).abs().max(1e-9)
        } else {
            -1.0
        };
        if self.peaks.is_empty() {
            self.rot.fill(0.0);
            self.pprev.copy_from_slice(&self.pspec);
        }
        let mut start = 0;
        for i in 0..self.peaks.len() {
            let p = self.peaks[i];
            let omega = std::f64::consts::TAU * p as f64 / n as f64;
            let reset = omega <= reset_below && self.power[p] >= RESET_RISE * self.prev_power[p];
            let r = match self.prev_a {
                Some(_) if !reset => {
                    // The phase advance since the last frame from every channel,
                    // each weighted by its power: the angle of the sum over the
                    // channels of X · conj(X of the last frame). The phase of
                    // the channels' sum would fail where they cancel (R = −L).
                    // Only at the peaks: the arc tangent is the costly part.
                    let sum: Bin = (0..ch)
                        .map(|c| self.pspec[c * kb + p] * self.pprev[c * kb + p].conj())
                        .sum();
                    let adv = f64::from(sum.im.atan2(sum.re));
                    let dev = princarg(adv - omega * ha);
                    let turn = (omega + dev / ha) * hs as f64 - adv;
                    princarg(f64::from(self.prev_rot[p]) + turn) as f32
                }
                _ => 0.0,
            };
            let end = match self.peaks.get(i + 1) {
                Some(&q) => (p + 1..q)
                    .min_by(|&u, &v| self.power[u].total_cmp(&self.power[v]))
                    .unwrap_or(p),
                None => kb - 1,
            };
            self.rot[start..=end].fill(r);
            // Keep this region's spectra for the next frame (its peak, the
            // only bin read above, is done with), then turn them.
            let turn = Bin::new(r.cos(), r.sin());
            for chan in 0..ch {
                let at = chan * kb;
                for b in at + start..=at + end {
                    let v = self.pspec[b];
                    self.pprev[b] = v;
                    self.pspec[b] = v * turn;
                }
            }
            start = end + 1;
        }
        let new = s + half - hs as i64;
        // The synthesis window's gain (mix:HANN-OLA) and the inverse's 1/n.
        let g = 2.0 / 3.0 / n as f32;
        for chan in 0..ch {
            let at = chan * kb;
            self.fft_p
                .inverse(&mut self.pspec[at..at + kb], &mut self.frame_p);
            for (v, w) in self.frame_p.iter_mut().zip(&self.win_p) {
                *v *= w * g;
            }
            self.pv[chan].clear(new, hs);
            self.pv[chan].add(s - half, &self.frame_p);
        }
        std::mem::swap(&mut self.rot, &mut self.prev_rot);
        std::mem::swap(&mut self.power, &mut self.prev_power);
        self.prev_a = Some(a);
        self.m_next += 1;
        self.pv_final = s + hs as i64 - half;
    }

    /// The offset of the overlap-add frame at output frame `s` from its input
    /// position `n` (at rate `r`): 0, except around onsets, where it holds the
    /// frames' offset constant (the onset lock) and ramps to and from it.
    fn deviation(&mut self, s: i64, n: f64, r: f64) -> f64 {
        let z = self.z;
        let hop = z.ola_hop as f64;
        let half = (z.ola_n / 2) as f64;
        let q = self.q_next;
        let attack = z.attack as f64;
        let horizon = n + z.horizon(r);
        // Take in the onsets that have come within reach.
        while let Some(t) = self.onset(self.on_ola).filter(|&t| (t as f64) < horizon) {
            let t = t as f64;
            if !self.transients {
                self.on_ola += 1;
                continue;
            }
            match self.lock {
                Some(l) if q <= l.q1 => {
                    // Extend the lock over this onset with the same offset, if
                    // its frames join on and the drift stays small.
                    let q0 = ((t - z.guard as f64 - half - l.c) / hop).floor() as i64 + 1;
                    let q1 = ((t + attack + half - l.c) / hop).ceil() as i64 - 1;
                    if q1 <= l.q1 {
                        self.on_ola += 1;
                    } else if q0 <= l.q1 + 1 && self.lock_drift(q1, l.c) <= z.max_dev {
                        self.lock = Some(Lock { q1, ..l });
                        self.on_ola += 1;
                    } else {
                        break;
                    }
                }
                _ => {
                    let o = s as f64 + (t - n) / r;
                    let c = t - o;
                    let q0 = ((o - z.guard as f64 - half) / hop).floor() as i64 + 1;
                    let q1 = ((o + attack + half) / hop).ceil() as i64 - 1;
                    let ok = self.lock_drift(q0.max(q), c) <= z.max_dev
                        && self.lock_drift(q1, c) <= z.max_dev;
                    self.lock = ok.then_some(Lock {
                        c,
                        q0: q0.max(q),
                        q1,
                    });
                    self.on_ola += 1;
                }
            }
        }
        let free = toward(self.dev, 0.0, z.step);
        self.dev = match self.lock {
            Some(l) if q >= l.q0 && q <= l.q1 => s as f64 + l.c - n,
            Some(l) if q < l.q0 => {
                let target = (l.q0 as f64 * hop) + l.c - self.map.pos(l.q0 * z.ola_hop as i64);
                let room = z.step * (l.q0 - q) as f64;
                free.clamp(target - room, target + room)
            }
            _ => free,
        };
        self.dev
    }

    /// How far the frame `q` of a lock with offset `c` lies from the map.
    fn lock_drift(&mut self, q: i64, c: f64) -> f64 {
        let s = q * self.z.ola_hop as i64;
        (s as f64 + c - self.map.pos(s)).abs()
    }

    /// One overlap-add frame of the percussive part into the output at frame
    /// `s`: below `LOCK_ABOVE_HZ` read at input frame `a`, above it at `al`
    /// (the onset lock's position).
    fn ola_step(&mut self, s: i64, a: i64, al: i64) {
        let z = self.z;
        let (n, hop) = (z.ola_n, z.ola_hop);
        let half = (n / 2) as i64;
        let new = s + half - hop as i64;
        for chan in 0..self.ch {
            self.x[chan].read(a - half, 0, &mut self.frame_o);
            self.h[chan].read(a - half, 0, &mut self.frame_h);
            for (v, hv) in self.frame_o.iter_mut().zip(&self.frame_h) {
                *v -= hv;
            }
            self.ph[chan].read(a - half, 0, &mut self.frame_h);
            for (v, hv) in self.frame_o.iter_mut().zip(&self.frame_h) {
                *v -= hv;
            }
            self.ph[chan].read(al - half, 0, &mut self.frame_h);
            for ((v, hv), w) in self.frame_o.iter_mut().zip(&self.frame_h).zip(&self.win_o) {
                *v = (*v + hv) * w;
            }
            self.ola[chan].clear(new, hop);
            self.ola[chan].add(s - half, &self.frame_o);
        }
        self.q_next += 1;
        self.ola_final = s + hop as i64 - half;
    }

    /// Adds the two branches where both are final, and keeps the energy of the sum.
    fn finish_y(&mut self) {
        let upto = self.pv_final.min(self.ola_final);
        while self.y_final < upto {
            let t = self.y_final;
            let mut e = 0.0;
            for c in 0..self.ch {
                let v = self.pv[c].at(t) + self.ola[c].at(t);
                self.pv[c].set(t, v);
                e += f64::from(v) * f64::from(v);
            }
            self.ey.set(t, e);
            self.y_final += 1;
        }
    }

    /// Writes output frames `from ..` into `out`: silence during the start
    /// delay, then the sum times the level gain.
    fn emit(&mut self, out: &mut [f64], from: i64) {
        let ch = self.ch;
        let half = self.z.level_half as i64;
        for (f, frame) in out.chunks_exact_mut(ch).enumerate() {
            let i = from + f as i64;
            if i < 0 {
                frame.fill(0.0);
                continue;
            }
            let centre = self.map.pos(i).round() as i64;
            let ex = |s: &Self, t: i64| if t >= 0 { s.ex.at(t) } else { 0.0 };
            if self.level_at != i - 1 || i % (4 * half) == 0 {
                self.sy = (i - half..=i + half).map(|t| self.ey.at(t)).sum();
                self.sx = (centre - half..=centre + half).map(|t| ex(self, t)).sum();
            } else {
                self.sy += self.ey.at(i + half) - self.ey.at(i - 1 - half);
                let mut at = self.sx_at;
                while at < centre {
                    at += 1;
                    self.sx += ex(self, at + half) - ex(self, at - 1 - half);
                }
            }
            (self.sx_at, self.level_at) = (centre, i);
            let floor = 1e-12 * (2 * half + 1) as f64;
            let g = if self.sy > floor {
                (self.sx / self.sy).max(0.0).sqrt().clamp(0.5, 2.0)
            } else {
                1.0
            };
            for (c, v) in frame.iter_mut().enumerate() {
                *v = f64::from(self.pv[c].at(i)) * g;
            }
        }
    }
}

/// `x` (interleaved, `channels` channels, at `sr` Hz) played at `rate` with
/// its pitch kept, through a [`KeyLock`] in blocks of 128 frames, with the
/// start delay removed: `round(frames / rate)` frames, lined up with `x`.
pub fn key_lock(x: &[f64], channels: usize, sr: u32, rate: f64) -> Result<Vec<f64>> {
    let mut stage = KeyLock::new(sr, channels)?;
    stage.set_rate(rate)?;
    let n_in = frames("x", x.len(), channels)?;
    let n_out = (n_in as f64 / rate).round() as usize;
    let start = stage.timing().start_frames;
    let mut out = vec![0.0; (start + n_out) * channels];
    let mut read = 0;
    let mut src = |buf: &mut [f64]| {
        let n = buf.len().min(x.len() - read);
        buf[..n].copy_from_slice(&x[read..read + n]);
        read += n;
    };
    for chunk in out.chunks_mut(BLOCK_FRAMES * channels) {
        stage.render(&mut src, chunk)?;
    }
    out.drain(..start * channels);
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_sliding_median_equals_a_plain_median() {
        let mut seed = 7u64;
        for len in [1, 3, 6, 11, 12, 40] {
            let v: Vec<f32> = (0..len)
                .map(|_| {
                    seed = seed
                        .wrapping_mul(6364136223846793005)
                        .wrapping_add(1442695040888963407);
                    ((seed >> 61) as f32).floor()
                })
                .collect();
            let mut got = vec![0.0; len];
            sliding_median(&v, &mut got);
            // Replacing values one by one keeps a window sorted.
            let mut win: Vec<f32> = v[..len.min(MEDIAN)].to_vec();
            win.sort_by(f32::total_cmp);
            for (k, &new) in v.iter().enumerate().skip(win.len()) {
                let old = v[k - win.len()];
                sorted_replace(&mut win, old, new);
                let mut want = v[k + 1 - win.len()..=k].to_vec();
                want.sort_by(f32::total_cmp);
                assert_eq!(win, want);
            }
            for (i, g) in got.iter().enumerate() {
                let mut w = v[i.saturating_sub(HALF)..(i + HALF + 1).min(len)].to_vec();
                w.sort_by(f32::total_cmp);
                assert_eq!(*g, w[w.len() / 2], "len {len}, index {i}");
            }
        }
    }

    fn tone(hz: &[f64], secs: f64, sr: f64) -> Vec<f64> {
        let n = (secs * sr) as usize;
        (0..n)
            .flat_map(|i| {
                let t = i as f64 / sr;
                let v: f64 = hz
                    .iter()
                    .map(|f| (std::f64::consts::TAU * f * t).sin())
                    .sum();
                let v = 0.4 * v / hz.len() as f64;
                [v, 0.8 * v]
            })
            .collect()
    }

    #[test]
    fn quick_identity_and_pitch() {
        let x = tone(&[220.0, 331.0], 1.0, 48_000.0);
        let y = key_lock(&x, 2, 48_000, 1.0).unwrap();
        assert_eq!(y.len(), x.len());
        let err = x
            .iter()
            .zip(&y)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, f64::max);
        println!("identity max err {err:e}");
        let y = key_lock(&x, 2, 48_000, 1.08).unwrap();
        assert_eq!(y.len(), 2 * (48_000.0f64 / 1.08).round() as usize);
        // Zero crossings of the left channel in the middle give the pitch.
        let mid: Vec<f64> = y
            .iter()
            .step_by(2)
            .skip(10_000)
            .take(20_000)
            .copied()
            .collect();
        let xm: Vec<f64> = x
            .iter()
            .step_by(2)
            .skip(10_000)
            .take(20_000)
            .copied()
            .collect();
        let rms = |v: &[f64]| (v.iter().map(|a| a * a).sum::<f64>() / v.len() as f64).sqrt();
        println!("rms in {} out {}", rms(&xm), rms(&mid));
    }

    /// Heavy units of work a stage at `sr` and `rate` needs, from a reset,
    /// before it can give its first sounding block of 128 frames; and how many
    /// that block still needs after the start delay was rendered in blocks.
    fn start_up(sr: u32, rate: f64) -> (usize, usize) {
        let count = |st: &mut KeyLock| {
            let mut src = |b: &mut [f64]| b.fill(0.1);
            let goal = st.j.max(0) + BLOCK_FRAMES as i64;
            let mut heavy = 0;
            loop {
                match st.step(&mut src, goal) {
                    Step::Done => return heavy,
                    Step::Heavy => heavy += 1,
                    Step::Light => {}
                }
            }
        };
        let mut st = KeyLock::new(sr, 2).unwrap();
        st.set_rate(rate).unwrap();
        let needed = count(&mut st);
        st.reset();
        let mut out = vec![0.0; 2 * BLOCK_FRAMES];
        while st.j < 0 {
            st.render(|b: &mut [f64]| b.fill(0.1), &mut out).unwrap();
        }
        (needed, count(&mut st))
    }

    #[test]
    fn start_up_work_is_done_within_the_start_delay() {
        // The start-up work is counted exactly, and the start delay's calls
        // of 128 frames, each doing its even share, finish it: the first
        // sounding block needs no more.
        for sr in [8000, 16_000, 44_100, 48_000, 96_000] {
            for rate in [
                KEYLOCK_MIN_RATE,
                0.92,
                1.0,
                1.08,
                1.16,
                1.5,
                KEYLOCK_MAX_RATE,
            ] {
                let (needed, left) = start_up(sr, rate);
                let z = Sizes::new(f64::from(sr));
                let share = (z.start_units(rate) * BLOCK_FRAMES).div_ceil(z.start);
                println!(
                    "{sr} Hz, rate {rate}: {needed} heavy units before the first sound, {share} per block, {left} left"
                );
                assert_eq!(z.start_units(rate), needed, "{sr} Hz, rate {rate}");
                assert_eq!(left, 0, "{sr} Hz, rate {rate}");
            }
        }
    }

    #[test]
    fn sizes_follow_the_sample_rate() {
        let at = |sr| Sizes::new(sr);
        assert_eq!((at(44_100.0).pv_n, at(48_000.0).pv_n), (4096, 4096));
        assert_eq!(
            (at(96_000.0).pv_n, at(8_000.0).pv_n, at(384_000.0).pv_n),
            (8192, 1024, 32_768)
        );
        // The onset hold and gap span at least 35 ms at every sample rate,
        // and less than one block more.
        assert_eq!((at(44_100.0).hold, at(48_000.0).hold), (25, 27));
        for sr in (8_000..=KEYLOCK_MAX_SR).step_by(50) {
            let z = at(f64::from(sr));
            let span = (z.hold * z.block) as f64 / f64::from(sr);
            assert!(z.hold <= HOLD_MAX, "{sr} Hz: {} blocks", z.hold);
            assert!(span >= ONSET_HOLD_S, "{sr} Hz: {span} s");
            assert!(
                span - ONSET_HOLD_S < z.block as f64 / f64::from(sr),
                "{sr} Hz"
            );
        }
        let t = key_lock_timing(48_000, 1.0).unwrap();
        assert_eq!(t.start_frames, 2048);
        assert!(t.rate_change_frames % 256 == 0);
        assert!(key_lock_timing(48_000, 2.5).is_err());
        assert!(key_lock_timing(400_000, 1.0).is_err());
    }
}
