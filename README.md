# Mixing core

**The maths of a DJ mixer: three-band split, EQ, filter, crossfade, limiter and speed change, proved or tested.**

[![CI](https://github.com/chethandvg/mixing-core/actions/workflows/ci.yml/badge.svg)](https://github.com/chethandvg/mixing-core/actions/workflows/ci.yml)
[![Proofs](https://github.com/chethandvg/mixing-core/actions/workflows/proofs.yml/badge.svg)](https://github.com/chethandvg/mixing-core/actions/workflows/proofs.yml)
[![Licence](https://img.shields.io/badge/licence-Apache--2.0-blue)](LICENSE)
[![crates.io](https://img.shields.io/crates/v/mixing-core)](https://crates.io/crates/mixing-core)
[![PyPI](https://img.shields.io/pypi/v/mixing-core)](https://pypi.org/project/mixing-core/)
[![npm](https://img.shields.io/npm/v/@chethandvg/mixing-core)](https://www.npmjs.com/package/@chethandvg/mixing-core)

Part of **[Frequencies of Life](https://chethandvg.github.io/frequencies-of-life/)**, open code for the rhythms of life in which every claim says how it is known: proved, verified, tested, referenced or assumed.

## What is in it

| Part | What it does | How it is known |
|---|---|---|
| **Three-band split** (`Split`) | fourth-order Linkwitz–Riley crossovers at 250 Hz and 2.5 kHz | low + mid + high is an allpass: flat at every frequency (proved for the exact filters; within 1e-10 in the code) |
| **EQ** (`ThreeBandEq`) | a gain and a kill for each band of that split | at unity it is the split's sum, bit for bit; a kill removes its band exactly |
| **DJ filter** (`DjFilter`) | one control: low-pass to one side, high-pass to the other, Edge for resonance | in the middle the sound passes unchanged, bit for bit |
| **Crossfader** (`crossfade_gains`, `Crossfader`) | smooth (constant power) and sharp (cut) curves | smooth: a² + b² = 1 (proved) |
| **Limiter** (`Limiter`) | brickwall, with look-ahead | the gain rule never lets a sample past the ceiling (proved); the code never does either (tested, with a final clamp) |
| **Speed change** (`Player`, `Playhead`) | a held track at any rate, forwards or backwards, cubic Hermite (Catmull–Rom) or linear interpolation; `render_offset` reads a piece of a longer track | after n frames at rate r the position moved by n·r within a stated margin |
| **Keeping the key** (`KeyLock`, `key_lock`) | a held track from half to double speed with its pitch kept, in real time, with sharp attacks | at rate 1 the input comes back; tones keep their pitch within 0.1 cents; the window sums it relies on are proved |
| **Control glide** (`Ramp`, `ramp_frames`) | the straight 5 ms glide every processor uses, for an engine's own controls | lands exactly on its target |

It reuses the project's released libraries instead of repeating them: decibels come from [audio-safety-math](https://github.com/chethandvg/audio-safety-math), tempo ratios from [rhythm-units](https://github.com/chethandvg/rhythm-units) and cents from [pitch-math](https://github.com/chethandvg/pitch-math). The key-keeping stage's FFT is [rustfft](https://crates.io/crates/rustfft) (MIT OR Apache-2.0), the one [signal-core](https://github.com/chethandvg/signal-core) uses, through its real-input wrapper [realfft](https://crates.io/crates/realfft) (MIT).

## Claims and evidence

<!-- claims-table:start -->
| Claim | Level | Statement | Evidence |
|---|---|---|---|
| `mix:LR4-SUM-IS-ALLPASS` | P | For the second-order Butterworth sections LP(s) = w²/D(s) and HP(s) = s²/D(s) with D(s) = s² + √2·w·s + w², LP(s)² + HP(s)² = N(s)/D(s) with N(s) = s² − √2·w·s + w², wherever D(s) ≠ 0: a fourth-order Linkwitz–Riley crossover sums to a second-order allpass. | [`MixingCore.lr4_sum`](proofs/MixingCore/Crossover.lean) |
| `mix:SPLIT-FLAT` | P | For any two crossovers with w₁, w₂ > 0 and any bilinear-transform constants c₁, c₂, the three bands low = AP₂·LP₁², mid = LP₂²·HP₁², high = HP₂²·HP₁² (each section taken at s = c·(z − 1)/(z + 1)) add up to AP₂·AP₁, whose magnitude is exactly 1 at every point z of the unit circle: the digital three-band split adds back to the whole sound with a flat magnitude at every frequency. | [`MixingCore.split_flat`](proofs/MixingCore/Crossover.lean) |
| `mix:CROSSFADE-CONSTANT-POWER` | P | The smooth crossfader law a(x) = sin(π/2·(1 − x)), b(x) = sin(π/2·x) satisfies a² + b² = 1 at every position x; a(0) = 1, b(0) = 0, a(1) = 0, b(1) = 1; a(x) = b(1 − x); both are √2/2 at x = 1/2; b is strictly increasing on [0, 1]; and both lie in [0, 1] there. | [`MixingCore.smooth_power`](proofs/MixingCore/Crossfade.lean) |
| `mix:CROSSFADE-CUT` | P | The sharp crossfader law a(x) = min(1, (1 − x)/w), b(x) = min(1, x/w) with cut width w > 0 has both gains at exactly 1 for w ≤ x ≤ 1 − w, keeps each gain in [0, 1] for x in [0, 1], silences B at x = 0, and satisfies a(x) = b(1 − x). | [`MixingCore.sharp_both_full`](proofs/MixingCore/Crossfade.lean) |
| `mix:LIMITER-GAIN-RULE` | P | For any input stream x, ceiling c > 0, release factor 0 ≤ r ≤ 1 and look-ahead L, with the required gain g(t) = c/\|x(t)\| when \|x(t)\| > c and 1 otherwise, m(t) the minimum of g over the last L + 1 samples, the envelope e(t) = min(m(t), 1 − (1 − e(t − 1))·r) starting from 1, or e(t) = m(t) at the times an arbitrary snap rule picks, and the applied gain the mean of the last L + 1 envelope values, the delayed sample satisfies \|x(t − L)·gain(t)\| ≤ c for every t ≥ L: the limiter's gain rule never lets a sample past the ceiling. | [`MixingCore.limiter_output_le`](proofs/MixingCore/Limiter.lean) |
| `mix:SECTION-COEFFICIENTS` | T | lowpass_coefficients, highpass_coefficients and allpass_coefficients (closed forms with K = tan(π·f/sr)) match the bilinear substitution s = (z − 1)/(K·(z + 1)) into 1/(s² + s/Q + 1), s²/(s² + s/Q + 1) and (s² − s/Q + 1)/(s² + s/Q + 1), expanded in 50-digit arithmetic, within 1e-13 relative or 1e-15 absolute, at sample rates from 8 to 96 kHz, cutoffs from 20 Hz to 20 kHz and Q from 0.5 to 4. | [`vectors/sections.json`](vectors/sections.json), [`src/biquad.rs`](src/biquad.rs) |
| `mix:SPLIT-RESPONSE` | T | split_response matches the magnitudes of the three bands and their sum, evaluated in 50-digit arithmetic from the analogue prototypes at s = i·tan(ω/2)/tan(π·f_c/sr) (no coefficients), within 1e-10; and split, run from rest in blocks of 128 frames, matches scipy.signal.lfilter with the 50-digit coefficients within 1e-10, for mono and stereo signals at 8, 44.1, 48 and 96 kHz. | [`vectors/split.json`](vectors/split.json), [`tests/properties.rs`](tests/properties.rs) |
| `mix:SPLIT-FLAT-CODE` | T | In the floating-point code the sum of the three bands stays flat: from the coefficients, \|low + mid + high\| is within 1e-10 of 1 at 400 frequencies from 10 Hz to 0.98 of the Nyquist frequency at 8, 22.05, 44.1, 48, 96 and 192 kHz (the largest deviation measured was 5.9e-12, about 5e-11 dB, at 36 Hz and 192 kHz); from the impulse response of the running processor, the sum's magnitude is within 1e-9 of 1 at 60 frequencies at 8, 44.1, 48 and 96 kHz (measured 1.9e-13), and each band matches split_response within 1e-9 (measured 7.8e-13); each band is −6.02 dB within 0.01 dB at its crossover. | [`tests/properties.rs`](tests/properties.rs) |
| `mix:EQ-UNITY` | T | With every band gain at 1, ThreeBandEq returns the sum of the split's three bands bit for bit, so it inherits the split's flat magnitude; with other gains, eq matches the gains times the scipy split, summed, within 1e-10. | [`vectors/eq.json`](vectors/eq.json), [`tests/properties.rs`](tests/properties.rs) |
| `mix:EQ-KILL` | T | A killed band is removed exactly: once its 5 ms glide is over, the EQ's output equals the sum of the other two bands bit for bit. A band gain below MIN_BAND_GAIN (1e-15, about −300 dB) works as a kill: gains of 0, 1e-300, 1e-16 and just below 1e-15, and −301 and −6000 dB, gave the killed output bit for bit, and a gain of exactly 1e-15 did not. At 48 kHz a kill leaves a tone in the middle of that band this far down in the output (measured): low band at 50 Hz −55.9 dB, mid band at 790 Hz −34.3 dB, high band at 12.5 kHz −64.9 dB. | [`vectors/eq.json`](vectors/eq.json), [`tests/properties.rs`](tests/properties.rs), [`src/split.rs`](src/split.rs) |
| `mix:FILTER-NEUTRAL` | T | With the DJ filter's control at 0 the output equals the input bit for bit, from the start and again after the control has been moved away and brought back (once the 5 ms glide is over); near 0 the filtered sound is blended in by min(1, \|k\|/0.05), matched within 1e-10 by the reference. | [`vectors/filter.json`](vectors/filter.json), [`tests/properties.rs`](tests/properties.rs) |
| `mix:FILTER-SIDES` | T | The DJ filter's control sweeps a low-pass from min(20 kHz, 0.45·sr) down to 20 Hz as k goes from 0 to −1 and a high-pass from 20 Hz up to the same top as k goes from 0 to +1, evenly in pitch; at a fixed setting its output equals the bilinear-transform low- or high-pass with the same cutoff and Q, run by scipy.signal.lfilter, within 1e-10 (and the crate's own Biquad within 1e-11; measured 3.7e-13); at 48 kHz a 1 kHz tone is left at −68.0 dB with k = −1 and −70.2 dB with k = +1 (measured); random sweeps with Edge up to 1 keep the output finite and below 8 for input within 1 (largest measured 5.45). | [`vectors/filter.json`](vectors/filter.json), [`tests/properties.rs`](tests/properties.rs) |
| `mix:CROSSFADE-CODE` | T | crossfade_gains matches the laws evaluated in 50-digit arithmetic (exact fractions for the cut) within 1e-15; in floating point the smooth law gives exactly [1, 0] at x = 0 and [0, 1] at x = 1, a(x) equals b(1 − x) bit for bit, b never falls as x rises over 200 001 evenly spaced positions, and \|a² + b² − 1\| ≤ 1e-15 over those and 100 000 random positions (largest measured 4.4e-16); the sharp law's gains are exact; and the Crossfader applies exactly these gains once its glide is over. | [`vectors/crossfade.json`](vectors/crossfade.json), [`tests/properties.rs`](tests/properties.rs), [`src/crossfade.rs`](src/crossfade.rs) |
| `mix:LIMITER-CEILING` | T | No output sample of the Limiter is ever larger than the ceiling, for loud noise, bursts, spikes, square waves and NaN or infinite samples, at 44.1 to 96 kHz, one to three channels, look-aheads from 0.2 to 5 ms and any block size (a final clamp makes this exact in floating point); the delayed sample times the applied gain exceeds the ceiling by at most 1e-12 relative before that clamp (largest measured 6.4e-14), so the clamp removes only rounding; the applied gain equals a brute-force evaluation of the gain rule within 1e-12 (measured 2.4e-14); and limit matches a brute-force transcription of the rule within 1e-12. | [`vectors/limiter.json`](vectors/limiter.json), [`tests/properties.rs`](tests/properties.rs), [`src/limiter.rs`](src/limiter.rs) |
| `mix:LIMITER-TRANSPARENT` | T | Below the ceiling, once the release has finished, the Limiter's output is its input delayed by the look-ahead (round(lookahead_s·sr) frames, at least one), bit for bit. The release does finish: just below 1 the doubles are 2⁻⁵³ apart, so the release step stops moving the envelope about 2⁻⁵⁴/(1 − r) short of 1 (1.3e-13 for a 50 ms release at 48 kHz), and there, with nothing in the window to limit, the envelope is set to exactly 1. Checked from the start, and after 0.1 s of noise at twice full scale followed by noise at 0.5, at 8 to 96 kHz with one to three channels and release times from 5 ms to 2 s: the gain was exactly 1 and the output the delayed input, bit for bit, at most 31.8 release times after the burst (the bound is ln 2⁵⁴ ≈ 37.4 release times plus two look-aheads). | [`vectors/limiter.json`](vectors/limiter.json), [`tests/properties.rs`](tests/properties.rs) |
| `mix:SPEED-POSITION` | T | The Playhead keeps its position as an anchor plus n·rate, never summed step by step: after n output frames at rate r the position has moved by n·r within 2⁻⁵²·(\|n·r\| + 1) frames, and over several rates by the sum of those margins; checked in exact fixed-point arithmetic for 2000 random runs of up to six rates (from −3 to 40) of up to 2·10⁷ frames each (the largest error was 0.93 of the margin), and against exact fractions in the vectors. | [`vectors/speed.json`](vectors/speed.json), [`tests/properties.rs`](tests/properties.rs) |
| `mix:SPEED-INTERPOLATION` | T | Played at rate 1 or −1 from a whole frame, both interpolations return the track's samples exactly; the 4-point cubic Hermite (Catmull–Rom) interpolation reproduces a parabola and the linear one a straight line within 1e-13 (measured 6.7e-16); play matches the Hermite basis functions with Catmull–Rom tangents, at exact fractional positions in 50-digit arithmetic, within 1e-12; and a 220 Hz sine at 48 kHz played at rates 0.92, 1/1.08, 1.08 and −1 is the sine at that many times its frequency within 1e-6 (measured 3.8e-7). | [`vectors/speed.json`](vectors/speed.json), [`tests/properties.rs`](tests/properties.rs), [`src/speed.rs`](src/speed.rs) |
| `mix:RATE-PITCH-TEMPO` | T | rate_to_cents (pitch-math's cents of 1 to \|rate\|) matches 1200·log₂\|rate\| in 50-digit arithmetic within 1e-15 relative or 1e-12 absolute: 8 % faster is +133.24 cents and 8 % slower −144.35 cents; the cents of a product of rates are the sum of their cents within 1e-9; and rate_for_bpm (rhythm-units' speedup_for of the two tempos in hertz) is within 1e-15 relative of target/track. | [`vectors/speed.json`](vectors/speed.json), [`tests/properties.rs`](tests/properties.rs) |
| `mix:REALTIME` | T | The process and render calls of every processor allocate no memory: an allocation counter saw 0 allocations over 30 000 stereo frames at 48 kHz through a player, split, EQ, filter, crossfader and limiter with 60 control changes; and the output does not depend on the block size: blocks of 128 frames and random blocks of 1 to 2048 frames gave the same output bit for bit. | [`tests/realtime.rs`](tests/realtime.rs) |
| `mix:NO-SUBNORMALS` | T | When the input falls silent, the split, the EQ and the DJ filter come to rest at exactly 0 and never pass through subnormal numbers: every 128 frames, counted from new or reset, filter memory smaller than FLUSH_BELOW (1e-30) is set to 0. After 0.5 s of stereo noise and then silence, at 8, 48 and 192 kHz, for the split, an EQ with a boost and a kill, an EQ with every band gain at 1e-300 or −6000 dB (below MIN_BAND_GAIN, 1e-15, so they work as kills), an EQ with every band gain at MIN_BAND_GAIN or −300 dB, and the filter at seven control positions from −1 to 1 with Edge 0 and 1, no output sample and no value of the filter memory was ever subnormal, and all of them were exactly 0 within 10 s of silence and stayed 0 (the slowest measured was 4.24 s, the low-pass at k = −1 with Edge 1 at 8 kHz). The flush covers the filters' memory, not the input: subnormal input samples (a track holding 1e-310, say) are passed through as given, into the output and, until the next flush, the filter memory. | [`src/biquad.rs`](src/biquad.rs) |
| `mix:INPUT-VALIDATION` | T | Invalid input (a cutoff at or above the Nyquist frequency, a sample rate below 8 kHz, a buffer that is not a whole number of frames, a control, Edge or fader position out of range, an unknown curve or interpolation, a ceiling above full scale, a look-ahead of less than one frame or above 0.1 s, a release time of 0 or less or above 10 s, a position or rate out of range, a tempo or rate of 0, a key-keeping rate outside 0.5 to 2 or a key-keeping sample rate above 384 kHz) is rejected with an error in every binding, never a panic; the key-keeping stage takes non-finite input samples as silence and clamps the others to ±1e9 before it stores them in 32-bit floats, so its output stays finite (one sample of 1e39, f64::MAX or −f64::MAX, and 0.2 s of noise at 1e30, at 48 kHz and rate 1.08, gave no non-finite output sample). | [`vectors/errors.json`](vectors/errors.json), [`tests/properties.rs`](tests/properties.rs), [`tests/keylock.rs`](tests/keylock.rs), [`src/lib.rs`](src/lib.rs) |
| `mix:RAMP-GLIDE` | T | The exported Ramp glides in a straight line from its value to a new target over its length in frames and then sits exactly on the target (a ramp of 4 frames from 0 to 1 gives 0.25, 0.5, 0.75 and exactly 1); a new target mid-glide starts a new glide from where the value is; snap and reset end a glide at once; ramp_frames(sr) is round(0.005·sr), 240 at 48 kHz and 221 at 44.1 kHz. | [`src/ramp.rs`](src/ramp.rs) |
| `mix:PLAYER-OFFSET` | T | Player::render_offset reads a piece of a longer track whose first frame is frame `first` of the track: with one Playhead kept for the whole track and each block's frames copied into a piece, 3000 stereo frames rendered in blocks of 1 to 97 frames with random rate changes from −1.3 to 1.3 equal one render of the whole track bit for bit, with cubic and with linear interpolation. | [`src/speed.rs`](src/speed.rs) |
| `mix:HANN-OLA` | P | For the periodic Hann window w(θ) = 1/2 − cos(θ)/2 at phase θ = 2πi/n: w(θ) + w(θ + π) = 1 and w(θ)² + w(θ + π/2)² + w(θ + π)² + w(θ + 3π/2)² = 3/2 for every θ: overlap-add with hop n/2 sums the windows to exactly 1, and analysis and synthesis with the same window at hop n/4 to exactly 3/2. | [`MixingCore.hann_ola`](proofs/MixingCore/Hann.lean) |
| `mix:KEYLOCK-IDENTITY` | T | At rate 1 the key-keeping stage gives back its input: key_lock of stereo tones with noise and clicks at 8, 44.1, 48 and 96 kHz, with the onset handling on, differs from the input by at most 1e-6 (largest measured 1.4e-7); the golden vectors check mono and stereo cases at 8 to 44.1 kHz in every binding within 1e-6. | [`vectors/keylock.json`](vectors/keylock.json), [`tests/keylock.rs`](tests/keylock.rs) |
| `mix:KEYLOCK-PITCH` | T | The key-keeping stage keeps the pitch: tones of 110, 440, 1000 and 3000 Hz played at rates 0.5, 0.84, 0.92, 0.96, 1.04, 1.08, 1.16 and 2 keep their frequency within 0.1 cents (largest measured 0.0038 cents, from zero crossings over the middle half, at 16 kHz), and so do tones of 110, 440 and 3000 Hz whose channels are exactly opposite (R = −L, so that their sum is silent), which stay exactly opposite (largest measured 0.0038 cents); identical channels stay identical, and a phase difference of 0.7 rad between the channels is kept within 0.01 rad. | [`tests/keylock.rs`](tests/keylock.rs) |
| `mix:KEYLOCK-TIMING` | T | key_lock returns round(frames / rate) frames lined up with its input, and silence stays silence at any rate; after a reset the stage gives start_frames frames of silence (2048 at 44.1 and 48 kHz) and then plays input frame 0; its position after n frames at rate r equals position_after(0, [r], [n]) exactly; and a rate set between two calls applies from the first whole hop of the overlap-add after the end of the call plus rate_change_frames, where the position again equals position_after exactly. | [`vectors/keylock.json`](vectors/keylock.json), [`tests/keylock.rs`](tests/keylock.rs) |
| `mix:KEYLOCK-TRANSIENTS` | T | With the onset handling on, single-sample clicks over silence at 44.1 kHz played at rates 0.92, 0.96, 1.04 and 1.08 each come out with their peak within one frame of round(t / rate) and every other sample within 3 ms at least 15 dB below the peak (largest measured −16.4 dB); without it a click comes out doubled at some places (the second peak at −0.2 dB at the worst). Decaying noise bursts and a tone with a noise attack over silence at 44.1 kHz, played at rate 1.08, are each found as one onset within 64 frames after their first sample (measured 0 to 6 frames). A band-limited sawtooth bass (harmonics up to 5 kHz) at 41.2, 55, 61.7 or 82.4 Hz at 44.1 kHz, and one at 29 or 30 Hz at 48 kHz or at 29 Hz at 44.1 kHz, whose harmonics pulse once per period, gives no onset but its start in 3 s at rate 1.08; with 44 drum hits (closed and open hats, a snare, a rimshot) over it at 112 bpm, every hit is found once, from 64 frames before to 3 ms after it (measured −40 to +27 frames), and the only other onsets are the bass's own note starts (its first note and one of its three note changes). | [`tests/keylock.rs`](tests/keylock.rs) |
| `mix:KEYLOCK-LOOKAHEAD` | T | At a steady rate, after every call the stage has read from its source at most lookahead_frames beyond the input position it plays (key_lock_timing): at 16 kHz with random blocks of 1 to 300 frames at rates 0.5, 0.92, 1, 1.08 and 2, the most it read ahead was 4224, 5332, 5360, 5677 and 7282 frames against bounds of 5506, 6474, 6658, 6843 and 8963. While the rate changes it never reads beyond the bound at KEYLOCK_MAX_RATE: at 16 kHz, after a fall from 2 to 0.5 it was up to 1934 frames beyond the new rate's bound, and within it again 2260 output frames after the change; after 0.5 to 2, 1.16 to 0.84 and 0.84 to 1.16 it stayed within the new rate's bound. | [`tests/keylock.rs`](tests/keylock.rs) |
| `mix:KEYLOCK-REALTIME` | T | The key-keeping stage's render and set_rate calls allocate no memory, and its output does not depend on how the stream is cut into blocks: two stages over 60 000 stereo frames at 16 kHz with the onset handling at work and 25 rate changes from 0.5 to 2 at fixed frames, one in blocks of 128 frames and one in random blocks of 1 to 2048, made 0 allocations and gave the same output bit for bit; the regression vectors pin its output at rates 0.5 to 2 so that every binding gives the same numbers within 1e-6. | [`tests/keylock_realtime.rs`](tests/keylock_realtime.rs), [`vectors/keylock-regression.json`](vectors/keylock-regression.json) |
<!-- claims-table:end -->

Levels: **P** machine-checked proof (Lean 4) · **V** verified numerics · **T** tested · **R** referenced (DOI or PMID) · **M** model assumption.

## Use

**Rust**

```toml
[dependencies]
mixing-core = "0.1.0"
```

```rust
use mixing_core::{BLOCK_FRAMES, Band, DjFilter, Limiter, ThreeBandEq};

// Set everything up before the audio starts: `new` allocates, `process` never does.
let mut eq = ThreeBandEq::new(48_000, 2)?;
let mut filter = DjFilter::new(48_000, 2)?;
let mut limiter = Limiter::new(48_000, 2, -0.3, 0.0015, 0.05)?;

// Then, for every block of 128 stereo frames (interleaved, in place):
let mut block = vec![0.0; 2 * BLOCK_FRAMES];
eq.set_kill(Band::Low, true);
filter.set_control(-0.4)?; // a little low-pass
eq.process(&mut block)?;
filter.process(&mut block)?;
limiter.process(&mut block)?; // delayed by limiter.latency() frames
```

Keeping the key: the stage pulls the track's next frames from a source when it needs them.

```rust
use mixing_core::{BLOCK_FRAMES, KeyLock};

let mut deck = KeyLock::new(48_000, 2)?; // allocates everything
deck.set_rate(1.08)?; // 8 % faster, the same key
let mut at = 0;
let mut source = |buf: &mut [f64]| {
    let n = buf.len().min(track.len() - at); // `track`: interleaved stereo
    buf[..n].copy_from_slice(&track[at..at + n]);
    at += n;
};
let mut block = vec![0.0; 2 * BLOCK_FRAMES];
deck.render(&mut source, &mut block)?; // the first 2048 frames are the start delay
```

**Python** (wheels for the usual Linux, macOS and Windows platforms, listed in [bindings/python](bindings/python))

```bash
pip install mixing-core
```

```python
import mixing_core as mc
import numpy as np

x = np.random.default_rng(0).uniform(-1, 1, 2 * 48000)  # one second of stereo noise
low, mid, high = mc.split(x, 2, 48000)
quiet = mc.limit(4 * x, 2, 48000, -1.0, mc.LOOKAHEAD_SECONDS, mc.RELEASE_SECONDS)
print(mc.crossfade_gains(0.5, "smooth"), mc.rate_to_cents(1.08))
slower = mc.key_lock(x, 2, 48000, 0.92)  # 8 % slower, the same key
```

**JavaScript / WebAssembly** (for Node and browsers; more in [bindings/wasm](bindings/wasm))

```bash
npm install @chethandvg/mixing-core
```

The Python and JavaScript packages offer the whole-buffer forms (`split`, `eq`, `dj_filter`, `limit`, `play`, `key_lock` and the rest), which run the real-time processors over a buffer in blocks of 128 frames. An audio engine on the browser's audio thread compiles the Rust processors into its own WebAssembly module.

## Real time

Every processor is set up by its `new`, which allocates all its state, and then works in place through `process` or `render`, which never allocate, never lock and return an error instead of panicking on a bad buffer. Buffers are interleaved, with the channel count fixed at `new`. The audio engine calls them with blocks of `BLOCK_FRAMES` (128) frames, but any whole number of frames works, and the output does not depend on how the stream is cut into blocks: a control change glides over 5 ms (`RAMP_SECONDS`), counted in frames. A test counts the allocations of every process call (none) and compares blocks of 128 frames with random blocks (the same output, bit for bit).

`KeyLock` works the same way through `render`, which takes the next frames of the track from a source as it needs them (see Keeping the key).

When the input falls silent, a filter's memory would decay towards 0 for ever, through subnormal numbers, which many processors compute far more slowly. So every 128 frames, counted from `new` or `reset` (not from the start of a block), the split, the EQ and the DJ filter set any value of their memory smaller than `FLUSH_BELOW` (1e-30, 600 dB below full scale) to 0. They then come to rest at exactly 0 (`mix:NO-SUBNORMALS`). An EQ band gain below `MIN_BAND_GAIN` (1e-15, about −300 dB) works as a kill, so a tiny gain cannot scale the bands into subnormal numbers. Subnormal input samples are passed through as given. The limiter's envelope returns to exactly 1 once its release is over (`mix:LIMITER-TRANSPARENT`), and the crossfader and the player have no filter memory.

## Keeping the key

`KeyLock` plays a held track from half to double speed with its pitch kept, in real time, inside the audio engine. It is the method of Driedger, Müller and Ewert (2014), made into a stream, with onset handling added for sharp beats.

**How it works**

1. **Split** the sound into a harmonic and a percussive part by median filtering (Fitzgerald 2010): an STFT of 2048 frames with hop 512, medians over 11 frames in time and 11 bins in frequency, one binary mask for all channels from their summed magnitudes. The percussive part is the input minus the harmonic part.
2. **Harmonic part:** a phase vocoder with identity phase locking (Laroche and Dolson 1999), frames of 4096 with synthesis hop 1024. Each peak region gets one phase rotation, applied to every channel, so the stereo image stays whole. The peak's phase advance is taken from all channels at once, each weighted by its power (the angle of the sum over the channels of the spectrum times the conjugate of the last frame's), so channels that cancel in their sum, such as R = −L, keep their pitch too.
3. **Percussive part:** overlap-add of short frames (512, hop 256).
4. **Level:** the output is scaled so that its energy over 4097 frames follows the input's at the matching time (gain within 0.5 to 2).

These sizes are those of 44.1 and 48 kHz; other sample rates use them times the nearest power of two of `sr / 44100`. The Hann window sums that steps 1 to 3 rely on are proved in Lean (`mix:HANN-OLA`).

**For sharp beats** (`mix:KEYLOCK-TRANSIENTS`):

- **Onsets** are found in the input above 1 kHz: a block of 64 frames whose energy there is 6 dB above the mean of the eight blocks before and 1.8 dB above the most that any 64 frames held in the 35 ms before, where the percussive part above 1 kHz carries at least 1/1000 of the block's whole energy, at least 35 ms after the last onset (energy-based detection, Bello et al. 2005). The hold and the gap are whole blocks that span at least 35 ms at every sample rate: 25 blocks (36.3 ms) at 44.1 kHz, 27 (36.0 ms) at 48 kHz. The hold is for basses: the harmonics of a low, bright bass (a sawtooth at 41 to 82 Hz) pulse once per period, above 1 kHz too, and against the mean of the last 11.6 ms alone the pulses read as onsets (about 21 a second at 41.2 Hz, as often as the 35 ms gap lets them), and the gap then hid the real hits. A pulse is no louder than the one a period before, so the hold rejects it when the period is at most 35 ms: a bass down to 29 Hz, at every sample rate. Measured on 10 Dec 2026 on sawtooth basses with harmonics up to 12 kHz at 27.5 to 110 Hz and on pulse waves at 41.2 and 55 Hz, at 44.1 and 48 kHz, 3 s each at rate 1.08: none gave an onset after its first 50 ms. Counted as 24 blocks of 64 frames, as before, the hold was only 32 ms at 48 kHz, and a 29 Hz sawtooth gave 77 onsets in 3 s there (the third review's count); the tests now check 29 and 30 Hz at 48 kHz. Not in the percussive part itself: the split smears the harmonic part of an attack up to half a split frame ahead of it, so the percussive part (the input minus the harmonic part) rises early there. Found in it, snares, toms and open hats came out 12 to 30 ms early (measured on single hits), and the onset handling missed them.
- **No doubled attacks.** Plain overlap-add sums each attack from two frames read at slightly different places; at 8 % faster they are 20 frames apart, which is heard as a flam or a comb-filter colour. Around each onset the stage reads the percussive part above 1 kHz at the speed of the input instead, so the attack is copied unchanged, as Grofit and Lavner (2008) do for transients. (The split is a 2nd-order high-pass, so the part read at the stretched place still holds a weaker copy of the attack just above 1 kHz: −2.8 dB at 2 kHz, −8.9 dB at 4 kHz, computed; see "Where it still falls short".) The timing difference this leaves (at most 5 ms) is moved into the frames before and after, and it is zero at the onset itself, so beats stay on time. Below 1 kHz the percussive part stays lined up with the harmonic part, whose pre-echo from the split it cancels.
- **Phase reset at onsets** (after Röbel 2003). In the phase-vocoder frame nearest an onset, every peak region whose power at least doubled since the last frame takes the input's own phases, so the body of a kick or a new note starts in phase with its attack. The frame on the onset's other side does the same only for regions whose phase stays within a quarter turn of the first frame's: two frames taken as they are, a hop of `ha` apart in the input and `hs` apart in the output, differ by ω·|ha − hs|, which grows with the rate. So at 44.1 kHz and 8 % faster or slower, regions below about 135 Hz (a kick's body) are reset in both frames; at 16 %, only those below about 67 Hz (computed). Steady sounds keep their phase continuity. Measured on the beat loop below, this did the most for the kick.

**Timing** at 44.1 and 48 kHz (`key_lock_timing`):

| | Frames | At 48 kHz |
|---|---|---|
| Start delay: silence after a reset, then input frame 0 | 2048 | 42.7 ms |
| Input read ahead of the played position at a steady rate of 0.92 / 1 / 1.08: bound (`mix:KEYLOCK-LOOKAHEAD`) | 12 946 / 13 314 / 13 683 | 270 / 277 / 285 ms |
| The same, measured: the most after any 128-frame block over 10 s of a beat loop | 10 639 / 10 496 / 11 254 | 222 / 219 / 235 ms |
| The bound at rate 2, which also holds while the rate changes: the size for an engine's read-ahead buffer | 17 923 | 373 ms |
| A rate set between calls takes effect after | 6400, rounded up to a hop of 256 | 133 ms |

The stage reads ahead from a source that hands out the track's next frames in order, so it suits a held track, not live input. The rate changes late so that the sound does not depend on how the stream is cut into blocks (`mix:KEYLOCK-REALTIME`). The bound of `timing()` is for a steady rate: right after the rate falls, what was read at the old rate stays ahead. After a fall from 2 to 0.5 at 48 kHz, in blocks of 128 frames, the stage was 3326 frames beyond the new rate's bound (measured), falling as the track plays; it never passes the bound at rate 2, so size a read-ahead buffer by `key_lock_timing(sr, KEYLOCK_MAX_RATE)`.

**Cost** per block of 128 stereo frames at 48 kHz (budget 2667 µs), on an AMD Ryzen 7 6800H laptop, one thread, 20 s of a beat loop per deck, two runs of each; measured on 10 Dec 2026 while other work ran on the laptop, so the largest blocks are noisy. A reset is a cue jump: the deck starts again from silence.

| | Mean | 99th percentile | Largest |
|---|---|---|---|
| Native, one deck (rates 0.92 to 1.08) | 28 to 31 µs (1.0 to 1.2 %) | 87 to 99 µs | 317 to 953 µs |
| Native, four decks | 112 to 123 µs (4.2 to 4.6 %) | 355 to 368 µs | 797 to 994 µs |
| Native, one deck reset every 2 s (rate 1.08) | 32 µs | 117 to 122 µs | 185 to 454 µs |
| Native, four decks all reset together every 2 s (rate 1.08) | 129 to 133 µs | 509 to 534 µs | 862 to 1076 µs (32 to 40 %) |
| Native, the same at rate 2 | 199 to 205 µs | 738 to 751 µs | 1528 to 1808 µs (57 to 68 %) |
| WebAssembly in Node 24.19.0, one deck | 44 to 49 µs (1.6 to 1.8 %) | 136 to 167 µs | 295 to 663 µs |
| WebAssembly in Node 24.19.0, four decks | 173 to 197 µs (6.5 to 7.4 %) | 533 to 638 µs | 794 to 2016 µs |
| WebAssembly, one deck reset every 2 s | 50 to 53 µs | 200 to 212 µs | 302 to 388 µs |
| WebAssembly, four decks all reset together every 2 s (rate 1.08) | 204 to 206 µs | 813 to 815 µs | 1183 to 1203 µs (44 to 45 %) |
| WebAssembly, the same at rate 2 | 303 to 306 µs | 1136 to 1221 µs | 1814 µs (68 %); in the other run one block of 14 002 µs, while the laptop was busy |

During the 2048 frames of the start delay after a reset, each call does an even share of the start-up work: the first sound needs 24 to 36 units (a split frame or a phase-vocoder frame) at rates 0.5 to 2 (counted in the tests), which makes 2 units per block of 128 frames up to rate 1.5 at 44.1 and 48 kHz, and 3 above. Before, it was 3 at every rate: with this FFT, four decks resetting together then gave a 99th percentile of 626 µs natively and 1037 µs in WebAssembly, and a largest block of 928 and 1369 µs (one run each). When four decks reset in the same block, the largest block in WebAssembly took 44 to 45 % of the budget at rate 1.08 and 68 % at rate 2 (one run; above rate 1.5 a reset does 3 units per block), and the 99th percentile 31 % and 43 to 46 %. So at rate 2 a device about 1.5 times slower than this laptop would miss the budget then (computed from 68 %). Spreading resets over several blocks, if needed, is for the engine. Phones were not measured.

The table leaves out the start delay of a new deck, the first 2048 frames after `KeyLock::new`, which costs more than the steady blocks: in WebAssembly the largest block then took 1217 to 1291 µs for the first deck made in a fresh module (about 47 % of the budget) and 995 to 1605 µs for four new decks (up to 60 %), and natively up to 1330 µs for four new decks (the trial's saved bench runs). So the engine should make each deck's stage and run it through its start delay before the deck plays.

The FFT is rustfft through realfft. With the crate's own radix-2 FFT, which it replaced, one deck took 40 to 42 µs natively and 55 to 59 µs in WebAssembly on average (the same bench, one run). The WebAssembly build is plain WebAssembly with no imports (no SIMD; 354 kB, against 111 kB before). Its output is not the native build's, and how far apart they are depends on the material. Over the first 2 s at 48 kHz and rate 1.08 the largest difference was 5.3e-4 on the beat loop (62 dB below its peak), 2.0e-2 on a house pattern over a pad (38 dB below its peak; RMS of the difference 1.4e-3) and 2.0e-2 on a break pattern over a sawtooth bass (36 dB below; RMS 1.0e-3), both drum patterns made by the third review; on white noise 2.9e-7. With the crate's own FFT it was within 6.7e-8 on the beat loop. Natively rustfft computes with AVX or SSE and in WebAssembly without, so the spectra round differently, and where a bin sits on the edge of the split's binary mask the two builds choose differently. Turning those features off for this crate would change nothing: signal-core turns them on, through audio-safety-math, in every native build that includes this crate (checked with `cargo tree`). The golden vectors agree within 1e-6 in every binding. For comparison, Signalsmith Stretch (default preset, native, one deck, in blocks of 128) took 30 to 38 µs per block on average. The largest blocks vary most from run to run.

**Measured against the method before onset handling and against Signalsmith Stretch** (default preset), on the synthetic beat loop of the DJ trials (124 bpm, kick, clap, closed and open hats, bass; 192 onsets) and on single-sample clicks, at 44.1 kHz. Before is the whole-buffer prototype of the trials: the same method without the onset handling, which took each peak's phase from the channels' sum. (With its onset handling switched off, this stage differs from it by −16 to −39 dB on the beat loop and by −1.5 to −18 dB on two passages of a rendered stereo piece, in the middle of each, given the same silent start: the phases now follow every channel, so the waveforms drift apart where the channels differ. Phase aside, the whole stage's spectrogram stays within 0.5 to 1.2 dB of the prototype's on those passages, closer than Signalsmith's 1.1 to 1.5 dB.) Shape is the Pearson correlation of each attack's RMS envelope (1 ms windows, 10 ms before to 30 ms after, best lag within 2 ms) with the original's (1 = the same shape). Colour here is a per-bin measure: the RMS distance, in dB, of the attack's spectrum (11.6 ms, 1 to 16 kHz) from the original's, bin by bin, which a doubled attack's comb filtering raises. A band-level colour moves the other way (see "Where it still falls short").

| At 8 % faster / 8 % slower | Before | This crate | Signalsmith |
|---|---|---|---|
| Kick, shape above 2.5 kHz | 0.968 / 0.968 | 0.981 / 0.985 | 0.985 / 0.988 |
| Kick, shape below 250 Hz | 0.704 / 0.733 | 0.892 / 0.897 | 0.893 / 0.907 |
| Kick, colour (dB, per bin) | 4.9 / 4.8 | 2.3 / 2.3 | 1.9 / 1.9 |
| Closed hat, shape | 0.979 / 0.976 | 0.994 / 0.995 | 0.944 / 0.927 |
| Closed hat, colour (dB, per bin) | 5.2 / 5.0 | 2.8 / 2.9 | 4.7 / 4.5 |
| Open hat, shape | 0.936 / 0.941 | 0.951 / 0.957 | 0.981 / 0.986 |
| Open hat, colour (dB, per bin) | 5.4 / 5.4 | 2.7 / 2.7 | 2.4 / 2.5 |
| Click over silence, largest other sample within 3 ms (dB, mean over 29 clicks) | −92.2 / −11.3 | −27.7 / −22.9 | −22.7 / −21.3 |

The key: tones of 110 Hz to 3 kHz stayed within 0.01 cents with all three. On the beat loop the key reading (long-term spectra lined up on a log-frequency axis) moved from −5.3 / +3.9 cents before to −0.4 / 0.0 cents (Signalsmith +0.1 / 0.0); on two passages of a rendered piece, it stayed within 1 cent with all three. A 440 Hz tone whose channels are exactly opposite (R = −L, so that their sum is silent) kept its pitch within 0.01 cents from rate 0.5 to 2, as with Signalsmith; the prototype was off by up to 13 cents within 16 % and by 49 cents at rate 2, because the phase of the channels' sum is undefined there. Where Signalsmith still measured better on the beat loop: the open hat's shape and the kick's colour.

**From 4 % to 16 % faster and slower**, on a second drum kit made for this check (kick, snare, tom, closed and open hat at 44.1 kHz; 16 single hits of each, and 8-bar patterns at 174, 88 swung and 128 bpm over a held chord; 408 onsets). Means over the five drums and the four sets; shape as above but from 5 ms before to 40 ms after with lags within 1 ms, over the whole band; waveform is the best normalised cross-correlation of the band above 2.5 kHz from 1 ms before to 10 ms after the onset, lags within 1 ms (1 = the same waveform):

| Rate | −16 % | −12 % | −8 % | −4 % | +4 % | +8 % | +12 % | +16 % |
|---|---|---|---|---|---|---|---|---|
| Shape: before | 0.701 | 0.710 | 0.750 | 0.760 | 0.769 | 0.771 | 0.746 | 0.748 |
| Shape: this crate | 0.728 | 0.791 | 0.858 | 0.901 | 0.903 | 0.866 | 0.790 | 0.779 |
| Shape: Signalsmith | 0.787 | 0.839 | 0.864 | 0.888 | 0.893 | 0.866 | 0.850 | 0.822 |
| Waveform above 2.5 kHz: before | 0.694 | 0.719 | 0.716 | 0.714 | 0.718 | 0.735 | 0.737 | 0.728 |
| Waveform above 2.5 kHz: this crate | 0.979 | 0.981 | 0.979 | 0.980 | 0.980 | 0.982 | 0.979 | 0.982 |
| Waveform above 2.5 kHz: Signalsmith | 0.369 | 0.422 | 0.474 | 0.535 | 0.531 | 0.492 | 0.457 | 0.407 |
| Colour (dB, per bin): before | 5.07 | 5.01 | 4.61 | 4.90 | 4.91 | 4.79 | 5.01 | 5.21 |
| Colour (dB, per bin): this crate | 2.66 | 2.57 | 2.39 | 2.58 | 2.35 | 2.41 | 2.56 | 2.54 |
| Colour (dB, per bin): Signalsmith | 3.34 | 3.03 | 2.71 | 2.85 | 2.82 | 2.74 | 2.91 | 3.31 |

The gain in shape shrinks as the rate moves away from 1 (it comes from the kick's and the tom's body), but stays at or above the prototype at every rate measured; the waveform gain and the per-bin colour gain hold across the range on this kit. Single drums at single rates measured below the prototype in 13 of 456 cells: 12 in shape, by at most 0.12, and one in waveform, by 0.009; two builds of the same method (the prototype and this stage with its onset handling off) differ by up to 0.21 in a single cell, so single cells are noisy. On this kit Signalsmith's attack shape is better or equal from 8 % on; on a second kit made by a review (below), from 4 % slower on. Attacks were not measured beyond 16 %. These figures describe attacks; how they sound is for the ear (one blind listening is under Limits).

**Where it still falls short** (measured on 10 Dec 2026 with the reviews' own test kits, at 44.1 kHz, on single hits unless named):

- **Multi-burst claps.** A clap of four noise bursts 9 ms apart is copied whole only through its first burst. Its shape stays below the prototype's at 4 % and 8 %: 0.833 / 0.871 at 4 % slower, 0.853 / 0.888 at 4 % faster, 0.527 / 0.581 and 0.602 / 0.666 at 8 % (this crate / before), against Signalsmith's 0.886 to 0.961. Its waveform above 2.5 kHz (0.94 to 0.97 against 0.54 to 0.60) and per-bin colour (4.4 to 5.1 dB against 6.1 to 7.5 dB) do improve. Extending the onset lock over a clap's later bursts was considered and not tried.
- **Cowbells and other tonal struck sounds.** A cowbell of two square waves (540 and 800 Hz): shape 0.643 to 0.915 from 4 % to 16 % (before 0.578 to 0.710), against Signalsmith's 0.965 to 0.983; its envelope rises 2.5 to 2.8 ms slower than the original's (Signalsmith 0.02 to 1.6 ms).
- **Short tonal hits.** A woodblock (2.4 kHz and 830 Hz, decaying in 8 to 15 ms) at 8 % faster: its peak comes 2.3 ms late (before 0.3 ms) and its band-level colour is 2.6 dB (before 1.4 dB); at 8 % slower 2.3 ms and 2.4 dB (before 0.7 ms and 1.5 dB). A rim at 4 % faster: shape 0.942 (before 0.956). With the two parts of the onset handling switched off one at a time, without the phase reset nothing changed, and without the overlap-add lock the woodblock's peak and colour came back to the prototype's (0.3 ms and 1.5 dB at 8 % faster). So the lock causes it. A likely reason, not tested on its own: such a hit's tone falls partly in the harmonic part, which follows the stretch, and partly in the percussive part, which the lock copies at the input's speed, so the two halves of one tone move apart by up to 5 ms.
- **Colour by a band-level measure.** Measured by band levels instead of bins (13 third-octave bands from 1 to 16 kHz in 12 ms from 1 ms before the onset, their mean removed, RMS in dB), the colour of attacks gets worse than the prototype's, not better: in 53 of 60 cells (ten single drums at six rates from 4 % to 16 %), and for every drum at 8 % faster: kick 1.09 → 1.67 dB, closed hat 1.15 → 2.03 dB, open hat 1.41 → 1.95 dB, clap 1.67 → 2.23 dB, rim 1.66 → 2.02 dB (Signalsmith 1.16, 0.33, 0.51, 0.74, 1.19 dB). This too comes from the lock: without it, 1.09, 1.15, 1.27, 1.57 and 1.66 dB. A likely reason, computed but not tested: below the lock's split the stage reads the percussive part minus its 2nd-order high-pass, and that remainder falls only 6 dB per octave above 1 kHz (−2.8 dB at 2 kHz, −8.9 dB at 4 kHz), so a weaker copy of the attack is still read at the unlocked place and adds to the locked one. A sharper split (for example by bins of each overlap-add frame's spectrum) was not tried. Both colour measures are only measures; the ear decides.
- **Low thumps.** The heartbeats of the mixed Genesis excerpt (IV Heart, 4:10 to 4:35; on the listening page) lie below 1 kHz, so the onset handling found only 8 onsets in its 25 s and the thumps get none. Shape of its 90 low-band thumps (below 250 Hz, 20 ms before to 80 ms after, lags within 3 ms), before / this crate / Signalsmith: 0.675 / 0.705 / 0.745 at 8 % slower, 0.694 / 0.727 / 0.760 at 8 % faster, 0.646 / 0.608 / 0.624 at 16 % faster. Expect only a small change there, and Signalsmith measures better at 8 %.
- **Drums over a low bright bass** (the second review's kit: 808 kick, clap, rimshot, shaker and cowbell at 100 bpm over a 20-harmonic sawtooth bass at 49 to 65 Hz, 72 hits; at 8 % and 16 % faster and slower). With the hold described above: 71 onsets for 72 hits, and 58 hits have one from 0.2 ms before to 3 ms after them; waveform above 2.5 kHz 0.883 to 0.900 against the prototype's 0.681 to 0.765, per-bin colour 3.2 to 3.6 dB against 4.4 to 5.1 dB. Before the hold, the review measured 329 onsets, only 21 hits with an onset within 3 ms, and a per-bin colour worse than the prototype's at 16 %. Over a sine bass with the same notes: 74 onsets, all 72 hits found.
- **Repeated hits within about 300 ms** (double kicks, a kick then an open hat). Here the gain in attack shape is not uniform: the second hit's shape swings with the gap, sometimes far below the prototype's, and Signalsmith is clearly better. On the third review's drums (the second hit's shape as above, from 10 ms before to 30 ms after it, lags within 2 ms; gaps of 60 to 500 ms, 4 pairs each): a kick 163 ms after a kick at 8 % faster, 0.27 (prototype 0.69, Signalsmith 0.69); 100 ms after, at 8 % slower, 0.19 (prototype 0.61, Signalsmith 0.82); over a pad, 163 ms after, at 4 % slower, 0.37 (prototype 0.89). Averaged over the gaps: this crate 0.55 to 0.67, the prototype 0.45 to 0.64, Signalsmith 0.63 to 0.94. A kick then an open hat: the worst single gaps fall 0.42 to 0.71 below the prototype. In a breakbeat at 92 bpm at 8 % faster, the four kicks 163 ms after another kick get 0.31 to 0.42, the prototype 0.42 to 0.93 and Signalsmith 0.62 to 0.97. On the review's house pattern at 16 % slower the mean envelope distance (L1, lower is closer) is 0.295 against the prototype's 0.274 (open hats: shape 0.37 against 0.62). The high band's rise time and the pre-echo still improve at every rate on the same kits. The pairs and the breakbeat, run again after the hold was counted in time, gave the same figures. A breakbeat excerpt would let the ear judge this.
- **Tonal sounds with long high partials, and fast tom rolls** (the fourth review's kit). A triangle (a strike with partials at 4.2, 6.1 and 8.9 kHz ringing 0.5 s), 16 single hits: shape 0.889 at 8 % faster, 0.897 at 8 % slower and 0.880 at 16 % slower, against the prototype's 0.944, 0.925 and 0.919 (about equal at 4 %); with the onset handling switched off it matches the prototype within 0.005, so the onset handling causes this; Signalsmith 0.98 to 0.99. 808 toms in sixteenth triplets at 160 bpm (62.5 ms apart): shape 0.72, 0.77, 0.74 and 0.71 at 8 % and 4 % faster and 4 % and 8 % slower, against the prototype's 0.82, 0.80, 0.81 and 0.78, so below it at every rate. A sidestick (1.1 and 2.3 kHz) is mixed: worse at 8 % faster and 4 % slower, better at 4 % faster and 16 % slower.

**Sources**

- Driedger, Müller and Ewert (2014), "Improving time-scale modification of music signals using harmonic-percussive separation", IEEE Signal Processing Letters 21(1):105–109.
- Driedger and Müller (2016), "A review of time-scale modification of music signals", Applied Sciences 6(2):57.
- Fitzgerald (2010), "Harmonic/percussive separation using median filtering", Proceedings of the 13th International Conference on Digital Audio Effects (DAFx-10).
- Laroche and Dolson (1999), "Improved phase vocoder time-scale modification of audio", IEEE Transactions on Speech and Audio Processing 7(3):323–332.
- Grofit and Lavner (2008), "Time-scale modification of audio signals using enhanced WSOLA with management of transients", IEEE Transactions on Audio, Speech, and Language Processing 16(1):106–115.
- Röbel (2003), "A new approach to transient processing in the phase vocoder", Proceedings of the 6th International Conference on Digital Audio Effects (DAFx-03).
- Bello, Daudet, Abdallah, Duxbury, Davies and Sandler (2005), "A tutorial on onset detection in music signals", IEEE Transactions on Speech and Audio Processing 13(5):1035–1047.

## How it is verified

- **Proofs:** the Lean 4 files in [`proofs/`](proofs) prove the P-level claims about the mathematical functions. CI rebuilds them with Mathlib, rejects `sorry`, and allows only the standard axioms (`propext`, `Classical.choice`, `Quot.sound`).
- **Implementation:** one Rust implementation, compiled to Python (PyO3) and WebAssembly. The same golden vectors in [`vectors/`](vectors) are checked in all three: Rust and Python on Linux and Windows, WebAssembly on Linux. The vectors come from references that share no code with the crate (50-digit arithmetic, `scipy.signal.lfilter`, a brute-force limiter, exact fractions, and for keeping the key the input itself at rate 1 and silence); one file, `keylock-regression.json`, is the crate's own output, kept so that the three builds give the same numbers. [vectors/README.md](vectors/README.md) lists them and their tolerances.
- **Property tests** in [`tests/`](tests) check what single vectors cannot: the proved identities in floating point, exactness where the code promises it, NaN and infinite input, allocations and block sizes.
- **What the proofs don't cover:** they are about exact real-number mathematics. The Rust code uses 64-bit floating point, so its rounding is checked by the golden-vector tolerances and the property tests, not by the proofs.

## Limits

- The speed change does no band-limiting: above rate 1 the highest frequencies of a track fold back. That is fine for a tempo fader of a few per cent; for scratching it is to be judged by ear.
- A mid kill leaves a tone in the middle of the mid band about 34 dB down (measured at 790 Hz), because the band is only a decade wide; low and high kills go deeper (56 and 65 dB).
- Keeping the key works from 0.5 to 2 times the speed, forwards only. It starts 2048 frames (43 ms at 48 kHz) after a reset, reads about a quarter of a second of the track ahead (up to 373 ms while the rate changes), and takes a new rate 133 ms after it is set.
- Onsets are found only above 1 kHz: a low thump with nothing above 1 kHz (a heartbeat, a soft kick) gets no onset handling, and a hit whose energy above 1 kHz is less than 1.8 dB above a bright bass's pulses there is not found.
- The onset handling still leaves some attacks worse than the prototype's: multi-burst claps (shape), short tonal hits such as a woodblock (a peak about 2 ms late), repeated hits within about 300 ms (a double kick, a kick then an open hat: shape), a triangle's ringing partials and fast tom rolls (shape), and the colour of most attacks by a band-level measure; cowbells stay far behind Signalsmith. The overlap-add lock causes the woodblock's and the band-level losses (measured). See "Where it still falls short".
- The attack measures cover 4 % to 16 % faster and slower; from 16 % to half or double speed only the key and the timing are checked. Signalsmith Stretch measured better on the shape of a kick's or a tom's body from 8 % on, on the open hat's shape, on the kick's per-bin colour and on low thumps at 8 %. One blind listening (11 Dec 2026; one listener, not a trained one; the beat loop and a mixed piece at 8 % and 16 % faster and slower, eight choices): Signalsmith Stretch was preferred in 5, this stage in 2 (the mixed piece at 8 % and 16 % faster) and the method before the onset handling in 1 (the beat loop at 8 % slower). That is too few choices for a verdict, but it points the same way as the measures where Signalsmith is better.
- The native and WebAssembly builds of the key-keeping stage do not give the same samples, and how far apart they are depends on the material: over 2 s at 48 kHz and rate 1.08, up to 5.3e-4 on the beat loop (62 dB below its peak), up to 2.0e-2 on two drum patterns (36 to 38 dB below theirs) and 2.9e-7 on noise. The FFT rounds differently with and without SIMD, and the split's mask can then choose differently. So a native render and a browser render can be compared only within a margin that allows for this, or each against its own stored answer. The golden vectors agree within 1e-6. Phones are not measured.

## Cite

If you use this work, please cite it. GitHub's **Cite this repository** button gives APA and BibTeX from [CITATION.cff](CITATION.cff).

## Licence

Code: Apache-2.0 ([LICENSE](LICENSE)). Copyright notices are in [NOTICE](NOTICE).
