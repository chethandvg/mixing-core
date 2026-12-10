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
| **Speed change** (`Player`, `Playhead`) | a held track at any rate, forwards or backwards, cubic Hermite (Catmull–Rom) or linear interpolation | after n frames at rate r the position moved by n·r within a stated margin |

It reuses the project's released libraries instead of repeating them: decibels come from [audio-safety-math](https://github.com/chethandvg/audio-safety-math), tempo ratios from [rhythm-units](https://github.com/chethandvg/rhythm-units) and cents from [pitch-math](https://github.com/chethandvg/pitch-math).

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
| `mix:INPUT-VALIDATION` | T | Invalid input (a cutoff at or above the Nyquist frequency, a sample rate below 8 kHz, a buffer that is not a whole number of frames, a control, Edge or fader position out of range, an unknown curve or interpolation, a ceiling above full scale, a look-ahead of less than one frame or above 0.1 s, a release time of 0 or less or above 10 s, a position or rate out of range, a tempo or rate of 0) is rejected with an error in every binding, never a panic. | [`vectors/errors.json`](vectors/errors.json), [`tests/properties.rs`](tests/properties.rs), [`src/lib.rs`](src/lib.rs) |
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
```

**JavaScript / WebAssembly** (for Node and browsers; more in [bindings/wasm](bindings/wasm))

```bash
npm install @chethandvg/mixing-core
```

The Python and JavaScript packages offer the whole-buffer forms (`split`, `eq`, `dj_filter`, `limit`, `play` and the rest), which run the real-time processors over a buffer in blocks of 128 frames. An audio engine on the browser's audio thread compiles the Rust processors into its own WebAssembly module.

## Real time

Every processor is set up by its `new`, which allocates all its state, and then works in place through `process` or `render`, which never allocate, never lock and return an error instead of panicking on a bad buffer. Buffers are interleaved, with the channel count fixed at `new`. The audio engine calls them with blocks of `BLOCK_FRAMES` (128) frames, but any whole number of frames works, and the output does not depend on how the stream is cut into blocks: a control change glides over 5 ms (`RAMP_SECONDS`), counted in frames. A test counts the allocations of every process call (none) and compares blocks of 128 frames with random blocks (the same output, bit for bit).

When the input falls silent, a filter's memory would decay towards 0 for ever, through subnormal numbers, which many processors compute far more slowly. So every 128 frames, counted from `new` or `reset` (not from the start of a block), the split, the EQ and the DJ filter set any value of their memory smaller than `FLUSH_BELOW` (1e-30, 600 dB below full scale) to 0. They then come to rest at exactly 0 (`mix:NO-SUBNORMALS`). An EQ band gain below `MIN_BAND_GAIN` (1e-15, about −300 dB) works as a kill, so a tiny gain cannot scale the bands into subnormal numbers. Subnormal input samples are passed through as given. The limiter's envelope returns to exactly 1 once its release is over (`mix:LIMITER-TRANSPARENT`), and the crossfader and the player have no filter memory.

## How it is verified

- **Proofs:** the Lean 4 files in [`proofs/`](proofs) prove the P-level claims about the mathematical functions. CI rebuilds them with Mathlib, rejects `sorry`, and allows only the standard axioms (`propext`, `Classical.choice`, `Quot.sound`).
- **Implementation:** one Rust implementation, compiled to Python (PyO3) and WebAssembly. The same golden vectors in [`vectors/`](vectors) are checked in all three: Rust and Python on Linux and Windows, WebAssembly on Linux. The vectors come from references that share no code with the crate (50-digit arithmetic, `scipy.signal.lfilter`, a brute-force limiter, exact fractions); [vectors/README.md](vectors/README.md) lists them and their tolerances.
- **Property tests** in [`tests/`](tests) check what single vectors cannot: the proved identities in floating point, exactness where the code promises it, NaN and infinite input, allocations and block sizes.
- **What the proofs don't cover:** they are about exact real-number mathematics. The Rust code uses 64-bit floating point, so its rounding is checked by the golden-vector tolerances and the property tests, not by the proofs.

## Limits

- The speed change does no band-limiting: above rate 1 the highest frequencies of a track fold back. That is fine for a tempo fader of a few per cent; for scratching it is to be judged by ear.
- A mid kill leaves a tone in the middle of the mid band about 34 dB down (measured at 790 Hz), because the band is only a decade wide; low and high kills go deeper (56 and 65 dB).
- Keeping the key while the tempo changes is not here yet.

## Cite

If you use this work, please cite it. GitHub's **Cite this repository** button gives APA and BibTeX from [CITATION.cff](CITATION.cff).

## Licence

Code: Apache-2.0 ([LICENSE](LICENSE)). Copyright notices are in [NOTICE](NOTICE).
