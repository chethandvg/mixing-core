# Golden vectors

Each `*.json` file here is a list of input/output cases that the Rust crate, the Python bindings and the WebAssembly bindings must all reproduce. The format is `golden-vectors@1` from [evidence-kernel](https://github.com/chethandvg/evidence-kernel).

The vectors are written by [`generate.py`](generate.py) from references that share no code with the crate and do not copy its formulas:

- the section coefficients: the analogue prototypes with the bilinear substitution `s = c(z − 1)/(z + 1)`, expanded as polynomials in `z` in 50-digit arithmetic (mpmath); the crate uses closed forms;
- the split's magnitudes: the prototypes evaluated directly at `s = i·c·tan(ω/2)`, the image of `z = e^{iω}`, without any coefficients;
- the split, the EQ and the DJ filter at a fixed setting: `scipy.signal.lfilter` with the 50-digit coefficients (the crate runs its DJ filter as a trapezoidal state-variable filter, which equals the same section from rest);
- the crossfader: `sin` in 50-digit arithmetic, and exact fractions for the cut;
- the limiter: a brute-force transcription of the gain rule, with the window minimum and the mean recomputed in full for every frame (`math.fsum`), where the crate keeps a sliding minimum and a running sum;
- the play position in exact fractions, and the interpolation from the Hermite basis functions with Catmull–Rom tangents in 50-digit arithmetic (the crate uses the polynomial's coefficients);
- cents in 50-digit arithmetic and tempo ratios in exact fractions;
- keeping the key, where the answer needs no reference: at rate 1 the output is the input itself, and silence stays silence, `round(frames / rate)` frames long;
- the effects: beat fractions in exact fractions (`beats · 60 · sr / bpm`) and their nearest whole frame, echo repeat counts from powers in 50-digit arithmetic, the echo by its recurrence written out sample by sample (`y = x + a·r`, line `= x + g·r`, `r` the line `D` frames back), and, where no reference is needed, the input itself at amount 0 and silence for silence.

Nothing in the oracle calls the Rust code. Two files are not the oracle's: `keylock-regression.json` is the key-keeping stage's own output at rates other than 1, written by `cargo run --example keylock_vectors`, and `fx-regression.json` the reverb's and the flanger's own output on noise, written by `cargo run --example fx_vectors`. No independent reference exists for these methods, so they are no evidence that the output is right; they pin it so that the Rust crate, the Python bindings and the WebAssembly bindings give the same numbers and any change shows. Regenerate the others with:

```bash
python vectors/generate.py   # needs numpy, scipy and mpmath
```

| File | Functions | Tolerance |
|---|---|---|
| [`sections.json`](sections.json) | `lowpass_coefficients`, `highpass_coefficients`, `allpass_coefficients` | 1e-13 relative or 1e-15 |
| [`split.json`](split.json) | `split_response`, `split` | 1e-10 |
| [`eq.json`](eq.json) | `eq` | 1e-10 |
| [`filter.json`](filter.json) | `filter_cutoff`, `filter_q`, `filter_mix`, `dj_filter` | 1e-10 |
| [`crossfade.json`](crossfade.json) | `crossfade_gains` | 1e-15 |
| [`limiter.json`](limiter.json) | `limit`, `limiter_latency` | 1e-12 |
| [`speed.json`](speed.json) | `play`, `rate_to_cents`, `rate_for_bpm` (1e-15 relative or 1e-12); `position_after` (the stated margin of each case) | as listed |
| [`keylock.json`](keylock.json) | `key_lock` at rate 1 and on silence | 1e-6 |
| [`keylock-regression.json`](keylock-regression.json) | `key_lock` at rates 0.5 to 2 (the crate's own output) | 1e-6 |
| [`fx.json`](fx.json) | `beat_frames`, `echo_delay`, `echo_repeats`, `echo`, `reverb`, `flanger`, `fx_unit` | 1e-12 |
| [`fx-regression.json`](fx-regression.json) | `reverb`, `flanger` on noise (the crate's own output) | 1e-12 |
| [`errors.json`](errors.json) | invalid input, in every function (the crate's own input rules, not oracle output) | — |

The twelve files hold 296 cases: 238 with expected outputs from the references above, 11 regression cases and 47 invalid inputs that must be rejected.

## Why these tolerances

Tolerances are `max(abs, rel · |expected|)`.

- **Coefficients, 1e-13 relative or 1e-15 absolute:** each coefficient is a few products and one `tan`, each within about one unit in the last place (about 1.1 × 10⁻¹⁶ relative); `a1` and `a2` lie near −2 and 1, where 1e-15 is about five such units.
- **Signals, 1e-10:** the reference and the crate run the same recursions in different code (and the DJ filter in a different structure), so their rounding differs; the poles of the 250 Hz sections lie close to the unit circle (radius about 0.98 at 48 kHz), which magnifies rounding in the recursion. The property tests measured differences of at most 7.8e-13 between the running filters and their exact responses, so 1e-10 leaves a margin of over a hundredfold. The magnitudes from `split_response` are computed from rounded coefficients; the largest deviation of the sum from 1 measured at the vectors' sample rates was 1.7e-12 (at 96 kHz).
- **Crossfader, 1e-15:** one `sin` of a value up to π/2, within about one unit in the last place (1.1 × 10⁻¹⁶ at 1).
- **Limiter, 1e-12:** the crate's running sum of up to `L + 1` envelope values drifts by rounding between its re-sums, once per window; the property tests measured a gain difference of at most 2.4e-14 from the brute-force rule, and the signals stay within ±10.
- **Keeping the key, 1e-6:** the stage works in 32-bit floats; at rate 1 its output differed from its input by at most 1.4e-7 in the tests, and its WebAssembly build's output from the native build's by at most 6.8e-8 over 2 s.
- **Effects, 1e-12:** a beat fraction is three exact products and one division (correctly rounded, as is the exact fraction's conversion), a repeat count a whole number; the echo's recurrence has the same operations as the crate in the same order (the send and the level are exactly 1 or the amount), so the two agree to the bit in practice, and 1e-12 only allows for a different order of rounding. The regression cases of the reverb and the flanger are the crate's own output, so a binding that runs the same code gives the same bits; 1e-12 is far below any change to the sound (a diffusion gain moved by 1e-6, or the flanger's feedback, fails them).
- **Speed:** `play` reads the track at a position computed with at most `2⁻⁵²·(|n·r| + 1)` frames of error (under 10⁻¹³ frames for these cases), times a slope of at most a few units per frame, plus the rounding of a cubic: 1e-12 absolute. `rate_to_cents` is a `log2` (1e-15 relative), `rate_for_bpm` three roundings (under 4 × 10⁻¹⁶ relative). Each `position_after` case carries its own tolerance, the stated margin `Σ 2⁻⁵²·(|nᵢ·rᵢ| + 1)`, and the generator checks that the exact position is farther than that from a whole frame, so the whole part must match exactly.

## What the cases cover

Every case names the claim in [`claims.yaml`](../claims.yaml) that it tests. Signals are flat arrays: multichannel signals are interleaved `[l0, r0, l1, r1, …]`, with the channel count as an argument. To keep the files small the signals are short (130 to 400 frames, values rounded to six decimal places) and several use low sample rates (8 kHz, the lowest the crate accepts). The limiter cases include a single spike nine times the ceiling, a signal that stays below its ceiling (which must come out unchanged), and a loud burst followed by quiet input, whose reference output is the input itself, bit for bit, once the release is over (the case's note gives the frame; the file's 1e-12 tolerance applies, and the property tests check the bits); the play cases include reading before the start and past the end of the track (silence), backwards play and the linear interpolation; the position cases run up to 2 × 10⁷ frames.

NaN and infinite samples (which the limiter treats as silence), allocations and block sizes cannot be written in JSON; [`tests/properties.rs`](../tests/properties.rs), [`tests/realtime.rs`](../tests/realtime.rs) and the binding tests check them.
