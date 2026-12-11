# Changelog

All notable changes are listed here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- The effects unit (`FxUnit`) with three effects, their times in beats of the desk's tempo (`set_bpm`, 40 to 300 BPM; the times a DJ picks from are `FX_TIMES`: 1/4, 1/2, 3/4, 1 and 2 beats), an amount from 0 to 1 and On: `Echo` (the delay is the beat fraction in frames, `echo_delay`, rounded to the nearest frame; feedback 0.6 times the amount; `echo_repeats` counts the repeats to a level), `Reverb` (a feedback delay network of eight lines mixed by a Householder reflection, with four input allpasses and a damping low-pass; the tail falls by 60 dB in four times the time) and `Flanger` (a delay swept from 5 to 0.25 ms and back, evenly in pitch, once in four times the time, read by straight-line interpolation, with feedback). Every send glides over 5 ms, so an effect comes in and goes out with no click and an echo's repeats and a reverb's tail ring out; a new echo time crossfades from the old delay. Out and at rest, the unit passes its input bit for bit and does no work; `set_power` takes every effect out at once. Only `+ − × /`, `floor`, `sqrt` and the new `exp2` (built from them) touch the sound, so native and WebAssembly builds give the same bits. Whole-buffer forms `echo`, `reverb`, `flanger` and `fx_unit`, with `beat_frames`, `echo_delay` and `echo_repeats`, in Rust, Python and WebAssembly.
- Lean proofs (`proofs/MixingCore/Feedback.lean`): a feedback loop with gain below 1 stays bounded (`mix:FEEDBACK-BOUNDED`), a straight-line blend of two bounded values is bounded (`mix:INTERP-BOUNDED`, the flanger's read), the echo dies away repeat by repeat (`mix:ECHO-DECAY`), and the reverb's Householder mixing keeps energy exactly (`mix:REVERB-HOUSEHOLDER`).
- Golden vectors `vectors/fx.json` (beat fractions in exact fractions, repeat counts, the echo by its recurrence, the input at amount 0) and `vectors/fx-regression.json` (the reverb's and the flanger's own output on noise, written by `cargo run --example fx_vectors`), and claims `mix:ECHO-TIME`, `mix:ECHO-DECAY-CODE`, `mix:FX-NO-CLICK`, `mix:FX-STABLE`, `mix:REVERB-LEVEL`, `mix:REVERB-TIME-CHANGE`, `mix:FX-REST` and `mix:FX-EXP2`; `mix:REALTIME` and `mix:INPUT-VALIDATION` cover the effects.
- The reverb's level correction scales what enters it, so a new time or tempo changes how fast the tail already ringing falls, never its level (first built on what left it, a change made the tail jump by up to 12 dB for 5 ms).

- `KeyLock`: keeping the key in real time, from 0.5 to 2 times the speed. The harmonic-percussive method of Driedger, Müller and Ewert (2014) as a stream, with onset handling for sharp beats: onsets found in the input above 1 kHz (where the percussive part carries part of the energy), the percussive part above 1 kHz read at the input's speed through each attack (no doubled attacks), and a phase reset in the phase-vocoder frame nearest each onset (in the frame on its other side only where the two frames' phases stay within a quarter turn, which narrows as the rate moves from 1). An onset must rise 6 dB over the mean of the eight blocks of 64 frames before it and 1.8 dB over the most energy any 64 frames held in the 35 ms before it (the hold, and the 35 ms gap between onsets, are whole blocks that span at least 35 ms at every sample rate), so that a low bright bass down to 29 Hz, whose harmonics pulse once per period, no longer floods the onsets; a hit whose energy above 1 kHz is less than 1.8 dB above the bass's pulses there is not found. The phase vocoder takes each peak's phase advance from all channels weighted by their power, so channels that cancel in their sum (R = −L) keep their pitch. The attack measures cover 4 % to 16 % faster and slower; where they still fall short (multi-burst claps, cowbells and short tonal hits, repeated hits within about 300 ms, low thumps with nothing above 1 kHz, the colour of attacks by a band-level measure) is listed in the README, Keeping the key. Set up by `new`; `render` takes the next frames from a source, never allocates and gives the same output for any block size. During the start delay after a reset, each call does an even share of the start-up work (2 units of work per 128 frames up to rate 1.5 at 44.1 and 48 kHz, 3 above). Input samples beyond ±1e9 are clamped and non-finite ones taken as 0, so the output stays finite. `set_rate`, `set_transients`, `position`, `pulled`, `timing`, `onsets_found`, `recent_onsets`.
- `key_lock` (whole buffer, also in Python and WebAssembly), `key_lock_timing` and `KeyLockTiming` (start delay, look-ahead bound at a steady rate, rate-change delay), `KEYLOCK_MIN_RATE`, `KEYLOCK_MAX_RATE`, `KEYLOCK_MAX_SR`. A read-ahead buffer is sized by `key_lock_timing(sr, KEYLOCK_MAX_RATE)`: right after the rate falls, the stage can be beyond the new rate's bound for a while.
- Dependency: `realfft` 3.5.1 (MIT), the real-input wrapper of `rustfft` (MIT OR Apache-2.0), the FFT that signal-core already uses, for the key-keeping stage's transforms. Planned in `new` and run with its scratch buffer, so `render` still allocates nothing, and the WebAssembly build still needs no imports. Natively it computes with AVX or SSE and in WebAssembly without, so the two builds' key-keeping output differs (README, Limits).
- `Ramp` and `ramp_frames` are public: the one 5 ms glide of every processor, for an engine's own controls (it gains `reset`, `value`, `left` and `frames`).
- `Player::render_offset`: reads a piece of a longer track with the play position counted in the whole track, so an engine that copies each block's frames out of its own track storage gets the same sound bit for bit however the stream is cut.
- Claims `mix:HANN-OLA` (proved in Lean), `mix:KEYLOCK-IDENTITY`, `mix:KEYLOCK-PITCH`, `mix:KEYLOCK-TIMING`, `mix:KEYLOCK-TRANSIENTS`, `mix:KEYLOCK-LOOKAHEAD`, `mix:KEYLOCK-REALTIME`, `mix:PLAYER-OFFSET` and `mix:RAMP-GLIDE`.
- Golden vectors `keylock.json` (rate 1 gives back the input; silence stays silence) and `keylock-regression.json` (the crate's own output, written by `cargo run --example keylock_vectors`), and seven invalid key-keeping inputs in `errors.json`.

### Changed

- `mix:INPUT-VALIDATION` (1.1.0) covers the key-keeping stage.

### Fixed

- `FxUnit::new`, `Reverb::new` and `Flanger::new` refuse a sample rate over `FX_MAX_SR` (384 000 Hz) with a plain error, as the key-keeping stage does, instead of setting up delay lines of any size (the reverb at `u32::MAX` Hz would have asked for about 13 GB; one helper, `sample_rate_upto`, checks them all). Vector: `vectors/errors.json` (through `fx_unit`); test `the_unit_the_reverb_and_the_flanger_refuse_a_sample_rate_past_fx_max_sr`.
- An effects amount below 1e-30 is no amount: it is flushed to 0, so an amount that tiny never sends out a subnormal number (test `a_tiny_amount_is_no_amount_and_sends_out_no_subnormal_number`).

## [0.1.0] - 2026-12-10

### Added

- First release.
- `Split`: the three-band split at 250 Hz and 2.5 kHz with fourth-order Linkwitz–Riley crossovers; `split_response` and the section coefficients.
- `ThreeBandEq`: a gain and a kill for each band; a gain below `MIN_BAND_GAIN` (1e-15, about −300 dB) works as a kill.
- `DjFilter`: one control from low-pass through an exact pass-through to high-pass, with Edge (resonance).
- `crossfade_gains` and `Crossfader`: the smooth (constant power) and sharp (cut) laws.
- `Limiter`: brickwall, with look-ahead, and release times up to `MAX_RELEASE_SECONDS` (10 s). Once the release is over the envelope is exactly 1, so quiet sound passes bit for bit.
- The doc of `FLUSH_BELOW` says which processors flush: the split, the EQ and the DJ filter; `Biquad::tick` on its own does not.
- `FLUSH_BELOW`: every 128 frames the filters set memory smaller than 1e-30 to 0, so silence brings them to rest at exactly 0 instead of slow subnormal numbers.
- `Player` and `Playhead`: speed change with cubic Hermite (Catmull–Rom) or linear interpolation and exact position accounting; `rate_to_cents` and `rate_for_bpm`.
- Lean proofs that the split is flat, that the smooth crossfader keeps the power constant, the sharp law's cut, and the limiter's gain rule (with any rule for setting the envelope to the window minimum, which covers the release's last step to exactly 1).
- Python and WebAssembly bindings with the whole-buffer forms, checked against the shared golden vectors.
