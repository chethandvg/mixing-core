# Changelog

All notable changes are listed here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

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
