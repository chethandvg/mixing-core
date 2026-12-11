// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! Writes `vectors/fx-regression.json`: the reverb's and the flanger's output
//! for short noise at several times and tempi, as this crate computes it. No
//! independent reference exists for these two (the echo has one: its
//! recurrence, in `fx.json`), so these cases are no evidence that the sound is
//! right; they pin it, so that the Rust crate, the Python bindings and the
//! WebAssembly bindings give the same numbers and any change to the sound shows.
//!
//! `cargo run --example fx_vectors`

#[path = "support/regression.rs"]
mod regression;

use mixing_core::fx_unit;
use serde_json::json;
use signal_core::SplitMix64;

/// Noise in ±0.5, rounded to six decimals.
fn noise(samples: usize, seed: u64) -> Vec<f64> {
    let mut rng = SplitMix64::new(seed);
    (0..samples)
        .map(|_| (rng.uniform(-0.5, 0.5) * 1e6).round() / 1e6)
        .collect()
}

fn main() {
    // At 8 kHz the reverb's lines are 252 to 500 frames, so 640 frames hold its first passes and
    // their feedback; the flanger at 300 BPM and 1/16 beat sweeps twice in 800 frames.
    let cases: Vec<_> = [
        ("reverb", 640, 2, 8000, 120.0, 0.25, 1.0),
        ("reverb", 640, 2, 8000, 174.3, 0.0625, 0.7),
        ("reverb", 900, 1, 16_000, 90.0, 2.0, 0.5),
        ("flanger", 500, 2, 8000, 128.0, 0.25, 1.0),
        ("flanger", 800, 1, 8000, 300.0, 0.0625, 0.6),
        ("flanger", 600, 2, 16_000, 60.0, 2.0, 0.8),
    ]
    .into_iter()
    .enumerate()
    .map(|(i, (effect, frames, channels, sr, bpm, beats, amount))| {
        let x = noise(frames * channels, 20_261_211 + i as u64);
        let y = fx_unit(&x, channels, sr, effect, bpm, beats, amount).expect("valid case");
        json!({
            "claim": "mix:FX-EXP2",
            "fn": effect,
            "args": [x, channels, sr, bpm, beats, amount],
            "expected": y,
            "note": format!("{sr} Hz, {channels} channel(s), {beats} beat(s) at {bpm} BPM, amount {amount}: the crate's own output (regression)"),
        })
    })
    .collect();
    regression::write(
        "fx-regression",
        "The reverb and the flanger on noise, as the crate computes them (a regression record, not an independent reference).",
        "1e-12",
        &cases,
    );
}
