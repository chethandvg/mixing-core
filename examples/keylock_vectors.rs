// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! Writes `vectors/keylock-regression.json`: the key-keeping stage's output for
//! short signals at rates other than 1, as this crate computes it. These cases
//! are not checked against an independent reference (none exists for this
//! method): they pin the output, so that the Rust crate, the Python bindings
//! and the WebAssembly bindings give the same numbers and any change shows.
//!
//! `cargo run --example keylock_vectors`

use mixing_core::key_lock;
use serde_json::json;
use signal_core::SplitMix64;
use std::f64::consts::TAU;

/// A tone, noise and one click, rounded to six decimals.
fn input(frames: usize, channels: usize, sr: f64, seed: u64) -> Vec<f64> {
    let mut rng = SplitMix64::new(seed);
    (0..frames * channels)
        .map(|i| {
            let f = i / channels;
            let tone = 0.3 * (TAU * 300.0 * f as f64 / sr + i as f64 % 2.0).sin();
            let click = if f == frames / 3 { 0.5 } else { 0.0 };
            let v = tone + 0.05 * rng.uniform(-1.0, 1.0) + click;
            (v * 1e6).round() / 1e6
        })
        .collect()
}

fn main() {
    let mut cases = Vec::new();
    for (frames, channels, sr, rate) in [
        (400, 2, 8000, 0.5),
        (400, 2, 8000, 0.92),
        (400, 2, 8000, 1.08),
        (400, 2, 8000, 2.0),
        (300, 1, 16_000, 1.04),
    ] {
        let x = input(
            frames,
            channels,
            f64::from(sr),
            u64::from(sr) + frames as u64,
        );
        let y = key_lock(&x, channels, sr, rate).expect("valid case");
        let case = json!({
            "claim": "mix:KEYLOCK-REALTIME",
            "fn": "key_lock",
            "args": [x, channels, sr, rate],
            "expected": y,
            "note": format!("{sr} Hz, {channels} channel(s), rate {rate}: the crate's own output (regression)"),
        });
        cases.push(format!("  {case}"));
    }
    let description = "The key-keeping stage at rates other than 1, as the crate computes it (a regression record, not an independent reference).";
    let lines = [
        "{".to_owned(),
        " \"schema\": \"golden-vectors@1\",".to_owned(),
        format!(" \"description\": \"{description}\","),
        " \"tolerance\": {\"rel\": 0, \"abs\": 1e-06},".to_owned(),
        " \"cases\": [".to_owned(),
        cases.join(",\n"),
        " ]".to_owned(),
        "}".to_owned(),
    ];
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/vectors/keylock-regression.json"
    );
    std::fs::write(path, lines.join("\n") + "\n").expect("write");
    println!("wrote {path}");
}
