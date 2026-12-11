// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! What the regression examples share (`keylock_vectors`, `fx_vectors`): they
//! pin the crate's own output for methods with no independent reference, so
//! that the Rust crate, the Python bindings and the WebAssembly bindings give
//! the same numbers and any change shows.

use serde_json::Value;

/// Writes `cases` to `vectors/<name>.json` in the golden-vectors@1 form, with
/// `description` and the absolute tolerance `abs` (as written in the file).
pub fn write(name: &str, description: &str, abs: &str, cases: &[Value]) {
    let cases: Vec<String> = cases.iter().map(|c| format!("  {c}")).collect();
    let lines = [
        "{".to_owned(),
        " \"schema\": \"golden-vectors@1\",".to_owned(),
        format!(" \"description\": \"{description}\","),
        format!(" \"tolerance\": {{\"rel\": 0, \"abs\": {abs}}},"),
        " \"cases\": [".to_owned(),
        cases.join(",\n"),
        " ]".to_owned(),
        "}".to_owned(),
    ];
    let path = format!("{}/vectors/{name}.json", env!("CARGO_MANIFEST_DIR"));
    std::fs::write(&path, lines.join("\n") + "\n").expect("write");
    println!("wrote {path}");
}
