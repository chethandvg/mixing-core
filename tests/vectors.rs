// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! Golden-vector tests. The Python and WebAssembly bindings check the same
//! `vectors/*.json` cases, so all three implementations give the same answers.

use golden_vectors::{Outcome, f64_arg, i64_arg, str_arg};
use mixing_core as mc;
use serde_json::{Value, json};
use std::error::Error;

type Res = Result<Value, Box<dyn Error>>;

/// Argument `i` as a whole number of type `T`; out-of-range values (a negative
/// channel count, say) are rejected, as the Python and JavaScript bindings reject them.
fn int<T: TryFrom<i64>>(args: &[Value], i: usize) -> Result<T, Box<dyn Error>>
where
    T::Error: Error + 'static,
{
    Ok(T::try_from(i64_arg(args, i))?)
}

fn floats(args: &[Value], i: usize) -> Vec<f64> {
    let items = args[i].as_array().expect("an array of numbers");
    items
        .iter()
        .map(|v| v.as_f64().expect("a number"))
        .collect()
}

fn wholes(args: &[Value], i: usize) -> Vec<u64> {
    let items = args[i].as_array().expect("an array of whole numbers");
    items
        .iter()
        .map(|v| v.as_u64().expect("a whole number"))
        .collect()
}

/// Runs the crate's function `name`; `None` if there is no such function.
fn call(name: &str, a: &[Value]) -> Option<Res> {
    let x = |i| f64_arg(a, i);
    let v = |i| floats(a, i);
    let run = |f: &dyn Fn() -> Res| Some(f());
    match name {
        "lowpass_coefficients" => run(&|| Ok(json!(mc::lowpass_coefficients(x(0), x(1), x(2))?))),
        "highpass_coefficients" => run(&|| Ok(json!(mc::highpass_coefficients(x(0), x(1), x(2))?))),
        "allpass_coefficients" => run(&|| Ok(json!(mc::allpass_coefficients(x(0), x(1), x(2))?))),
        "split_response" => run(&|| Ok(json!(mc::split_response(int(a, 0)?, x(1))?))),
        "split" => run(&|| Ok(json!(mc::split(&v(0), int(a, 1)?, int(a, 2)?)?))),
        "eq" => run(&|| Ok(json!(mc::eq(&v(0), int(a, 1)?, int(a, 2)?, &v(3))?))),
        "filter_cutoff" => run(&|| Ok(json!(mc::filter_cutoff(x(0), int(a, 1)?)?))),
        "filter_q" => run(&|| Ok(json!(mc::filter_q(x(0))?))),
        "filter_mix" => run(&|| Ok(json!(mc::filter_mix(x(0))?))),
        "dj_filter" => run(&|| {
            Ok(json!(mc::dj_filter(
                &v(0),
                int(a, 1)?,
                int(a, 2)?,
                x(3),
                x(4)
            )?))
        }),
        "crossfade_gains" => run(&|| {
            let curve = mc::Curve::from_name(str_arg(a, 1))?;
            Ok(json!(mc::crossfade_gains(x(0), curve)?))
        }),
        "limit" => run(&|| {
            Ok(json!(mc::limit(
                &v(0),
                int(a, 1)?,
                int(a, 2)?,
                x(3),
                x(4),
                x(5)
            )?))
        }),
        "limiter_latency" => run(&|| Ok(json!(mc::limiter_latency(int(a, 0)?, x(1))?))),
        "play" => run(&|| {
            Ok(json!(mc::play(
                &v(0),
                int(a, 1)?,
                x(2),
                x(3),
                int(a, 4)?,
                str_arg(a, 5)
            )?))
        }),
        "position_after" => run(&|| Ok(json!(mc::position_after(x(0), &v(1), &wholes(a, 2))?))),
        "key_lock" => run(&|| Ok(json!(mc::key_lock(&v(0), int(a, 1)?, int(a, 2)?, x(3))?))),
        "key_lock_timing" => run(&|| {
            let t = mc::key_lock_timing(int(a, 0)?, x(1))?;
            Ok(json!([
                t.start_frames,
                t.lookahead_frames,
                t.rate_change_frames
            ]))
        }),
        "beat_frames" => run(&|| Ok(json!(mc::beat_frames(x(0), x(1), int(a, 2)?)?))),
        "echo_delay" => run(&|| Ok(json!(mc::echo_delay(x(0), x(1), int(a, 2)?)?))),
        "echo_repeats" => run(&|| Ok(json!(mc::echo_repeats(x(0), x(1))?))),
        "echo" | "reverb" | "flanger" => run(&|| {
            Ok(json!(mc::fx_unit(
                &v(0),
                int(a, 1)?,
                int(a, 2)?,
                name,
                x(3),
                x(4),
                x(5)
            )?))
        }),
        "fx_unit" => run(&|| {
            Ok(json!(mc::fx_unit(
                &v(0),
                int(a, 1)?,
                int(a, 2)?,
                str_arg(a, 3),
                x(4),
                x(5),
                x(6)
            )?))
        }),
        "rate_to_cents" => run(&|| Ok(json!(mc::rate_to_cents(x(0))?))),
        "rate_for_bpm" => run(&|| Ok(json!(mc::rate_for_bpm(x(0), x(1))?))),
        _ => None,
    }
}

/// Maps each vector's `fn` name to this crate's implementation.
fn dispatch(name: &str, args: &[Value]) -> Outcome {
    call(name, args).map_or_else(|| Outcome::unknown(name, args), Outcome::from)
}

#[test]
fn golden_vectors() {
    golden_vectors::check_dir(concat!(env!("CARGO_MANIFEST_DIR"), "/vectors"), dispatch);
}
