// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! The key-keeping stage on signals whose right answer is known:
//! mix:KEYLOCK-IDENTITY, mix:KEYLOCK-PITCH, mix:KEYLOCK-TIMING,
//! mix:KEYLOCK-TRANSIENTS and mix:KEYLOCK-LOOKAHEAD. Most run at low sample
//! rates, where the frames are shorter, to keep the tests quick.

use mixing_core::*;
use signal_core::SplitMix64;
use std::f64::consts::TAU;

/// Interleaved stereo: the sum of sines at `hz`, the right channel `shift`
/// radians ahead, peak 0.4.
fn tone(hz: &[f64], frames: usize, sr: f64, shift: f64) -> Vec<f64> {
    (0..frames)
        .flat_map(|i| {
            let t = i as f64 / sr;
            let s = |ph: f64| {
                0.4 * hz.iter().map(|f| (TAU * f * t + ph).sin()).sum::<f64>() / hz.len() as f64
            };
            [s(0.0), s(shift)]
        })
        .collect()
}

/// `x` through a stage at `rate`, in blocks of `block` frames, lined up with
/// `x` (start delay removed), `round(frames / rate)` frames.
fn stretch(x: &[f64], sr: u32, rate: f64, transients: bool, block: usize) -> Vec<f64> {
    let mut st = KeyLock::new(sr, 2).unwrap();
    st.set_transients(transients);
    st.set_rate(rate).unwrap();
    let start = st.timing().start_frames;
    let n = ((x.len() / 2) as f64 / rate).round() as usize;
    let mut out = vec![0.0; 2 * (start + n)];
    let mut read = 0;
    let mut src = |b: &mut [f64]| {
        let k = b.len().min(x.len() - read);
        b[..k].copy_from_slice(&x[read..read + k]);
        read += k;
    };
    for chunk in out.chunks_mut(2 * block) {
        st.render(&mut src, chunk).unwrap();
    }
    out.split_off(2 * start)
}

fn channel(x: &[f64], c: usize) -> Vec<f64> {
    x.iter().skip(c).step_by(2).copied().collect()
}

/// The frequency of a tone from its upward zero crossings over the middle half
/// (linear interpolation between samples).
fn crossing_hz(x: &[f64], sr: f64) -> f64 {
    let (a, b) = (x.len() / 4, 3 * x.len() / 4);
    let ups: Vec<f64> = (a..b)
        .filter(|&i| x[i - 1] < 0.0 && x[i] >= 0.0)
        .map(|i| (i - 1) as f64 + x[i - 1] / (x[i - 1] - x[i]))
        .collect();
    (ups.len() - 1) as f64 * sr / (ups[ups.len() - 1] - ups[0])
}

#[test]
fn rate_one_gives_back_the_input() {
    // mix:KEYLOCK-IDENTITY: at rate 1 the output is the input within 1e-6, at
    // four sample rates, with noise and clicks so that the onset handling runs.
    let mut worst = 0.0f64;
    for sr in [8000u32, 44_100, 48_000, 96_000] {
        let mut rng = SplitMix64::new(u64::from(sr));
        let frames = (sr as usize) / 2;
        let mut x = tone(&[220.0, 331.0], frames, f64::from(sr), 0.3);
        for (i, v) in x.iter_mut().enumerate() {
            *v += 0.1 * rng.uniform(-1.0, 1.0) + if i % 9001 == 0 { 0.5 } else { 0.0 };
        }
        let y = key_lock(&x, 2, sr, 1.0).unwrap();
        assert_eq!(y.len(), x.len());
        let err = x
            .iter()
            .zip(&y)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, f64::max);
        worst = worst.max(err);
        assert!(err < 1e-6, "{sr} Hz: largest difference {err}");
    }
    println!("rate 1: largest difference {worst:e}");
}

#[test]
fn the_key_is_kept() {
    // mix:KEYLOCK-PITCH: a tone keeps its frequency within 0.1 cents at rates
    // from 0.5 to 2 (and the two channels their phase difference), also when
    // the channels are exactly opposite (R = −L), so that their sum is silent.
    let sr = 16_000.0;
    let rates = [0.5, 0.84, 0.92, 0.96, 1.04, 1.08, 1.16, 2.0];
    let cents = |y: &[f64], hz: f64| 1200.0 * (crossing_hz(&channel(y, 0), sr) / hz).log2();
    let mut worst = 0.0f64;
    for hz in [110.0, 440.0, 1000.0, 3000.0] {
        let x = tone(&[hz], 32_000, sr, 0.7);
        for rate in rates {
            let c = cents(&stretch(&x, 16_000, rate, true, BLOCK_FRAMES), hz);
            worst = worst.max(c.abs());
            assert!(c.abs() < 0.1, "{hz} Hz at {rate}: {c} cents");
        }
    }
    let mut worst_opposite = 0.0f64;
    for hz in [110.0, 440.0, 3000.0] {
        let x: Vec<f64> = tone(&[hz], 32_000, sr, 0.0)
            .chunks_exact(2)
            .flat_map(|f| [f[0], -f[0]])
            .collect();
        for rate in rates {
            let y = stretch(&x, 16_000, rate, true, BLOCK_FRAMES);
            assert!(y.chunks_exact(2).all(|f| f[1] == -f[0]), "R = −L kept");
            let c = cents(&y, hz);
            worst_opposite = worst_opposite.max(c.abs());
            assert!(c.abs() < 0.1, "R = −L, {hz} Hz at {rate}: {c} cents");
        }
    }
    println!("tones: largest shift {worst:.4} cents; with R = −L {worst_opposite:.4} cents");
    // Identical channels stay identical; a phase difference survives.
    let same = tone(&[440.0, 660.0], 16_000, sr, 0.0);
    let y = stretch(&same, 16_000, 1.08, true, BLOCK_FRAMES);
    assert_eq!(channel(&y, 0), channel(&y, 1));
    let x = tone(&[440.0], 32_000, sr, 0.7);
    let y = stretch(&x, 16_000, 1.08, true, BLOCK_FRAMES);
    let phase = |v: &[f64]| {
        let (mut s, mut c) = (0.0, 0.0);
        for (i, &u) in v.iter().enumerate().skip(v.len() / 4).take(v.len() / 2) {
            let a = TAU * 440.0 * i as f64 / sr;
            s += u * a.sin();
            c += u * a.cos();
        }
        c.atan2(s)
    };
    let d = (phase(&channel(&y, 1)) - phase(&channel(&y, 0)) + TAU) % TAU;
    assert!((d - 0.7).abs() < 0.01, "phase difference {d}");
}

#[test]
fn length_start_and_position_follow_the_rate() {
    // mix:KEYLOCK-TIMING: the start delay is silence, the stage then plays
    // input frame 0, its position follows the rate exactly, and a rate set
    // between calls applies from the stated frame.
    let sr = 16_000;
    let x = tone(&[300.0], 8000, f64::from(sr), 0.0);
    assert_eq!(key_lock(&x, 2, sr, 1.25).unwrap().len(), 2 * 6400);
    let mut st = KeyLock::new(sr, 2).unwrap();
    st.set_rate(1.08).unwrap();
    let t = st.timing();
    assert_eq!(t, key_lock_timing(sr, 1.08).unwrap());
    let mut src = |b: &mut [f64]| b.fill(0.3);
    let mut out = vec![1.0; 2 * t.start_frames];
    st.render(&mut src, &mut out).unwrap();
    assert!(out.iter().all(|&v| v == 0.0));
    assert_eq!(st.position(), (0, 0.0));
    let mut block = vec![0.0; 2 * 3000];
    st.render(&mut src, &mut block).unwrap();
    assert_eq!(
        st.position(),
        position_after(0.0, &[1.08], &[3000]).unwrap()
    );
    let most = block[2 * 2000..]
        .iter()
        .map(|v| (v - 0.3).abs())
        .fold(0.0, f64::max);
    assert!(most < 1e-3, "a steady input comes out as {most} off");
    // A change after 3000 frames applies from the next hop after
    // 3000 + rate_change_frames, rounded up.
    st.set_rate(0.9).unwrap();
    let hop = (t.start_frames / 8) as u64; // the overlap-add hop: 256 at 44.1/48 kHz
    let at = (3000 + t.rate_change_frames as u64) / hop * hop + hop;
    let mut rest = vec![0.0; 2 * (at as usize + 500 - 3000)];
    st.render(&mut src, &mut rest).unwrap();
    let want = position_after(0.0, &[1.08, 0.9], &[at, 500]).unwrap();
    assert_eq!(st.position(), want);
    assert_eq!(st.rate(), 0.9);
}

#[test]
fn a_click_comes_out_as_one_click_on_time() {
    // mix:KEYLOCK-TRANSIENTS: single-sample clicks over silence keep one peak
    // at their place in the new time (round(t / rate)), with the next largest
    // sample within 3 ms at least 15 dB down; without the onset handling a
    // click comes out doubled at some places.
    let sr = 44_100;
    let times: Vec<usize> = (0..12)
        .map(|k| 22_050 + k * 11_025 + (k * 37) % 256)
        .collect();
    let mut x = vec![0.0; 2 * 160_000];
    for &t in &times {
        x[2 * t] = 0.8;
        x[2 * t + 1] = 0.8;
    }
    let (mut worst_on, mut worst_off) = (f64::MIN, f64::MIN);
    for rate in [1.08, 0.92, 1.04, 0.96] {
        for (on, worst) in [(true, &mut worst_on), (false, &mut worst_off)] {
            let y = channel(&stretch(&x, sr, rate, on, BLOCK_FRAMES), 0);
            for &t in &times {
                let o = (t as f64 / rate).round() as usize;
                let w = 132; // 3 ms
                let p = (o - w..=o + w)
                    .max_by(|&a, &b| y[a].abs().total_cmp(&y[b].abs()))
                    .unwrap();
                let second = (o - w..=o + w)
                    .filter(|&i| i.abs_diff(p) > 4)
                    .map(|i| y[i].abs())
                    .fold(0.0, f64::max);
                let db = 20.0 * (second.max(1e-12) / y[p].abs()).log10();
                *worst = worst.max(db);
                if on {
                    // The lock's offset is rounded to whole frames once.
                    assert!(
                        p.abs_diff(o) <= 1,
                        "click at {t}, rate {rate}: at {p}, not {o}"
                    );
                }
            }
        }
    }
    println!("second peak: {worst_on:.1} dB with onset handling, {worst_off:.1} dB without");
    assert!(worst_on < -15.0 && worst_off > -15.0);
}

#[test]
fn onsets_are_found_where_the_attacks_start() {
    // mix:KEYLOCK-TRANSIENTS: decaying noise bursts (like an open hat) and a
    // tone with a noise attack (like a snare) over silence at 44.1 kHz are
    // each found once, within one block of 64 frames after their first
    // sample. In the percussive part, the split's pre-echo placed such onsets
    // hundreds of frames early.
    let sr = 44_100;
    let mut rng = SplitMix64::new(21);
    let times: Vec<i64> = (0..8)
        .map(|k| 11_025 + k * 13_230 + (k * 37) % 64)
        .collect();
    let mut x = vec![0.0; 2 * (times[7] as usize + 22_050)];
    for (k, &t) in times.iter().enumerate() {
        for i in 0..13_000 {
            let decay = (-6.9 * i as f64 / 13_230.0).exp(); // −60 dB after 0.3 s
            let tone = if k % 2 == 1 {
                0.4 * (TAU * 185.0 * i as f64 / 44_100.0).sin()
            } else {
                0.0
            };
            let v = decay * (0.4 * rng.uniform(-1.0, 1.0) + tone);
            let at = 2 * (t as usize + i);
            x[at] += v;
            x[at + 1] += v;
        }
    }
    let found = onsets_of(&x, sr, 1.08);
    let late: Vec<i64> = found.iter().zip(&times).map(|(f, t)| f - t).collect();
    println!("onsets found {late:?} frames after the attacks");
    assert_eq!(found.len(), times.len(), "found at {found:?}");
    assert!(late.iter().all(|d| (0..64).contains(d)), "{late:?}");
}

/// The onsets a stage finds in the interleaved stereo `x` played at `rate`
/// (all of them: the stage keeps the last 256).
fn onsets_of(x: &[f64], sr: u32, rate: f64) -> Vec<i64> {
    let mut st = KeyLock::new(sr, 2).unwrap();
    st.set_rate(rate).unwrap();
    let mut read = 0;
    let mut src = |b: &mut [f64]| {
        let k = b.len().min(x.len() - read);
        b[..k].copy_from_slice(&x[read..read + k]);
        read += k;
    };
    let mut out = vec![0.0; 2 * BLOCK_FRAMES];
    for _ in 0..(x.len() / 2) / BLOCK_FRAMES {
        st.render(&mut src, &mut out).unwrap();
    }
    assert!(st.onsets_found() <= 256, "more onsets than the stage keeps");
    st.recent_onsets().collect()
}

/// A band-limited sawtooth bass (every harmonic up to 5 kHz, at 1/k), mono,
/// playing `notes` (Hz) for `secs` each, with 5 ms fades at the note changes.
fn saw_bass(notes: &[f64], secs: f64, sr: f64, level: f64) -> Vec<f64> {
    let per = (secs * sr) as usize;
    let fade = 0.005 * sr;
    let mut ph = 0.0;
    (0..notes.len() * per)
        .map(|i| {
            let f0 = notes[i / per];
            ph += TAU * f0 / sr;
            let at = (i % per) as f64;
            let g = (at / fade).min((per as f64 - at) / fade).min(1.0);
            let k_max = (5000.0 / f0) as usize;
            let v: f64 = (1..=k_max).map(|k| (k as f64 * ph).sin() / k as f64).sum();
            level * g * v
        })
        .collect()
}

#[test]
fn a_bright_low_bass_gives_no_onsets_and_hides_no_hits() {
    // mix:KEYLOCK-TRANSIENTS: the harmonics of a sawtooth bass at 29 to 82 Hz
    // pulse once per period (12 to 34.5 ms), above 1 kHz too. Alone, it gives
    // no onset but its start; under drums, every hit is found once, from one
    // block of 64 frames before it (a bass pulse in the hit's block can set
    // the place; the onset lock starts 64 frames before an onset) to 3 ms
    // after, and nothing else but the bass's own note starts. The hold spans
    // at least 35 ms at every sample rate, so a 29 to 30 Hz bass (period 33
    // to 34.5 ms) gives no onsets at 48 kHz either (24 blocks of 64 frames,
    // 32 ms there, let its pulses through).
    let sr = 44_100;
    let srf = f64::from(sr);
    let notes = [41.2, 55.0, 61.7, 82.4];
    let alone = notes.map(|f0| (sr, f0));
    for (rate_hz, f0) in alone
        .into_iter()
        .chain([(48_000, 29.0), (48_000, 30.0), (sr, 29.0)])
    {
        let bass = saw_bass(&[f0], 3.0, f64::from(rate_hz), 0.15);
        let x: Vec<f64> = bass.iter().flat_map(|&v| [v, 0.9 * v]).collect();
        let found = onsets_of(&x, rate_hz, 1.08);
        println!("saw bass at {f0} Hz alone, {rate_hz} Hz, 3 s: onsets at {found:?}");
        assert!(found.len() <= 1, "{f0} Hz at {rate_hz} Hz: {found:?}");
    }
    // Drums at 112 bpm in sixteenths (134 ms apart) over the four notes:
    // closed hats, a snare (noise and a 185 Hz body), a rimshot (a 1.7 kHz
    // ring and a short click) and an open hat.
    let bass = saw_bass(&notes, 1.6, srf, 0.15);
    let mut x: Vec<f64> = bass.iter().flat_map(|&v| [v, 0.9 * v]).collect();
    let mut rng = SplitMix64::new(77);
    let step = (srf * 60.0 / 112.0 / 4.0) as usize;
    let hits: Vec<i64> = (0..44)
        .map(|k| (srf * 0.2) as i64 + (k * step) as i64)
        .collect();
    for (k, &t) in hits.iter().enumerate() {
        let (len, decay, tone, click) = match k % 4 {
            0 | 2 => (2200, 0.012, 0.0, 0.0),
            1 => (8000, 0.06, 185.0, 0.0),
            _ if k % 8 == 3 => (6000, 0.05, 1700.0, 0.6),
            _ => (11_000, 0.12, 0.0, 0.0),
        };
        for i in 0..len {
            let s = i as f64 / srf;
            let env = (-6.9 * s / (decay * 3.0)).exp();
            let noise = if tone == 1700.0 { 0.15 } else { 0.35 } * rng.uniform(-1.0, 1.0);
            let ring = if tone > 0.0 {
                0.3 * (TAU * tone * s).sin()
            } else {
                0.0
            };
            let c = if s < 0.0015 {
                click * rng.uniform(-1.0, 1.0)
            } else {
                0.0
            };
            let v = env * (noise + ring) + c;
            let at = 2 * (t as usize + i);
            if at + 1 < x.len() {
                x[at] += v;
                x[at + 1] += 0.95 * v;
            }
        }
    }
    let window = -63..=132;
    let found = onsets_of(&x, sr, 1.08);
    let at_hit: Vec<Option<i64>> = hits
        .iter()
        .map(|&t| found.iter().map(|&f| f - t).find(|d| window.contains(d)))
        .collect();
    let others: Vec<i64> = found
        .iter()
        .copied()
        .filter(|&f| hits.iter().all(|&t| !window.contains(&(f - t))))
        .collect();
    let late: Vec<i64> = at_hit.iter().flatten().copied().collect();
    println!(
        "{} onsets for {} hits over the bass; frames from each hit {late:?}; others at {others:?}",
        found.len(),
        hits.len()
    );
    assert!(
        at_hit.iter().all(Option::is_some),
        "a hit without its onset"
    );
    assert!(
        others.len() <= notes.len(),
        "onsets not at a hit: {others:?}"
    );
}

#[test]
fn look_ahead_stays_within_the_bound() {
    // mix:KEYLOCK-LOOKAHEAD: after every call the stage has read at most
    // lookahead_frames beyond the input position it plays.
    let sr = 16_000;
    let mut rng = SplitMix64::new(4);
    for rate in [0.5, 0.92, 1.0, 1.08, 2.0] {
        let mut st = KeyLock::new(sr, 2).unwrap();
        st.set_rate(rate).unwrap();
        let bound = st.timing().lookahead_frames as f64;
        let mut noise = SplitMix64::new(9);
        let mut src = |b: &mut [f64]| {
            for v in b.iter_mut() {
                *v = 0.2 * (noise.next_f64() - 0.5);
            }
        };
        let mut most = 0.0f64;
        for _ in 0..300 {
            let n = (rng.next_u64() % 300 + 1) as usize;
            let mut out = vec![0.0; 2 * n];
            st.render(&mut src, &mut out).unwrap();
            let (w, f) = st.position();
            let ahead = st.pulled() as f64 - (w as f64 + f).max(0.0);
            most = most.max(ahead);
            assert!(ahead <= bound, "rate {rate}: {ahead} > {bound}");
        }
        println!("rate {rate}: read ahead at most {most} of {bound} frames");
    }
    // After a change of rate the reads made at the old rate stay: right after
    // a fall the stage can be beyond the new rate's bound, never beyond the
    // fastest rate's (key_lock_timing at KEYLOCK_MAX_RATE, the size for an
    // engine's buffer), and within the new bound again once what it read at
    // the old rate has played.
    let most_bound = key_lock_timing(sr, KEYLOCK_MAX_RATE)
        .unwrap()
        .lookahead_frames as f64;
    for (from, to) in [(2.0, 0.5), (0.5, 2.0), (1.16, 0.84), (0.84, 1.16)] {
        let mut st = KeyLock::new(sr, 2).unwrap();
        st.set_rate(from).unwrap();
        let mut noise = SplitMix64::new(5);
        let mut src = |b: &mut [f64]| {
            for v in b.iter_mut() {
                *v = 0.2 * (noise.next_f64() - 0.5);
            }
        };
        let (mut played, mut set_at) = (0usize, None);
        let (mut over, mut last_over) = (0.0f64, 0usize);
        while played < 60_000 {
            let n = (rng.next_u64() % 300 + 1) as usize;
            let mut out = vec![0.0; 2 * n];
            st.render(&mut src, &mut out).unwrap();
            played += n;
            if set_at.is_none() && played >= 20_000 {
                st.set_rate(to).unwrap();
                set_at = Some(played);
            }
            let (w, f) = st.position();
            let ahead = st.pulled() as f64 - (w as f64 + f).max(0.0);
            assert!(
                ahead <= most_bound,
                "{from} to {to}: {ahead} > {most_bound}"
            );
            let now = st.timing().lookahead_frames as f64;
            if ahead > now {
                (over, last_over) = (over.max(ahead - now), played);
            }
        }
        let since = last_over.saturating_sub(set_at.unwrap());
        println!(
            "{from} to {to}: at most {over} frames beyond the new bound, the last {since} output frames after the change"
        );
        // What was read at the old rate plays out at the new one.
        let old = key_lock_timing(sr, from).unwrap();
        let settle = old.rate_change_frames + (old.lookahead_frames as f64 / to) as usize;
        assert!(
            since <= settle,
            "{from} to {to}: still beyond after {since}"
        );
    }
}

#[test]
fn huge_input_samples_leave_the_output_finite() {
    // mix:INPUT-VALIDATION: a sample beyond the 32-bit float range (1e39,
    // f64::MAX) is clamped to ±1e9 before it is stored, so it cannot become
    // infinite; and no sum overflows inside, even for a stretch of noise at
    // 1e30. Infinite and NaN samples are silence (bad_input_is_refused).
    let sr = 48_000;
    let frames = 4 * 48_000;
    let mut rng = SplitMix64::new(3);
    let mut x: Vec<f64> = (0..2 * frames)
        .map(|_| 0.3 * rng.uniform(-1.0, 1.0))
        .collect();
    for (at, v) in [(24_000, 1e39), (48_000, f64::MAX), (72_001, -f64::MAX)] {
        x[2 * at] = v;
    }
    for v in &mut x[2 * 96_000..2 * 105_600] {
        *v *= 1e30;
    }
    let y = key_lock(&x, 2, sr, 1.08).unwrap();
    let bad = y.iter().filter(|v| !v.is_finite()).count();
    let tail = y[y.len() - 2 * 24_000..]
        .iter()
        .fold(0.0f64, |m, v| m.max(v.abs()));
    println!("{bad} non-finite samples; the last 0.5 s peaks at {tail}");
    assert_eq!(bad, 0);
    assert!(tail < 1.5, "the output did not come back: {tail}");
}

#[test]
fn bad_input_is_refused() {
    // mix:INPUT-VALIDATION for the stage.
    assert!(KeyLock::new(4000, 2).is_err());
    assert!(KeyLock::new(KEYLOCK_MAX_SR + 1, 2).is_err());
    assert!(KeyLock::new(48_000, 0).is_err());
    let mut st = KeyLock::new(48_000, 2).unwrap();
    for r in [0.49, 2.01, f64::NAN, f64::INFINITY] {
        assert_eq!(st.set_rate(r).unwrap_err().name(), "rate");
    }
    assert!(st.render(|_: &mut [f64]| {}, &mut [0.0; 3]).is_err());
    assert!(key_lock(&[0.0; 3], 2, 48_000, 1.0).is_err());
    assert!(key_lock(&[0.0; 4], 2, 48_000, 0.3).is_err());
    // Non-finite input is taken as silence.
    let mut out = vec![0.0; 2 * 4096];
    st.render(|b: &mut [f64]| b.fill(f64::NAN), &mut out)
        .unwrap();
    assert!(out.iter().all(|v| *v == 0.0));
    assert_eq!((st.channels(), st.transients()), (2, true));
}
