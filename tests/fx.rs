// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! The effects unit. mix:ECHO-TIME (the echo's delay is the beat fraction in
//! frames), mix:ECHO-DECAY (its repeats fall below −90 dB in a stated number
//! of repeats), mix:FX-NO-CLICK (bringing an effect in or out, switching it and
//! changing its time, the tempo or the amount make no click), mix:FX-STABLE
//! (bounded output at the extreme settings), mix:REVERB-LEVEL and mix:FX-REST
//! (an effect that is out comes to rest at exactly 0, with no subnormal number
//! on the way, and then passes its input bit for bit).

use mixing_core::*;
use signal_core::SplitMix64;

const SR: u32 = 48_000;

/// A mono impulse at frame 0, `frames` long.
fn impulse(frames: usize) -> Vec<f64> {
    let mut x = vec![0.0; frames];
    x[0] = 1.0;
    x
}

#[test]
fn the_echo_comes_back_after_the_beat_fraction_exactly_at_three_tempi() {
    // At 48 kHz a beat of 100, 120 and 128 BPM is 28 800, 24 000 and 22 500 frames, so every
    // time of the effects unit is a whole number of frames: the echo must land on it exactly.
    for bpm in [100.0, 120.0, 128.0] {
        for beats in FX_TIMES {
            let d = echo_delay(beats, bpm, SR).unwrap();
            assert_eq!(
                d as f64,
                beats * 60.0 * 48_000.0 / bpm,
                "{beats} beats at {bpm} BPM"
            );
            let y = echo(&impulse(3 * d + 1), 1, SR, bpm, beats, 1.0).unwrap();
            let hits: Vec<usize> = (0..y.len()).filter(|&i| y[i] != 0.0).collect();
            assert_eq!(hits, [0, d, 2 * d, 3 * d], "{beats} beats at {bpm} BPM");
            assert_eq!(
                (y[d], y[2 * d]),
                (1.0, ECHO_FEEDBACK),
                "{beats} beats at {bpm} BPM"
            );
        }
    }
    // Where the beat fraction is not a whole number of frames, the nearest frame.
    for (sr, bpm) in [
        (44_100, 120.0),
        (48_000, 124.0),
        (48_000, 174.3),
        (96_000, 87.5),
    ] {
        for beats in FX_TIMES {
            let exact = beat_frames(beats, bpm, sr).unwrap();
            let d = echo_delay(beats, bpm, sr).unwrap();
            assert!(
                (d as f64 - exact).abs() <= 0.5,
                "{beats} beats at {bpm} BPM, {sr} Hz"
            );
            let y = echo(&impulse(d + 1), 1, sr, bpm, beats, 1.0).unwrap();
            assert!(y[d] == 1.0 && y[1..d].iter().all(|&v| v == 0.0));
        }
    }
}

#[test]
fn the_echo_keeps_time_with_a_new_tempo() {
    // The desk's tempo changes from 120 to 128 BPM: an impulse after the change comes back a
    // half beat of 128 BPM later (11 250 frames), not of 120 BPM (12 000).
    let mut u = FxUnit::new(SR, 1).unwrap();
    u.set_bpm(120.0).unwrap();
    u.set_beats(0.5).unwrap();
    u.set_amount(1.0).unwrap();
    u.set_engaged(true).unwrap();
    u.snap();
    let mut a = impulse(30_000);
    u.process(&mut a).unwrap();
    assert!(a[12_000] == 1.0 && a[24_000] == ECHO_FEEDBACK);
    u.set_bpm(128.0).unwrap();
    // The old repeats still ring; a new impulse 100 000 frames on, once they have fallen far.
    let mut b = vec![0.0; 200_000];
    u.process(&mut b[..100_000]).unwrap();
    b[100_000] = 1.0;
    u.process(&mut b[100_000..]).unwrap();
    let first = (100_001..200_000).find(|&i| b[i].abs() > 0.5).unwrap();
    assert_eq!(first - 100_000, 11_250);
}

#[test]
fn the_echo_falls_below_minus_90_db_after_21_more_repeats() {
    // Full amount: feedback ECHO_FEEDBACK (0.6), the most the unit gives. A burst of noise
    // shorter than the delay, so the repeats do not overlap: repeat k has 0.6^(k−1) of the
    // first's level, and from the 22nd on every sample is below −90 dB of the first's peak.
    let g = ECHO_FEEDBACK;
    let k = echo_repeats(g, -90.0).unwrap();
    assert_eq!(k, 21);
    let d = echo_delay(1.0, 120.0, SR).unwrap(); // half a second
    let mut rng = SplitMix64::new(3);
    let mut x = vec![0.0; (k as usize + 3) * d];
    x[..12_000]
        .iter_mut()
        .for_each(|v| *v = rng.uniform(-0.9, 0.9));
    let y = echo(&x, 1, SR, 120.0, 1.0, 1.0).unwrap();
    let peak = |r: usize| {
        y[r * d..r * d + 12_000]
            .iter()
            .fold(0.0f64, |m, v| m.max(v.abs()))
    };
    let first = peak(1);
    for r in 2..=(k as usize + 2) {
        let db = 20.0 * (peak(r) / first).log10();
        let want = 20.0 * g.powi(r as i32 - 1).log10();
        assert!(
            (db - want).abs() < 1e-9,
            "repeat {r}: {db} dB against {want}"
        );
        assert_eq!(db < -90.0, r > k as usize, "repeat {r}: {db:.2} dB");
    }
    println!(
        "full amount: repeat {} is {:.2} dB under the first, {:.1} s after it at 1 beat of 120 BPM; {:.1} s at 2 beats of 40 BPM",
        k + 1,
        20.0 * g.powi(k as i32).log10(),
        k as f64 * 0.5,
        k as f64 * 3.0
    );
}

/// The largest jump between neighbouring samples of either channel of stereo `y`, over frames `from..to`.
fn largest_jump(y: &[f64], from: usize, to: usize) -> f64 {
    (from.max(1)..to.min(y.len() / 2))
        .flat_map(|f| (0..2).map(move |c| (f, c)))
        .map(|(f, c)| (y[2 * f + c] - y[2 * (f - 1) + c]).abs())
        .fold(0.0, f64::max)
}

/// The engine's no-click measure (web-audio-kit tests/no_click.rs): the largest jump from 64
/// frames before `f` to 64 after its glides, against the sound's own largest step in the
/// steady stretches before and after plus what a straight 5 ms crossfade can add.
fn click(y: &[f64], f: usize, glide: usize) -> (f64, f64) {
    let own = largest_jump(y, f - 3000, f - 100).max(largest_jump(
        y,
        f + 3 * glide,
        f + 3 * glide + 3000,
    ));
    let peak = y[2 * (f - 3000)..2 * (f + 3 * glide + 3000)]
        .iter()
        .fold(0.0f64, |m, v| m.max(v.abs()));
    (
        largest_jump(y, f - 64, f + 2 * glide + 64),
        own + 2.0 * peak / glide as f64,
    )
}

type Change = Box<dyn Fn(&mut FxUnit)>;

/// A change of the unit's controls, which must be accepted.
fn change(f: impl Fn(&mut FxUnit) -> Result<()> + 'static) -> Change {
    Box::new(move |u| f(u).unwrap())
}

/// A 440 Hz tone at 0.5, stereo, through `unit`, with `changes` applied on their frames.
fn render(unit: &mut FxUnit, frames: usize, changes: &[(usize, Change)]) -> Vec<f64> {
    let mut y: Vec<f64> = (0..frames)
        .flat_map(|i| {
            let v = 0.5 * (std::f64::consts::TAU * 440.0 * i as f64 / 48_000.0).sin();
            [v, v]
        })
        .collect();
    let mut at = 0;
    for (f, change) in changes
        .iter()
        .chain([(frames, Box::new(|_: &mut FxUnit| {}) as Change)].iter())
    {
        unit.process(&mut y[2 * at..2 * f]).unwrap();
        change(unit);
        at = *f;
    }
    y
}

#[test]
fn bringing_effects_in_and_out_switching_them_and_moving_their_controls_make_no_click() {
    let glide = ramp_frames(SR).unwrap() as usize;
    let step = 24_000;
    let at = |i: usize| (i + 1) * step + 30; // not on a zero crossing
    let mut u = FxUnit::new(SR, 2).unwrap();
    let changes: Vec<(usize, Change)> = vec![
        (at(0), change(|u| u.set_engaged(true))), // echo, half a beat at 120 BPM
        (at(1), change(|u| u.set_beats(0.75))),
        (at(2), change(|u| u.set_bpm(126.0))),
        (at(3), change(|u| u.set_amount(0.9))),
        (at(4), change(|u| u.set_effect(Effect::Reverb))),
        (at(5), change(|u| u.set_beats(2.0))),
        (at(6), change(|u| u.set_effect(Effect::Flanger))),
        (at(7), change(|u| u.set_amount(1.0))),
        (at(8), change(|u| u.set_beats(0.25))),
        (at(9), change(|u| u.set_bpm(90.0))),
        (at(10), change(|u| u.set_engaged(false))),
        (at(11), change(|u| u.set_effect(Effect::Echo))),
        (at(12), change(|u| u.set_engaged(true))),
        (at(13), change(|u| u.set_power(false))),
        (at(14), change(|u| u.set_power(true))),
        (at(15), change(|u| u.set_beats(1.0))),
        (at(16), change(|u| u.set_engaged(false))),
    ];
    let frames = at(17) + 4 * step;
    let y = render(&mut u, frames, &changes);
    assert!(y.iter().all(|v| v.is_finite()));
    let mut worst: f64 = 0.0;
    // Each change, and where the echo's first repeat after it lands (a half and three quarters
    // of a beat at 120 and 126 BPM, and a beat at 90 BPM).
    let mut frames: Vec<usize> = changes.iter().map(|(f, _)| *f).collect();
    frames.extend([at(0) + 12_000, at(12) + echo_delay(0.25, 90.0, SR).unwrap()]);
    for f in frames {
        let (jump, bound) = click(&y, f, glide);
        println!("frame {f:>7}: largest jump {jump:.5}, bound {bound:.5}");
        assert!(jump <= bound, "a click at frame {f}: {jump} > {bound}");
        worst = worst.max(jump / bound);
    }
    println!("largest jump as a share of its bound: {worst:.3}");
}

#[test]
fn the_measure_catches_an_echo_that_starts_without_its_glide() {
    // An echo whose send jumps to 1 (snapped) starts its repeats mid-wave: the measure must flag it.
    let glide = ramp_frames(SR).unwrap() as usize;
    let mut e = Echo::new(SR, 2, 30_000).unwrap();
    e.set_delay(12_000).unwrap();
    e.set_feedback(0.5).unwrap();
    e.snap();
    let x: Vec<f64> = (0..60_000)
        .flat_map(|i| {
            let v = 0.5 * (std::f64::consts::TAU * 440.0 * i as f64 / 48_000.0).sin();
            [v, v]
        })
        .collect();
    let mut y = x.clone();
    let f = 20_030;
    e.add(&x[..2 * f], &mut y[..2 * f]).unwrap();
    e.set_send(1.0).unwrap();
    e.snap();
    e.add(&x[2 * f..], &mut y[2 * f..]).unwrap();
    let (jump, bound) = click(&y, f + 12_000, glide);
    println!(
        "a snapped send: jump {jump:.4}, {:.1} times the bound",
        jump / bound
    );
    assert!(jump > 2.0 * bound);
}

/// Stereo noise in ±`amp`, `frames` long.
fn noise(rng: &mut SplitMix64, frames: usize, amp: f64) -> Vec<f64> {
    (0..2 * frames).map(|_| rng.uniform(-amp, amp)).collect()
}

#[test]
fn every_effect_stays_bounded_at_its_extreme_settings() {
    let mut rng = SplitMix64::new(11);
    // The structs at their largest feedback, 0.95, with noise at full scale: what circulates
    // stays within 1 / (1 − 0.95) = 20 of the input (mix:FEEDBACK-BOUNDED).
    let x = noise(&mut rng, 96_000, 1.0);
    for delay in [1, 7, 4_800, 60_000] {
        let mut e = Echo::new(SR, 2, 60_000).unwrap();
        e.set_delay(delay).unwrap();
        for (r, v) in [(0, MAX_FEEDBACK), (1, 1.0), (2, 1.0)] {
            match r {
                0 => e.set_feedback(v),
                1 => e.set_level(v),
                _ => e.set_send(v),
            }
            .unwrap();
        }
        e.snap();
        let mut y = vec![0.0; x.len()];
        e.add(&x, &mut y).unwrap();
        let most = y.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        assert!(
            most.is_finite() && most <= 20.0,
            "echo, delay {delay}: {most}"
        );
    }
    for period in [2_400.0, 576_000.0] {
        let mut f = Flanger::new(SR, 2).unwrap();
        f.set_period(period).unwrap();
        f.set_feedback(MAX_FEEDBACK).unwrap();
        f.set_mix(0.5).unwrap();
        f.set_send(1.0).unwrap();
        f.snap();
        let mut y = x.clone();
        f.add(&x, &mut y).unwrap();
        let most = y.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        assert!(
            most.is_finite() && most <= 0.5 + 0.5 * 20.0,
            "flanger, period {period}: {most}"
        );
    }
    let mut r = Reverb::new(SR, 2).unwrap();
    r.set_time(REVERB_MAX_SECONDS).unwrap();
    r.set_send(1.0).unwrap();
    r.snap();
    let long = noise(&mut rng, 20 * 48_000, 1.0);
    let mut y = long.clone();
    r.add(&long, &mut y).unwrap();
    let most = y.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    println!("reverb, a 60 s tail, 20 s of noise at full scale: largest sample {most:.2}");
    assert!(most.is_finite() && most < 10.0);
    // The whole unit at the corners of its range, full amount, loud noise.
    let x = noise(&mut rng, 48_000, 1.0);
    for effect in Effect::ALL {
        for (beats, bpm) in [
            (FX_MIN_BEATS, FX_MAX_BPM),
            (FX_MAX_BEATS, FX_MIN_BPM),
            (FX_MIN_BEATS, FX_MIN_BPM),
            (FX_MAX_BEATS, FX_MAX_BPM),
        ] {
            let y = fx_unit(&x, 2, SR, effect.name(), bpm, beats, 1.0).unwrap();
            let most = y.iter().fold(0.0f64, |m, v| m.max(v.abs()));
            assert!(
                most.is_finite() && most < 10.0,
                "{effect:?}, {beats} beats at {bpm} BPM: {most}"
            );
        }
    }
}

#[test]
fn the_reverbs_tail_falls_by_60_db_in_its_time() {
    // Noise for 4 s, then silence: the tail's level falls by about 60 dB over the time set
    // (the low band exactly by the gains; the damping takes the high band down sooner).
    let mut rng = SplitMix64::new(5);
    for t in [0.5, 2.0] {
        let mut r = Reverb::new(SR, 2).unwrap();
        r.set_time(t).unwrap();
        r.set_send(1.0).unwrap();
        r.snap();
        let on = 4 * 48_000;
        let frames = on + ((t + 0.5) * 48_000.0) as usize;
        let mut x = noise(&mut rng, frames, 0.5);
        x[2 * on..].iter_mut().for_each(|v| *v = 0.0);
        let mut y = vec![0.0; x.len()];
        r.add(&x, &mut y).unwrap();
        let level = |from: f64| {
            let a = on + (from * 48_000.0) as usize;
            let w = &y[2 * a..2 * (a + 2400)];
            10.0 * (w.iter().map(|v| v * v).sum::<f64>() / w.len() as f64).log10()
        };
        let drop = level(0.05) - level(0.05 + t);
        println!("tail of {t} s: falls {drop:.1} dB over {t} s");
        assert!((55.0..75.0).contains(&drop), "{t} s: {drop} dB");
    }
}

#[test]
fn a_new_reverb_time_or_tempo_changes_how_fast_the_tail_falls_not_its_level() {
    // The reverb at full amount with noise going in (or stopped at the change): from 5 to 25 ms
    // after a change of its time or of the tempo, the tail is what its lines already held (each is
    // at least 31 ms long), so its level must stay within 1 dB of the same run without the change.
    // A level correction applied to what leaves the reverb, not to what enters it, rescaled that
    // tail at once: up to 12 dB louder for 2 -> 1/16 beat at 40 BPM.
    let mut rng = SplitMix64::new(13);
    let at = 2 * 48_000;
    let x = noise(&mut rng, at + 4_800, 0.5);
    type Set = fn(&mut FxUnit) -> Result<()>;
    let cases: [(&str, f64, f64, Set, bool); 7] = [
        ("2 -> 1/4 beat", 120.0, 2.0, |u| u.set_beats(0.25), true),
        (
            "2 -> 1/4 beat, input stopped",
            120.0,
            2.0,
            |u| u.set_beats(0.25),
            false,
        ),
        ("1/4 -> 2 beats", 120.0, 0.25, |u| u.set_beats(2.0), true),
        ("1 -> 1/2 beat", 120.0, 1.0, |u| u.set_beats(0.5), true),
        (
            "2 -> 1/16 beat at 40 BPM",
            40.0,
            2.0,
            |u| u.set_beats(FX_MIN_BEATS),
            true,
        ),
        (
            "40 -> 300 BPM at 2 beats",
            40.0,
            2.0,
            |u| u.set_bpm(300.0),
            true,
        ),
        (
            "300 -> 40 BPM at 2 beats",
            300.0,
            2.0,
            |u| u.set_bpm(40.0),
            true,
        ),
    ];
    let mut worst: f64 = 0.0;
    for (name, bpm, beats, set, input) in cases {
        let tail = |change: bool| {
            let mut u = FxUnit::new(SR, 2).unwrap();
            u.set_bpm(bpm).unwrap();
            u.set_effect(Effect::Reverb).unwrap();
            u.set_beats(beats).unwrap();
            u.set_amount(1.0).unwrap();
            u.set_engaged(true).unwrap();
            u.snap();
            let mut dry = x.clone();
            if !input {
                dry[2 * at..].fill(0.0);
            }
            let mut y = dry.clone();
            u.process(&mut y[..2 * at]).unwrap();
            if change {
                set(&mut u).unwrap();
            }
            u.process(&mut y[2 * at..]).unwrap();
            let (a, b) = (2 * (at + 240), 2 * (at + 1_200));
            let e: f64 = (a..b).map(|i| (y[i] - dry[i]).powi(2)).sum();
            10.0 * (e / (b - a) as f64).log10()
        };
        let (with, without) = (tail(true), tail(false));
        println!("{name}: the tail 5 to 25 ms after it {with:.2} dB, without it {without:.2} dB");
        worst = worst.max((with - without).abs());
    }
    println!("largest difference {worst:.3} dB");
    assert!(worst <= 1.0, "the tail's level jumped by {worst} dB");
}

#[test]
fn the_reverbs_tail_keeps_its_energy_in_the_low_and_mid_bands_at_every_time() {
    // The split's low and mid bands of an impulse through the reverb, at tails from 0.05 to 12 s:
    // the tail's energy within 2 dB of what entered (the high band fades sooner in a long tail).
    for t in [0.05, 0.5, 2.0, 12.0] {
        let n = ((t * 2.5 + 0.5) * 48_000.0) as usize;
        let mut imp = vec![0.0; 2 * n];
        imp[..2].fill(1.0);
        let bands = split(&imp, 2, SR).unwrap();
        let mut row = String::new();
        for (name, b) in ["low", "mid", "high"].iter().zip(&bands) {
            let mut r = Reverb::new(SR, 2).unwrap();
            r.set_time(t).unwrap();
            r.set_send(1.0).unwrap();
            r.snap();
            let mut out = vec![0.0; 2 * n];
            r.add(b, &mut out).unwrap();
            let energy =
                |s: &[f64], c: usize| s.iter().skip(c).step_by(2).map(|v| v * v).sum::<f64>();
            let db = [0, 1].map(|c| 10.0 * (energy(&out, c) / energy(b, c)).log10());
            row += &format!(" {name} {:.2}/{:.2} dB", db[0], db[1]);
            if *name != "high" {
                assert!(db.iter().all(|d| d.abs() <= 2.0), "{t} s, {name}: {db:?}");
            }
        }
        println!("tail of {t:>5} s:{row}");
    }
}

#[test]
fn an_effect_that_is_out_comes_to_rest_at_zero_and_then_passes_its_input() {
    // Noise through each effect at full amount, then it is taken out, and silence follows: the
    // output never holds a subnormal number, reaches exactly 0, the unit comes to rest, and from
    // then on gives its input bit for bit.
    let mut rng = SplitMix64::new(9);
    for (effect, beats, bpm) in [
        ("echo", 1.0, 120.0),
        ("reverb", 0.5, 120.0),
        ("flanger", 2.0, 40.0),
    ] {
        let mut u = FxUnit::new(SR, 2).unwrap();
        u.set_bpm(bpm).unwrap();
        u.set_effect(Effect::from_name(effect).unwrap()).unwrap();
        u.set_beats(beats).unwrap();
        u.set_amount(1.0).unwrap();
        u.set_engaged(true).unwrap();
        let mut x = noise(&mut rng, 48_000, 0.8);
        u.process(&mut x).unwrap();
        u.set_engaged(false).unwrap();
        let mut seconds = 0.0;
        let block = 4800;
        while !u.idle() {
            let mut q = vec![0.0; 2 * block];
            u.process(&mut q).unwrap();
            assert!(
                q.iter().all(|v| *v == 0.0 || v.abs() >= f64::MIN_POSITIVE),
                "{effect}: a subnormal sample"
            );
            seconds += block as f64 / 48_000.0;
            assert!(seconds < 120.0, "{effect} does not come to rest");
        }
        println!("{effect}: at rest {seconds:.1} s after it was taken out");
        let y = noise(&mut rng, 4_000, 0.8);
        let mut z = y.clone();
        u.process(&mut z).unwrap();
        assert!(
            z.iter().zip(&y).all(|(a, b)| a.to_bits() == b.to_bits()),
            "{effect}"
        );
    }
}

#[test]
fn a_tiny_amount_is_no_amount_and_sends_out_no_subnormal_number() {
    // After noise, an amount that is still accepted but too small to hear (1e-300, 1e-305) makes no
    // effect send out a subnormal number: it is taken as 0.
    let mut rng = SplitMix64::new(11);
    for effect in ["echo", "reverb", "flanger"] {
        for amount in [1e-300, 1e-305] {
            let mut u = FxUnit::new(SR, 2).unwrap();
            u.set_effect(Effect::from_name(effect).unwrap()).unwrap();
            u.set_amount(1.0).unwrap();
            u.set_engaged(true).unwrap();
            let mut x = noise(&mut rng, 48_000, 0.8);
            u.process(&mut x).unwrap();
            u.set_amount(amount).unwrap();
            let mut subnormal = 0;
            for _ in 0..40 {
                let mut q = vec![0.0; 2 * 4800];
                u.process(&mut q).unwrap();
                subnormal += q
                    .iter()
                    .filter(|v| **v != 0.0 && v.abs() < f64::MIN_POSITIVE)
                    .count();
            }
            assert_eq!(subnormal, 0, "{effect} at amount {amount}");
        }
    }
}

#[test]
fn the_unit_the_reverb_and_the_flanger_refuse_a_sample_rate_past_fx_max_sr() {
    // Their memory grows with the rate: past FX_MAX_SR each is a plain error, never a huge allocation
    // (the reverb at u32::MAX would want about 13 GB, computed).
    assert!(FxUnit::new(FX_MAX_SR, 2).is_ok());
    assert!(Reverb::new(FX_MAX_SR, 2).is_ok());
    assert!(Flanger::new(FX_MAX_SR, 2).is_ok());
    for sr in [FX_MAX_SR + 1, u32::MAX] {
        assert!(FxUnit::new(sr, 2).is_err(), "the unit at {sr} Hz");
        assert!(Reverb::new(sr, 2).is_err(), "the reverb at {sr} Hz");
        assert!(Flanger::new(sr, 2).is_err(), "the flanger at {sr} Hz");
    }
}
