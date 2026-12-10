// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! Property tests over many inputs, for what single golden vectors cannot show:
//! the proved identities in the floating-point code, exactness where the code
//! promises it, and NaN or infinite input (which JSON cannot hold). Each test
//! prints the largest error it measured (`cargo test -- --nocapture`).

use mixing_core::*;
use signal_core::SplitMix64;
use std::f64::consts::PI;

const RATES: [u32; 6] = [8000, 22_050, 44_100, 48_000, 96_000, 192_000];

fn noise(rng: &mut SplitMix64, n: usize, amp: f64) -> Vec<f64> {
    (0..n).map(|_| rng.uniform(-amp, amp)).collect()
}

fn db(x: f64) -> f64 {
    20.0 * x.log10()
}

/// `n` frequencies spaced evenly in pitch from 10 Hz to 0.98 of the Nyquist frequency.
fn grid(sr: u32, n: usize) -> impl Iterator<Item = f64> {
    let (lo, hi) = (10.0_f64, 0.49 * sr as f64);
    (0..n).map(move |i| lo * (hi / lo).powf(i as f64 / (n - 1) as f64))
}

/// The discrete-time Fourier transform of `h` at `f` Hz, as (re, im).
fn dtft(h: &[f64], sr: u32, f: f64) -> (f64, f64) {
    let w = 2.0 * PI * f / sr as f64;
    h.iter().enumerate().fold((0.0, 0.0), |(re, im), (n, &v)| {
        let (s, c) = (w * n as f64).sin_cos();
        (re + v * c, im - v * s)
    })
}

/// mix:SPLIT-FLAT-CODE, from the coefficients: |low + mid + high| = 1 within 1e-10
/// (the rounding of the coefficients breaks the exact identity only slightly).
#[test]
fn split_sum_is_flat_from_the_coefficients() {
    let mut worst = 0.0_f64;
    let mut lines = vec![];
    for sr in RATES {
        let mut at_rate = (0.0_f64, 0.0);
        for f in grid(sr, 400) {
            let [_, _, _, sum] = split_response(sr, f).unwrap();
            if (sum - 1.0).abs() > at_rate.0 {
                at_rate = ((sum - 1.0).abs(), f);
            }
        }
        lines.push(format!("{sr} Hz: {:.1e} at {:.0} Hz", at_rate.0, at_rate.1));
        worst = worst.max(at_rate.0);
    }
    println!(
        "split sum from coefficients, max |H - 1| per rate: {}",
        lines.join("; ")
    );
    assert!(worst < 1e-10);
}

/// mix:SPLIT-FLAT-CODE, from the running processor: the impulse response of
/// low + mid + high has magnitude 1 within 1e-9 at every frequency, and each
/// band matches `split_response`.
#[test]
fn split_sum_is_flat_in_the_running_filters() {
    let mut worst_sum = 0.0_f64;
    let mut worst_band = 0.0_f64;
    for (sr, n) in [
        (8000, 4096),
        (44_100, 8192),
        (48_000, 8192),
        (96_000, 16384),
    ] {
        let mut s = Split::new(sr, 2).unwrap();
        let mut x = vec![0.0; 2 * n];
        (x[0], x[1]) = (1.0, 1.0);
        let (mut l, mut m, mut h) = (vec![0.0; 2 * n], vec![0.0; 2 * n], vec![0.0; 2 * n]);
        for (i, block) in x.chunks(2 * BLOCK_FRAMES).enumerate() {
            let r = i * 2 * BLOCK_FRAMES..i * 2 * BLOCK_FRAMES + block.len();
            s.process(block, &mut l[r.clone()], &mut m[r.clone()], &mut h[r])
                .unwrap();
        }
        let left = |v: &[f64]| v.iter().step_by(2).copied().collect::<Vec<_>>();
        let (l, m, h) = (left(&l), left(&m), left(&h));
        let sum: Vec<f64> = (0..n).map(|i| l[i] + m[i] + h[i]).collect();
        for f in grid(sr, 60) {
            let (re, im) = dtft(&sum, sr, f);
            worst_sum = worst_sum.max((re.hypot(im) - 1.0).abs());
            let want = split_response(sr, f).unwrap();
            for (band, w) in [&l, &m, &h].into_iter().zip(want) {
                let (re, im) = dtft(band, sr, f);
                worst_band = worst_band.max((re.hypot(im) - w).abs());
            }
        }
    }
    println!(
        "split sum from impulse responses: max |H - 1| = {worst_sum:e}; bands vs split_response: {worst_band:e}"
    );
    assert!(worst_sum < 1e-9 && worst_band < 1e-9);
}

/// mix:SPLIT-BANDS: each band is −6.02 dB at its crossover, and a killed band's
/// own frequencies are left far down in the sum of the other two.
#[test]
fn bands_cross_at_minus_six_db_and_kills_go_deep() {
    for sr in [44_100, 48_000, 96_000] {
        let at = |f| split_response(sr, f).unwrap();
        let [l, m, _, _] = at(LOW_MID_HZ);
        let [_, m2, h2, _] = at(MID_HIGH_HZ);
        assert!((db(l) + 6.0206).abs() < 0.01, "{}", db(l));
        assert!((db(m2) + 6.0206).abs() < 0.01 && (db(h2) + 6.0206).abs() < 0.01);
        assert!((db(m) + 6.0206).abs() < 0.01, "{}", db(m));
    }
    let mut lines = vec![];
    for (band, f) in [
        (Band::Low, 50.0),
        (Band::Mid, 790.0),
        (Band::High, 12_500.0),
    ] {
        let x: Vec<f64> = (0..48_000)
            .map(|i| (2.0 * PI * f * i as f64 / 48_000.0).sin())
            .collect();
        let mut e = ThreeBandEq::new(48_000, 1).unwrap();
        e.set_kill(band, true);
        e.snap();
        let mut y = x.clone();
        e.process(&mut y).unwrap();
        let tail = |v: &[f64]| v[24_000..].iter().fold(0.0_f64, |a, b| a.max(b.abs()));
        let left = db(tail(&y) / tail(&x));
        lines.push(format!("{band:?} kill at {f} Hz: {left:.1} dB"));
        assert!(left < -30.0, "{band:?} {left}");
    }
    println!("{}", lines.join("; "));
}

/// mix:EQ-UNITY and mix:EQ-KILL: with every gain at 1 the EQ is the split's sum,
/// bit for bit; a killed band is removed exactly once its glide is over.
#[test]
fn eq_at_unity_is_the_split_sum_and_kill_is_exact() {
    let mut rng = SplitMix64::new(3);
    let x = noise(&mut rng, 2 * 3000, 1.0);
    let [l, m, h] = split(&x, 2, 44_100).unwrap();
    let unity = eq(&x, 2, 44_100, &[1.0, 1.0, 1.0]).unwrap();
    for i in 0..x.len() {
        assert_eq!(unity[i], l[i] + m[i] + h[i]);
    }
    let mut e = ThreeBandEq::new(44_100, 2).unwrap();
    e.set_kill(Band::Low, true);
    let mut y = x.clone();
    e.process(&mut y).unwrap();
    let ramp = 2 * (44_100.0 * RAMP_SECONDS).round() as usize;
    for i in ramp..x.len() {
        assert_eq!(y[i], m[i] + h[i], "frame {}", i / 2);
    }
    e.set_gain_db(Band::Mid, 6.0).unwrap();
    assert!(e.set_gain(Band::High, -1.0).is_err() && e.set_gain_db(Band::High, f64::NAN).is_err());
}

/// mix:FILTER-NEUTRAL: in the middle the sound passes unchanged, bit for bit,
/// also after the control has been away and come back.
#[test]
fn filter_middle_passes_the_sound_unchanged() {
    let mut rng = SplitMix64::new(4);
    let x = noise(&mut rng, 2 * 20_000, 1.5);
    let mut f = DjFilter::new(48_000, 2).unwrap();
    let mut y = x.clone();
    f.process(&mut y[..2 * 5000]).unwrap();
    assert!(
        y[..10_000]
            .iter()
            .zip(&x)
            .all(|(a, b)| a.to_bits() == b.to_bits())
    );
    f.set_control(-0.7).unwrap();
    f.set_edge(0.8).unwrap();
    f.process(&mut y[10_000..20_000]).unwrap();
    f.set_control(0.0).unwrap();
    f.process(&mut y[20_000..]).unwrap();
    let back = 20_000 + 2 * (48_000.0 * RAMP_SECONDS) as usize;
    assert!(
        y[back..]
            .iter()
            .zip(&x[back..])
            .all(|(a, b)| a.to_bits() == b.to_bits())
    );
    assert!(y[10_000..20_000] != x[10_000..20_000]);
}

/// mix:FILTER-SIDES: the control's two ends remove a 1 kHz tone, and at a fixed
/// setting the filter equals the bilinear-transform section with the same
/// cutoff and Q.
#[test]
fn filter_sides_cut_and_match_the_biquad() {
    let sr = 48_000;
    let tone: Vec<f64> = (0..sr as usize)
        .map(|i| (2.0 * PI * 1000.0 * i as f64 / sr as f64).sin())
        .collect();
    let peak = |v: &[f64]| v[24_000..].iter().fold(0.0_f64, |a, b| a.max(b.abs()));
    let mut lines = vec![];
    for k in [-1.0, 1.0] {
        let y = dj_filter(&tone, 1, sr, k, 0.0).unwrap();
        let left = db(peak(&y));
        lines.push(format!("k = {k}: 1 kHz at {left:.1} dB"));
        assert!(left < -40.0, "{k} {left}");
    }
    println!("{}", lines.join("; "));
    let mut rng = SplitMix64::new(5);
    let x = noise(&mut rng, 4000, 1.0);
    let mut worst = 0.0_f64;
    for (k, edge) in [
        (-0.9, 0.0),
        (-0.3, 0.5),
        (-0.06, 1.0),
        (0.06, 0.2),
        (0.5, 0.0),
        (1.0, 1.0),
    ] {
        let y = dj_filter(&x, 1, sr, k, edge).unwrap();
        let (f, q) = (filter_cutoff(k, sr).unwrap(), filter_q(edge).unwrap());
        let b = if k < 0.0 {
            Biquad::lowpass(sr as f64, f, q)
        } else {
            Biquad::highpass(sr as f64, f, q)
        }
        .unwrap();
        let mut s = [0.0; 2];
        for (&xi, &yi) in x.iter().zip(&y) {
            worst = worst.max((b.tick(&mut s, xi) - yi).abs());
        }
    }
    println!("filter vs biquad at fixed settings: max difference {worst:e}");
    assert!(worst < 1e-11);
}

/// mix:FILTER-SIDES: sweeping the control end to end, also abruptly, keeps the
/// output finite and bounded.
#[test]
fn filter_sweeps_stay_bounded() {
    let mut rng = SplitMix64::new(6);
    let mut f = DjFilter::new(44_100, 1).unwrap();
    let mut worst = 0.0_f64;
    for i in 0..2000 {
        let k = if i % 7 == 0 {
            rng.uniform(-1.0, 1.0)
        } else {
            (i as f64 / 300.0).sin()
        };
        f.set_control(k).unwrap();
        f.set_edge(rng.next_f64()).unwrap();
        let mut b = noise(&mut rng, BLOCK_FRAMES, 1.0);
        f.process(&mut b).unwrap();
        worst = worst.max(b.iter().fold(0.0_f64, |a, v| a.max(v.abs())));
        assert!(b.iter().all(|v| v.is_finite()));
    }
    println!("filter sweep: largest output {worst:.3} for input within 1");
    assert!(worst < 2.0 * EDGE_MAX_Q);
}

/// mix:CROSSFADE-CODE: in floating point the smooth law keeps a² + b² within
/// 1e-15 of 1, is exactly symmetric, and B's gain never falls as x rises;
/// the sharp law's gains are exact.
#[test]
fn crossfade_laws_in_floating_point() {
    let mut worst = 0.0_f64;
    let mut last_b = -1.0;
    let n = 200_000;
    for i in 0..=n {
        let x = i as f64 / n as f64;
        let [a, b] = crossfade_gains(x, Curve::Smooth).unwrap();
        worst = worst.max((a * a + b * b - 1.0).abs());
        assert_eq!(a, crossfade_gains(1.0 - x, Curve::Smooth).unwrap()[1]);
        assert!(b >= last_b, "{x}");
        last_b = b;
        let [sa, sb] = crossfade_gains(x, Curve::Sharp).unwrap();
        assert_eq!(sb, (x / SHARP_CUT_WIDTH).min(1.0));
        assert_eq!(sa, ((1.0 - x) / SHARP_CUT_WIDTH).min(1.0));
    }
    let mut rng = SplitMix64::new(7);
    for _ in 0..100_000 {
        let [a, b] = crossfade_gains(rng.next_f64(), Curve::Smooth).unwrap();
        worst = worst.max((a * a + b * b - 1.0).abs());
    }
    println!("smooth crossfade: max |a^2 + b^2 - 1| = {worst:e}");
    assert!(worst <= 1e-15);
    // The processor applies exactly these gains once its glide is over.
    let mut xf = Crossfader::new(48_000, 2).unwrap();
    xf.set_curve(Curve::Sharp);
    xf.set_position(0.97).unwrap();
    xf.snap();
    let (a, b) = (noise(&mut rng, 256, 1.0), noise(&mut rng, 256, 1.0));
    let mut out = vec![0.0; 256];
    xf.process(&a, &b, &mut out).unwrap();
    let [ga, gb] = crossfade_gains(0.97, Curve::Sharp).unwrap();
    assert!((0..256).all(|i| out[i] == ga * a[i] + gb * b[i]));
}

/// A test signal that is hard on a limiter: loud noise, bursts, single spikes,
/// square waves, silence, and NaN and infinite samples.
fn hard_signal(rng: &mut SplitMix64, frames: usize, channels: usize) -> Vec<f64> {
    let mut x = vec![0.0; frames * channels];
    let mut i = 0;
    while i < x.len() {
        let len = (rng.next_u64() % 3000 + 1) as usize * channels;
        let kind = rng.next_u64() % 6;
        let amp = 10f64.powf(rng.uniform(-2.0, 2.0));
        for (j, v) in x[i..(i + len).min(frames * channels)]
            .iter_mut()
            .enumerate()
        {
            *v = match kind {
                0 => rng.uniform(-amp, amp),
                1 => amp * if (j / 37) % 2 == 0 { 1.0 } else { -1.0 },
                2 if j % 500 == 0 => amp * 50.0,
                3 => 0.0,
                4 => amp * (j as f64 * 0.01).sin(),
                _ => rng.uniform(-0.5, 0.5),
            };
        }
        i += len;
    }
    for _ in 0..20 {
        let k = (rng.next_u64() % x.len() as u64) as usize;
        x[k] = [f64::NAN, f64::INFINITY, f64::NEG_INFINITY][k % 3];
    }
    x
}

/// mix:LIMITER-CEILING: no output sample ever exceeds the ceiling, for any
/// block size; the delayed sample times the gain exceeds it at most by
/// rounding (the clamp removes no more than that); and the gain equals a
/// brute-force evaluation of the rule (window minimum and mean recomputed in
/// full for every frame).
#[test]
fn limiter_never_passes_the_ceiling() {
    let mut rng = SplitMix64::new(8);
    let mut worst_over = 0.0_f64;
    let mut worst_rule = 0.0_f64;
    for trial in 0..24 {
        let ch = 1 + trial % 3;
        let sr = [44_100, 48_000, 96_000][trial % 3];
        let ceiling_db = -rng.uniform(0.0, 12.0);
        let look = rng.uniform(0.0002, 0.005);
        let release = rng.uniform(0.005, 0.3);
        let mut lim = Limiter::new(sr, ch, ceiling_db, look, release).unwrap();
        let (c, l) = (lim.ceiling(), lim.latency());
        let x = hard_signal(&mut rng, 20_000, ch);
        let clean: Vec<f64> = x
            .iter()
            .map(|&v| if v.is_finite() { v } else { 0.0 })
            .collect();
        // Brute-force reference of the gain rule.
        let r = (-1.0 / (release * sr as f64)).exp();
        let req: Vec<f64> = clean
            .chunks(ch)
            .map(|f| {
                let p = f.iter().fold(0.0_f64, |a, v| a.max(v.abs()));
                if p > c { c / p } else { 1.0 }
            })
            .collect();
        let checked = 4000;
        let mut env = vec![1.0; checked];
        let mut prev = 1.0;
        for t in 0..checked {
            let m = req[t.saturating_sub(l)..=t]
                .iter()
                .fold(1.0_f64, |a, &b| a.min(b));
            let up = 1.0 - (1.0 - prev) * r;
            prev = if m == 1.0 && up == prev {
                1.0
            } else {
                m.min(up)
            };
            env[t] = prev;
        }
        let mut y = x.clone();
        let mut t = 0;
        while t < req.len() {
            // Frame by frame at first, so that the applied gain can be read; then random blocks.
            let n = if t < checked {
                1
            } else {
                (rng.next_u64() % 300 + 1) as usize
            }
            .min(req.len() - t);
            lim.process(&mut y[t * ch..(t + n) * ch]).unwrap();
            if n == 1 && t >= l && t < checked {
                let want: f64 = (0..=l).map(|j| env[t - j]).sum::<f64>() / (l + 1) as f64;
                worst_rule = worst_rule.max((lim.gain() - want.min(1.0)).abs());
                for c_ in 0..ch {
                    let raw = clean[(t - l) * ch + c_].abs() * lim.gain();
                    worst_over = worst_over.max((raw - c) / c);
                }
            }
            t += n;
        }
        assert!(y.iter().all(|v| v.abs() <= c), "trial {trial}");
    }
    println!(
        "limiter: largest relative excess before the clamp {worst_over:e}; gain vs brute force {worst_rule:e}"
    );
    assert!(worst_over <= 1e-12 && worst_rule <= 1e-12);
}

/// mix:LIMITER-TRANSPARENT: below the ceiling the output is the input delayed
/// by the latency, bit for bit.
#[test]
fn limiter_is_a_plain_delay_below_the_ceiling() {
    let mut rng = SplitMix64::new(9);
    let x = noise(&mut rng, 2 * 10_000, 0.89);
    let mut lim = Limiter::new(48_000, 2, -1.0, LOOKAHEAD_SECONDS, RELEASE_SECONDS).unwrap();
    let l = lim.latency();
    let mut y = x.clone();
    lim.process(&mut y).unwrap();
    assert!(y[..2 * l].iter().all(|&v| v == 0.0));
    assert!(
        y[2 * l..]
            .iter()
            .zip(&x)
            .all(|(a, b)| a.to_bits() == b.to_bits())
    );
}

/// mix:LIMITER-TRANSPARENT after limiting: 0.1 s of noise at 2 (the gain falls
/// to about 0.45), then quiet noise at 0.5. The release step stalls just below
/// 1, where the envelope is set to exactly 1; from then on the gain is exactly
/// 1 and the output is the input delayed, bit for bit. That happens within
/// ln 2⁵⁴ ≈ 37.4 release times (the stall lies about 2⁻⁵⁴/(1 − r) below 1)
/// plus two look-aheads.
#[test]
fn limiter_returns_to_a_plain_delay_after_limiting() {
    let mut rng = SplitMix64::new(11);
    let mut slowest = 0.0_f64;
    for (sr, ch, release) in [
        (48_000, 2, RELEASE_SECONDS),
        (48_000, 1, 0.005),
        (44_100, 2, 0.3),
        (96_000, 3, 0.02),
        (8000, 1, 2.0),
    ] {
        let mut lim = Limiter::new(sr, ch, -1.0, LOOKAHEAD_SECONDS, release).unwrap();
        let (l, srf) = (lim.latency(), f64::from(sr));
        let allowed = 37.5 * release + 2.0 * (l + 1) as f64 / srf;
        let burst = sr as usize / 10;
        let frames = burst + (allowed * srf) as usize + sr as usize / 2;
        let mut x = noise(&mut rng, frames * ch, 0.5);
        x[..burst * ch].iter_mut().for_each(|v| *v *= 4.0);
        let mut y = x.clone();
        let mut exact_from = None;
        for (i, frame) in y.chunks_mut(ch).enumerate() {
            lim.process(frame).unwrap();
            if lim.gain() == 1.0 {
                exact_from.get_or_insert(i);
            } else {
                exact_from = None;
            }
        }
        let what = format!("{sr} Hz, {ch} channels, release {release} s");
        let i = exact_from.unwrap_or_else(|| panic!("{what}: the gain never came back to 1"));
        let after = (i - burst) as f64 / srf;
        assert!(
            after <= allowed,
            "{what}: gain 1 only {after} s after the burst"
        );
        assert!(
            y[i * ch..]
                .iter()
                .zip(&x[(i - l) * ch..])
                .all(|(a, b)| a.to_bits() == b.to_bits()),
            "{what}"
        );
        slowest = slowest.max(after / release);
    }
    println!("limiter: a plain delay again at most {slowest:.1} release times after the burst");
}

/// Position `p` in units of 2⁻⁸⁰ frames, exactly (|p| < 2⁴⁷).
fn fixed(p: f64) -> i128 {
    (p * 2f64.powi(80)).round() as i128
}

/// mix:SPEED-POSITION: after n frames at rate r the position has moved by n·r
/// within 2⁻⁵²·(|n·r| + 1) frames per rate segment, checked in exact
/// fixed-point arithmetic.
#[test]
fn playhead_moves_by_n_times_rate() {
    let mut rng = SplitMix64::new(10);
    let mut worst = 0.0_f64;
    for _ in 0..2000 {
        let start = rng.uniform(-1e6, 1e7);
        let mut head = Playhead::new(start).unwrap();
        let mut exact = fixed(start);
        let mut margin = 0.0;
        for _ in 0..(rng.next_u64() % 6 + 1) {
            let r = match rng.next_u64() % 4 {
                0 => rng.uniform(0.92, 1.08),
                1 => -rng.uniform(0.0, 3.0),
                2 => rng.uniform(0.0, 40.0),
                _ => 1.0,
            };
            let n = rng.next_u64() % 20_000_000;
            head.set_rate(r).unwrap();
            head.advance(n);
            exact += n as i128 * fixed(r);
            margin += 2f64.powi(-52) * ((n as f64 * r).abs() + 1.0);
        }
        let (w, f) = head.position();
        assert!((0.0..1.0).contains(&f));
        let got = ((w as i128) << 80) + fixed(f);
        let err = (got - exact) as f64 * 2f64.powi(-80);
        // The start itself is rounded to 2^-80 here: allow that too.
        assert!(err.abs() <= margin + 2f64.powi(-79), "{err} > {margin}");
        worst = worst.max(err.abs() / margin);
    }
    println!("playhead: largest error as a share of the stated margin {worst:.3}");
}

/// mix:SPEED-INTERPOLATION: both interpolations pass through the samples; the
/// cubic reproduces parabolas and the linear straight lines; a slow sine played
/// at rate r is the sine at r times the frequency.
#[test]
fn interpolation_reproduces_polynomials_and_scales_pitch() {
    let mut rng = SplitMix64::new(11);
    let (a, b, c) = (0.3, -0.002, 1.5e-5);
    let track: Vec<f64> = (0..400)
        .map(|i| a + b * i as f64 + c * (i * i) as f64)
        .collect();
    let line: Vec<f64> = (0..400).map(|i| a + b * i as f64).collect();
    let mut worst = 0.0_f64;
    for _ in 0..2000 {
        let p = rng.uniform(2.0, 396.0);
        let cubic = play(&track, 1, p, 0.0, 1, "cubic").unwrap()[0];
        let linear = play(&line, 1, p, 0.0, 1, "linear").unwrap()[0];
        worst = worst
            .max((cubic - (a + b * p + c * p * p)).abs())
            .max((linear - (a + b * p)).abs());
    }
    println!("interpolation of a parabola (cubic) and a line (linear): max error {worst:e}");
    assert!(worst < 1e-13);
    let (sr, f0) = (48_000.0, 220.0);
    let sine: Vec<f64> = (0..96_000)
        .map(|i| (2.0 * PI * f0 * i as f64 / sr).sin())
        .collect();
    let mut worst_sine = 0.0_f64;
    for r in [0.92, 1.0 / 1.08, 1.08, -1.0] {
        let start = if r > 0.0 { 1000.5 } else { 60_000.5 };
        let y = play(&sine, 1, start, r, 40_000, "cubic").unwrap();
        for (n, v) in y.iter().enumerate() {
            let want = (2.0 * PI * f0 * (start + n as f64 * r) / sr).sin();
            worst_sine = worst_sine.max((v - want).abs());
        }
    }
    println!("sine played at four rates (cubic): max error {worst_sine:e}");
    assert!(worst_sine < 1e-6);
}

/// mix:RATE-PITCH-TEMPO: cents and tempo ratios come from pitch-math and
/// rhythm-units; the cents of a product of rates add.
#[test]
fn rates_cents_and_tempo() {
    let mut rng = SplitMix64::new(12);
    for _ in 0..1000 {
        let (r1, r2) = (rng.uniform(0.5, 2.0), rng.uniform(0.5, 2.0));
        let sum = rate_to_cents(r1).unwrap() + rate_to_cents(r2).unwrap();
        assert!((rate_to_cents(r1 * r2).unwrap() - sum).abs() < 1e-9);
        assert_eq!(rate_to_cents(-r1).unwrap(), rate_to_cents(r1).unwrap());
        let (b1, b2) = (rng.uniform(60.0, 200.0), rng.uniform(60.0, 200.0));
        assert!((rate_for_bpm(b1, b2).unwrap() - b2 / b1).abs() < 1e-15 * (b2 / b1));
    }
}

/// Every whole-buffer function rejects buffers that are not a whole number of frames.
#[test]
fn ragged_buffers_are_errors_not_panics() {
    let x = [0.0; 5];
    assert!(split(&x, 2, 48_000).is_err());
    assert!(eq(&x, 2, 48_000, &[1.0; 3]).is_err());
    assert!(dj_filter(&x, 2, 48_000, 0.5, 0.0).is_err());
    assert!(limit(&x, 2, 48_000, 0.0, 0.001, 0.05).is_err());
    assert!(play(&x, 2, 0.0, 1.0, 4, "cubic").is_err());
    assert!(split(&[0.0; 4], 2, 7999).is_err());
}
