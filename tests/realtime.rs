// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! mix:REALTIME: the process calls (the effects unit's too) never allocate, and the output does not
//! depend on how the stream is cut into blocks. One test in this file, because
//! the allocation counter replaces the allocator of the whole test binary.

use mixing_core::*;
use signal_core::SplitMix64;

/// Every processor of the crate, set up beforehand.
struct Desk {
    eq: ThreeBandEq,
    split: Split,
    filter: DjFilter,
    fader: Crossfader,
    limiter: Limiter,
    fx: FxUnit,
    player: Player,
    track: Vec<i16>,
    bands: [Vec<f64>; 3],
    other: Vec<f64>,
}

impl Desk {
    fn new() -> Self {
        let mut player = Player::new(2, Interpolation::Cubic).unwrap();
        player.head.set_rate(1.04).unwrap();
        Self {
            eq: ThreeBandEq::new(48_000, 2).unwrap(),
            split: Split::new(48_000, 2).unwrap(),
            filter: DjFilter::new(48_000, 2).unwrap(),
            fader: Crossfader::new(48_000, 2).unwrap(),
            limiter: Limiter::new(48_000, 2, -0.3, LOOKAHEAD_SECONDS, RELEASE_SECONDS).unwrap(),
            fx: FxUnit::new(48_000, 2).unwrap(),
            player,
            track: (0..96_000)
                .map(|i| ((i * 7919) % 65_536 - 32_768) as i16)
                .collect(),
            bands: [vec![0.0; 4096], vec![0.0; 4096], vec![0.0; 4096]],
            other: vec![0.0; 4096],
        }
    }

    /// Runs every processor over `buf` and moves the controls at the frames
    /// listed in `moves` (frame number, value), wherever the block boundaries fall.
    fn run(&mut self, buf: &mut [f64], first_frame: usize, moves: &[(usize, f64)]) {
        let frames = buf.len() / 2;
        let mut at = 0;
        while at < frames {
            let next = moves
                .iter()
                .map(|&(f, _)| f)
                .filter(|&f| f > first_frame + at && f < first_frame + frames)
                .min()
                .map_or(frames, |f| f - first_frame);
            if let Some(&(_, v)) = moves.iter().find(|&&(f, _)| f == first_frame + at) {
                self.eq.set_gain(Band::Mid, v.abs() * 2.0).unwrap();
                self.eq.set_kill(Band::Low, v > 0.5);
                self.filter.set_control(v).unwrap();
                self.filter.set_edge(v.abs()).unwrap();
                self.fader.set_position(v.abs()).unwrap();
                self.fader
                    .set_curve(if v > 0.0 { Curve::Sharp } else { Curve::Smooth });
                self.player.head.set_rate(1.0 + v * 0.08).unwrap();
                let fx = &mut self.fx;
                fx.set_effect(Effect::ALL[((v + 1.0) * 1.5) as usize % 3])
                    .unwrap();
                fx.set_beats(FX_TIMES[((v + 1.0) * 2.5) as usize % 5])
                    .unwrap();
                fx.set_bpm(120.0 + 40.0 * v).unwrap();
                fx.set_amount(v.abs()).unwrap();
                fx.set_engaged(v > -0.6).unwrap();
            }
            let part = &mut buf[2 * at..2 * next];
            let n = part.len();
            self.player
                .render(&self.track, &mut self.other[..n])
                .unwrap();
            let [l, m, h] = &mut self.bands;
            self.split
                .process(part, &mut l[..n], &mut m[..n], &mut h[..n])
                .unwrap();
            self.eq.process(part).unwrap();
            self.filter.process(part).unwrap();
            l[..n].copy_from_slice(part);
            self.fader.process(&l[..n], &self.other[..n], part).unwrap();
            self.fx.process(part).unwrap();
            self.limiter.process(part).unwrap();
            at = next;
        }
    }
}

/// Renders `frames` frames of the desk in blocks whose sizes come from `sizes`.
fn render(
    frames: usize,
    input: &[f64],
    moves: &[(usize, f64)],
    sizes: &mut impl FnMut() -> usize,
) -> (Vec<f64>, u64) {
    let mut desk = Desk::new();
    let mut out = input.to_vec();
    let mut done = 0;
    let mut allocations = 0;
    while done < frames {
        let n = sizes().min(frames - done);
        let info = allocation_counter::measure(|| {
            desk.run(&mut out[2 * done..2 * (done + n)], done, moves);
        });
        allocations += info.count_total;
        done += n;
    }
    (out, allocations)
}

#[test]
fn processing_never_allocates_and_ignores_block_size() {
    let mut rng = SplitMix64::new(13);
    let frames = 30_000;
    let input: Vec<f64> = (0..2 * frames).map(|_| rng.uniform(-1.5, 1.5)).collect();
    let moves: Vec<(usize, f64)> = (0..60)
        .map(|i| (i * 487 + 3, rng.uniform(-1.0, 1.0)))
        .collect();
    let (by_128, a128) = render(frames, &input, &moves, &mut || BLOCK_FRAMES);
    let (by_random, arnd) = render(frames, &input, &moves, &mut || {
        (rng.next_u64() % 2048 + 1) as usize
    });
    println!("allocations while processing: {a128} (blocks of 128), {arnd} (random blocks)");
    assert_eq!((a128, arnd), (0, 0));
    // The counter does count: one small vector is one allocation.
    let probe = allocation_counter::measure(|| {
        std::hint::black_box(vec![0.0_f64; 16]);
    });
    assert_eq!(probe.count_total, 1);
    assert!(
        by_128
            .iter()
            .zip(&by_random)
            .all(|(a, b)| a.to_bits() == b.to_bits())
    );
    assert!(by_128.iter().all(|v| v.abs() <= 1.0));
}
