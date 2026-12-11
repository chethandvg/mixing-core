// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! mix:KEYLOCK-REALTIME: the stage's render calls never allocate, and its
//! output does not depend on how the stream is cut into blocks, with rate
//! changes at fixed frames. One test in this file, because the allocation
//! counter replaces the allocator of the whole test binary.

use mixing_core::*;
use signal_core::SplitMix64;

/// Renders `frames` frames of a stereo stage at 16 kHz reading `input`, in
/// blocks whose sizes come from `sizes`, with the rates of `moves` set at
/// their frames. Returns the output and the allocations made by the calls.
fn render(
    input: &[f64],
    frames: usize,
    moves: &[(usize, f64)],
    sizes: &mut impl FnMut() -> usize,
) -> (Vec<f64>, u64) {
    let mut st = KeyLock::new(16_000, 2).unwrap();
    st.set_rate(1.04).unwrap();
    let mut out = vec![0.0; 2 * frames];
    let (mut done, mut read, mut allocations) = (0, 0, 0);
    while done < frames {
        let next = moves
            .iter()
            .map(|&(f, _)| f)
            .filter(|&f| f > done)
            .min()
            .unwrap_or(frames);
        let n = sizes().min(next - done).min(frames - done);
        let info = allocation_counter::measure(|| {
            if let Some(&(_, r)) = moves.iter().find(|&&(f, _)| f == done) {
                st.set_rate(r).unwrap();
            }
            let mut src = |b: &mut [f64]| {
                let k = b.len().min(input.len() - read);
                b[..k].copy_from_slice(&input[read..read + k]);
                read += k;
            };
            st.render(&mut src, &mut out[2 * done..2 * (done + n)])
                .unwrap();
        });
        allocations += info.count_total;
        done += n;
    }
    (out, allocations)
}

#[test]
fn rendering_never_allocates_and_ignores_block_size() {
    let mut rng = SplitMix64::new(21);
    // A tone with noise bursts every 0.15 s, so that onsets are found and the
    // onset handling runs.
    let input: Vec<f64> = (0..2 * 80_000)
        .map(|i| {
            let f = i / 2;
            let burst = if f % 2400 < 300 { 0.5 } else { 0.02 };
            0.3 * (f as f64 * 0.07).sin() + burst * rng.uniform(-1.0, 1.0)
        })
        .collect();
    let frames = 60_000;
    let moves: Vec<(usize, f64)> = (0..25)
        .map(|i| (i * 2311 + 17, rng.uniform(0.5, 2.0)))
        .collect();
    let (by_128, a128) = render(&input, frames, &moves, &mut || BLOCK_FRAMES);
    let (by_random, arnd) = render(&input, frames, &moves, &mut || {
        (rng.next_u64() % 2048 + 1) as usize
    });
    println!("allocations while rendering: {a128} (blocks of 128), {arnd} (random blocks)");
    assert_eq!((a128, arnd), (0, 0));
    let probe = allocation_counter::measure(|| {
        std::hint::black_box(vec![0.0_f64; 16]);
    });
    assert_eq!(probe.count_total, 1);
    let same = by_128
        .iter()
        .zip(&by_random)
        .all(|(a, b)| a.to_bits() == b.to_bits());
    assert!(same, "the output depends on the block size");
    assert!(by_128.iter().any(|v| v.abs() > 0.1));
}
