// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! The real FFT of the stage and the periodic Hann window.
//!
//! The transform is `realfft` (MIT), the real-input wrapper of `rustfft`
//! (MIT OR Apache-2.0), the FFT the project already uses in signal-core. It is
//! planned in [`Fft::new`] and run with a scratch buffer made there, so a
//! transform allocates nothing.

use realfft::num_complex::Complex;
use realfft::{ComplexToReal, RealFftPlanner, RealToComplex};
use std::f64::consts::TAU;
use std::sync::Arc;

/// A complex bin of a spectrum.
pub(crate) type Bin = Complex<f32>;

/// The periodic Hann window of length `n`: `w(i) = ½ − ½·cos(2πi/n)`. Shifted
/// by `n/2` two copies sum to 1, and the squares of four copies shifted by
/// `n/4` sum to 3/2 (`mix:HANN-OLA`).
pub(crate) fn hann(n: usize) -> Vec<f32> {
    (0..n)
        .map(|i| (0.5 - 0.5 * (TAU * i as f64 / n as f64).cos()) as f32)
        .collect()
}

/// A real FFT of one length, forward and inverse, with its scratch buffer.
pub(crate) struct Fft {
    fwd: Arc<dyn RealToComplex<f32>>,
    inv: Arc<dyn ComplexToReal<f32>>,
    scratch: Vec<Bin>,
}

impl Fft {
    /// The plans for real length `n` (even).
    pub(crate) fn new(n: usize) -> Self {
        let mut planner = RealFftPlanner::<f32>::new();
        let (fwd, inv) = (planner.plan_fft_forward(n), planner.plan_fft_inverse(n));
        let scratch = vec![Bin::default(); fwd.get_scratch_len().max(inv.get_scratch_len())];
        Self { fwd, inv, scratch }
    }

    /// The spectrum of the real frame `x` (length `n`; used as scratch, so its
    /// contents are lost) into `out` (`n/2 + 1` bins), unscaled:
    /// `X[k] = Σ x[j]·e^{−2πijk/n}`.
    pub(crate) fn forward(&mut self, x: &mut [f32], out: &mut [Bin]) {
        let done = self.fwd.process_with_scratch(x, out, &mut self.scratch);
        debug_assert!(done.is_ok(), "{done:?}");
    }

    /// The real frame `x` (length `n`) whose spectrum is `spec`, times `n`
    /// (unscaled, so `inverse(forward(x)) = n·x`; callers fold `1/n` into
    /// their window). The imaginary parts of bins 0 and `n/2` are taken as 0.
    /// `spec` is used as scratch, so its contents are lost.
    pub(crate) fn inverse(&mut self, spec: &mut [Bin], x: &mut [f32]) {
        let last = spec.len() - 1;
        (spec[0].im, spec[last].im) = (0.0, 0.0);
        let done = self.inv.process_with_scratch(spec, x, &mut self.scratch);
        debug_assert!(done.is_ok(), "{done:?}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matches_a_plain_dft_and_inverts() {
        // The conventions the stage relies on: an unscaled forward transform,
        // an inverse n times too large, the end bins' imaginary parts ignored.
        for n in [4, 8, 16, 64, 512, 2048] {
            let x: Vec<f32> = (0..n)
                .map(|i| {
                    ((i * 7919 % 113) as f32 / 56.0 - 1.0) * if i % 3 == 0 { 2.0 } else { 1.0 }
                })
                .collect();
            let mut f = Fft::new(n);
            let mut spec = vec![Bin::default(); n / 2 + 1];
            f.forward(&mut x.clone(), &mut spec);
            for (k, s) in spec.iter().enumerate() {
                let (mut sr, mut si) = (0.0f64, 0.0f64);
                for (j, &v) in x.iter().enumerate() {
                    let a = -TAU * (j * k) as f64 / n as f64;
                    sr += f64::from(v) * a.cos();
                    si += f64::from(v) * a.sin();
                }
                let tol = 1e-4 * n as f64;
                assert!((f64::from(s.re) - sr).abs() < tol, "n {n} bin {k} re");
                assert!((f64::from(s.im) - si).abs() < tol, "n {n} bin {k} im");
            }
            (spec[0].im, spec[n / 2].im) = (5.0, -3.0);
            let mut back = vec![0.0; n];
            f.inverse(&mut spec, &mut back);
            for (a, b) in x.iter().zip(&back) {
                assert!((a - b / n as f32).abs() < 1e-5, "n {n}: {a} vs {b}");
            }
        }
    }

    #[test]
    fn hann_overlaps_sum_to_constants() {
        // mix:HANN-OLA in 32-bit floats: hop n/2 sums to 1, squares at n/4 to 3/2.
        let n = 4096;
        let w = hann(n);
        for i in 0..n / 4 {
            let s2: f32 = (0..2).map(|k| w[i + k * n / 2]).sum();
            let s4: f32 = (0..4).map(|k| w[i + k * n / 4].powi(2)).sum();
            assert!((s2 - 1.0).abs() < 1e-6 && (s4 - 1.5).abs() < 1e-6);
        }
    }
}
