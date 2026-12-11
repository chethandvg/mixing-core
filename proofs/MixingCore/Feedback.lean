/-
SPDX-License-Identifier: Apache-2.0
SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama
-/
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic

/-!
# Feedback that dies away

The effects of the Rust `FxUnit` feed part of their own output back into a
delay line. Each writes `y n = x n + g · fb n`, where `x n` is the input
(times the send) and `fb n` is read from what the line already holds: the
echo reads one earlier `y`, the flanger a straight-line blend of two earlier
`y`s, and the reverb a sum of its lines mixed by a Householder reflection.

* `feedback_bound`: **with |g| < 1 the loop stays bounded.** If every input
  sample is at most `M` and the feedback read never exceeds the bound
  `M / (1 − |g|)` while all earlier outputs are within it, no output ever
  exceeds it (`mix:FEEDBACK-BOUNDED`).
* `interp_bound`: a straight-line blend `a + t·(b − a)` with `0 ≤ t ≤ 1` of
  two values within a bound is within it, so the flanger's read satisfies
  the hypothesis of `feedback_bound` (as the echo's plain read does).
* `echo_bound` and `echo_decay`: for the echo `y n = x n + g · y (n − D)`
  (`D ≥ 1`; nothing is read before frame `D`), once the input has fallen
  silent at frame `N`, every output from frame `N + k·D` on is at most
  `|g|^k · M / (1 − |g|)`: **each repeat is |g| times the bound of the one
  before** (`mix:ECHO-DECAY`).
* `householder_energy`: the reverb's mixing matrix `I − (2/N)·11ᵀ` keeps the
  energy of what it mixes exactly: `∑ (v i − (2/N)·∑ v)² = ∑ (v i)²`
  (`mix:REVERB-HOUSEHOLDER`).

Exact real arithmetic. The floating-point code adds a flush of values below
1e-30 to exactly 0 (which only makes them smaller) and rounding, which the
tests measure.
-/

namespace MixingCore

open Finset

/-- **The bound of a feedback loop**: with `|g| < 1`, inputs within `M`, and a
feedback read that stays within `M / (1 − |g|)` whenever every earlier output
does, every output stays within `M / (1 − |g|)`. -/
theorem feedback_bound {x y fb : ℕ → ℝ} {g M : ℝ} (hg : |g| < 1)
    (hx : ∀ n, |x n| ≤ M) (hy : ∀ n, y n = x n + g * fb n)
    (hfb : ∀ n, (∀ m < n, |y m| ≤ M / (1 - |g|)) → |fb n| ≤ M / (1 - |g|)) :
    ∀ n, |y n| ≤ M / (1 - |g|) := by
  have h1 : (0 : ℝ) < 1 - |g| := by linarith
  have h1' : (1 : ℝ) - |g| ≠ 0 := h1.ne'
  intro n
  induction n using Nat.strong_induction_on with
  | _ n ih =>
    have hb := hfb n ih
    rw [hy n]
    calc |x n + g * fb n| ≤ |x n| + |g * fb n| := abs_add_le _ _
      _ = |x n| + |g| * |fb n| := by rw [abs_mul]
      _ ≤ M + |g| * (M / (1 - |g|)) :=
          add_le_add (hx n) (mul_le_mul_of_nonneg_left hb (abs_nonneg g))
      _ = M / (1 - |g|) := by field_simp; ring

/-- A straight-line blend of two values within a bound is within it. -/
theorem interp_bound {a b t B : ℝ} (ht0 : 0 ≤ t) (ht1 : t ≤ 1)
    (ha : |a| ≤ B) (hb : |b| ≤ B) : |a + t * (b - a)| ≤ B := by
  have h : a + t * (b - a) = (1 - t) * a + t * b := by ring
  rw [h]
  calc |(1 - t) * a + t * b| ≤ |(1 - t) * a| + |t * b| := abs_add_le _ _
    _ = (1 - t) * |a| + t * |b| := by
        rw [abs_mul, abs_mul, abs_of_nonneg (by linarith : (0 : ℝ) ≤ 1 - t), abs_of_nonneg ht0]
    _ ≤ (1 - t) * B + t * B :=
        add_le_add (mul_le_mul_of_nonneg_left ha (by linarith))
          (mul_le_mul_of_nonneg_left hb ht0)
    _ = B := by ring

/-- The echo stays within `M / (1 − |g|)`. -/
theorem echo_bound {x y : ℕ → ℝ} {g M : ℝ} {D : ℕ} (hg : |g| < 1)
    (hx : ∀ n, |x n| ≤ M)
    (hy : ∀ n, y n = x n + g * (if D ≤ n ∧ 0 < D then y (n - D) else 0)) :
    ∀ n, |y n| ≤ M / (1 - |g|) := by
  have hM : 0 ≤ M := le_trans (abs_nonneg _) (hx 0)
  have hB : 0 ≤ M / (1 - |g|) := div_nonneg hM (by linarith)
  refine feedback_bound (fb := fun n => if D ≤ n ∧ 0 < D then y (n - D) else 0) hg hx hy ?_
  intro n ih
  split_ifs with h
  · obtain ⟨h1, h2⟩ := h
    exact ih (n - D) (by omega)
  · simpa using hB

/-- **The echo dies away**: once the input is silent from frame `N` on, every
output from frame `N + k·D` on is at most `|g|^k · M / (1 − |g|)`. -/
theorem echo_decay {x y : ℕ → ℝ} {g M : ℝ} {D N : ℕ} (hD : 0 < D) (hg : |g| < 1)
    (hx : ∀ n, |x n| ≤ M)
    (hy : ∀ n, y n = x n + g * (if D ≤ n ∧ 0 < D then y (n - D) else 0))
    (hquiet : ∀ n, N ≤ n → x n = 0) :
    ∀ k n, N + k * D ≤ n → |y n| ≤ |g| ^ k * (M / (1 - |g|)) := by
  have hb := echo_bound hg hx hy
  intro k
  induction k with
  | zero => intro n _; simpa using hb n
  | succ k ih =>
    intro n hn
    rw [add_mul, one_mul] at hn
    have hDn : D ≤ n ∧ 0 < D := ⟨by omega, hD⟩
    rw [hy n, ite_eq_left_of_eq_true _ _ (eq_true hDn), hquiet n (by omega), zero_add, abs_mul, pow_succ]
    have hk := ih (n - D) (by omega)
    calc |g| * |y (n - D)| ≤ |g| * (|g| ^ k * (M / (1 - |g|))) :=
          mul_le_mul_of_nonneg_left hk (abs_nonneg g)
      _ = |g| ^ k * |g| * (M / (1 - |g|)) := by ring

/-- **The Householder reflection keeps energy**: mixing `N` values by
`I − (2/N)·11ᵀ` leaves the sum of their squares unchanged. -/
theorem householder_energy {N : ℕ} (hN : 0 < N) (v : Fin N → ℝ) :
    ∑ i, (v i - 2 / N * ∑ j, v j) ^ 2 = ∑ i, v i ^ 2 := by
  have hN' : (N : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr hN.ne'
  have expand : ∀ i, (v i - 2 / N * ∑ j, v j) ^ 2
      = v i ^ 2 - 4 / N * (∑ j, v j) * v i + (2 / N * ∑ j, v j) ^ 2 := fun i => by ring
  simp_rw [expand]
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  field_simp
  ring

end MixingCore
