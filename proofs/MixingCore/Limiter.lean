/-
SPDX-License-Identifier: Apache-2.0
SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama
-/
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic

/-!
# The limiter's gain rule

The Rust `Limiter` delays the sound by `L` samples and multiplies the delayed
sample by a gain built in three steps from the incoming samples `x t`:

1. `required c |x t|`: the gain that sample needs to stay within the ceiling
   `c` (1 when it already does);
2. `windowMin`: the smallest required gain among the last `L + 1` samples, the
   ones still in the delay line;
3. `envelope`: that minimum, or the previous gain released towards 1 by the
   factor `r`, whichever is smaller; at the times a `snap` rule picks, the
   minimum itself.

The gain applied to the sample leaving the delay line, `x (t − L)`, is the mean
of the last `L + 1` envelope values. The stream is padded with `L` silent
samples in front (the Rust code starts with an empty delay line and a gain of 1),
so the statements are for `t ≥ L`.

Why `snap`: just below 1 the doubles are 2⁻⁵³ apart, so the floating-point
release step stops moving the envelope about 2⁻⁵⁴/(1 − r) short of 1. The Rust
code then sets the envelope to exactly 1, but only where the window minimum is
exactly 1, so it sets it to the window minimum. The theorems hold for every
`snap` rule, that one included; `snap := fun _ => false` is the plain release.

* `average_le_required`: the mean never exceeds the gain the leaving sample needs.
* `limiter_output_le`: **the output never exceeds the ceiling**,
  `|x (t − L) · gain t| ≤ c` (`mix:LIMITER-GAIN-RULE`).

Exact real arithmetic; the floating-point code adds a final clamp to the ceiling,
which removes only rounding (the property tests measure how much).
-/

namespace MixingCore

open Finset

/-- The gain that a sample of size `a ≥ 0` needs to stay within the ceiling `c`. -/
noncomputable def required (c a : ℝ) : ℝ := if c < a then c / a else 1

theorem required_mul_le {c a : ℝ} (hc : 0 < c) : required c a * a ≤ c := by
  unfold required
  split_ifs with h
  · rw [div_mul_cancel₀ c (lt_trans hc h).ne']
  · simpa using not_lt.1 h

theorem required_pos {c a : ℝ} (hc : 0 < c) : 0 < required c a := by
  unfold required
  split_ifs with h
  · exact div_pos hc (lt_trans hc h)
  · exact one_pos

theorem required_le_one {c a : ℝ} (hc : 0 < c) : required c a ≤ 1 := by
  unfold required
  split_ifs with h
  · exact (div_le_one (lt_trans hc h)).2 h.le
  · exact le_rfl

/-- The smallest of `req (t − k)` for `k = 0 … min L t`: the required gains of the
samples still in a delay line of length `L`. -/
noncomputable def windowMin (L : ℕ) (req : ℕ → ℝ) (t : ℕ) : ℝ :=
  (range (min L t + 1)).inf' ⟨0, mem_range.2 (Nat.succ_pos _)⟩ (fun k => req (t - k))

theorem windowMin_le (L : ℕ) (req : ℕ → ℝ) (t k : ℕ) (hkL : k ≤ L) (hkt : k ≤ t) :
    windowMin L req t ≤ req (t - k) :=
  inf'_le _ (mem_range.2 (by omega))

/-- The envelope: the window minimum, or the previous value released towards 1
by the factor `r`, whichever is smaller; it starts from a gain of 1. Where
`snap` is true it is the window minimum itself. -/
noncomputable def envelope (m : ℕ → ℝ) (r : ℝ) (snap : ℕ → Bool) : ℕ → ℝ
  | 0 => min (m 0) 1
  | t + 1 =>
    if snap (t + 1) then m (t + 1) else min (m (t + 1)) (1 - (1 - envelope m r snap t) * r)

theorem envelope_le (m : ℕ → ℝ) (r : ℝ) (snap : ℕ → Bool) (t : ℕ) :
    envelope m r snap t ≤ m t := by
  cases t with
  | zero => exact min_le_left _ _
  | succ t =>
    simp only [envelope]
    split_ifs
    · exact le_rfl
    · exact min_le_left _ _

/-- With `0 ≤ m ≤ 1` and `0 ≤ r ≤ 1` the envelope stays in `[0, 1]`. -/
theorem envelope_range (m : ℕ → ℝ) (r : ℝ) (snap : ℕ → Bool) (hm0 : ∀ t, 0 ≤ m t)
    (hm1 : ∀ t, m t ≤ 1) (hr0 : 0 ≤ r) (hr1 : r ≤ 1) (t : ℕ) :
    0 ≤ envelope m r snap t ∧ envelope m r snap t ≤ 1 := by
  induction t with
  | zero => exact ⟨le_min (hm0 0) zero_le_one, min_le_right _ _⟩
  | succ t ih =>
    obtain ⟨h0, h1⟩ := ih
    simp only [envelope]
    split_ifs
    · exact ⟨hm0 _, hm1 _⟩
    · refine ⟨le_min (hm0 _) ?_, (min_le_right _ _).trans ?_⟩
      · nlinarith
      · nlinarith

/-- The mean of the last `L + 1` envelope values never exceeds the gain required
by the sample leaving the delay line. -/
theorem average_le_required (L : ℕ) (req m env : ℕ → ℝ)
    (hm : ∀ t k, k ≤ L → k ≤ t → m t ≤ req (t - k)) (henv : ∀ t, env t ≤ m t)
    (t : ℕ) (ht : L ≤ t) :
    (∑ j ∈ range (L + 1), env (t - j)) / (L + 1) ≤ req (t - L) := by
  rw [div_le_iff₀ (by positivity)]
  calc ∑ j ∈ range (L + 1), env (t - j) ≤ ∑ _j ∈ range (L + 1), req (t - L) := by
        apply sum_le_sum
        intro j hj
        have hj' : j ≤ L := Nat.lt_succ_iff.mp (mem_range.mp hj)
        calc env (t - j) ≤ m (t - j) := henv _
          _ ≤ req (t - j - (L - j)) := hm _ _ (Nat.sub_le _ _) (by omega)
          _ = req (t - L) := by congr 1; omega
    _ = req (t - L) * (L + 1) := by
        rw [sum_const, card_range, nsmul_eq_mul]
        push_cast
        ring

/-- **The limiter never lets a sample past its ceiling.** For any input stream
`x`, ceiling `c > 0`, release factor `0 ≤ r ≤ 1`, look-ahead `L` and `snap` rule,
the delayed sample times the gain is at most `c` in size. -/
theorem limiter_output_le (c r : ℝ) (L : ℕ) (x : ℕ → ℝ) (snap : ℕ → Bool) (hc : 0 < c)
    (hr0 : 0 ≤ r) (hr1 : r ≤ 1) (t : ℕ) (ht : L ≤ t) :
    let req := fun s => required c |x s|
    let env := envelope (windowMin L req) r snap
    |x (t - L) * ((∑ j ∈ range (L + 1), env (t - j)) / (L + 1))| ≤ c := by
  intro req env
  have hreq0 : ∀ s, 0 ≤ req s := fun s => (required_pos hc).le
  have hm0 : ∀ s, 0 ≤ windowMin L req s := fun s =>
    (le_inf'_iff _ _).2 (fun k _ => hreq0 _)
  have hm1 : ∀ s, windowMin L req s ≤ 1 := fun s =>
    (windowMin_le L req s 0 (Nat.zero_le _) (Nat.zero_le _)).trans (required_le_one hc)
  have henv0 : ∀ s, 0 ≤ env s := fun s => (envelope_range _ r snap hm0 hm1 hr0 hr1 s).1
  have hg0 : 0 ≤ (∑ j ∈ range (L + 1), env (t - j)) / (L + 1) :=
    div_nonneg (sum_nonneg fun j _ => henv0 _) (by positivity)
  have hg := average_le_required L req (windowMin L req) env
    (fun s k hk hks => windowMin_le L req s k hk hks) (envelope_le _ r snap) t ht
  rw [abs_mul, abs_of_nonneg hg0]
  calc |x (t - L)| * ((∑ j ∈ range (L + 1), env (t - j)) / (L + 1))
      ≤ |x (t - L)| * req (t - L) := mul_le_mul_of_nonneg_left hg (abs_nonneg _)
    _ = required c |x (t - L)| * |x (t - L)| := mul_comm _ _
    _ ≤ c := required_mul_le hc

end MixingCore
