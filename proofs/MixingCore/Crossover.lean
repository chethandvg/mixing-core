/-
SPDX-License-Identifier: Apache-2.0
SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama
-/
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic

/-!
# The three-band split adds back to an allpass

The Rust crate splits the sound with fourth-order Linkwitz–Riley crossovers: each
crossover's low-pass is a second-order Butterworth low-pass applied twice, its
high-pass a Butterworth high-pass applied twice. The definitions here are the
transfer functions of those sections, in the variable `s` of the analogue
prototype with angular cutoff `w`:

* `lp w s = w² / D(s)`, `hp w s = s² / D(s)`, `ap w s = N(s) / D(s)` with
  `D(s) = s² + √2·w·s + w²` and `N(s) = s² − √2·w·s + w²`.

The digital filters are the bilinear transform of these: `s = c·(z − 1)/(z + 1)`
for a constant `c > 0` (the Rust code uses `w = 1` and `c = 1/tan(π·f/sr)`, the
prewarped transform). Results:

* `lr4_sum`: low-pass squared plus high-pass squared is the allpass `N/D`
  (`mix:LR4-SUM-IS-ALLPASS`).
* `ap_norm_imag`: on the imaginary axis the allpass has magnitude 1.
* `bilinear_re`: the bilinear transform maps the unit circle to the imaginary axis.
* `split_sum` and `split_flat`: the three bands of the split
  (`low = AP₂·LP₁²`, `mid = LP₂²·HP₁²`, `high = HP₂²·HP₁²`) add up to `AP₂·AP₁`,
  which has magnitude exactly 1 at every point of the unit circle, that is at
  every frequency (`mix:SPLIT-FLAT`).

Everything here is exact complex arithmetic; the floating-point code is checked
against it by the golden vectors and the property tests.
-/

namespace MixingCore

open Complex

/-- The denominator `s² + √2·w·s + w²` of a second-order Butterworth section. -/
noncomputable def den (w : ℝ) (s : ℂ) : ℂ := s ^ 2 + (Real.sqrt 2 : ℂ) * w * s + (w : ℂ) ^ 2

/-- The numerator `s² − √2·w·s + w²` of the matching allpass. -/
noncomputable def num (w : ℝ) (s : ℂ) : ℂ := s ^ 2 - (Real.sqrt 2 : ℂ) * w * s + (w : ℂ) ^ 2

/-- Second-order Butterworth low-pass. -/
noncomputable def lp (w : ℝ) (s : ℂ) : ℂ := (w : ℂ) ^ 2 / den w s

/-- Second-order Butterworth high-pass. -/
noncomputable def hp (w : ℝ) (s : ℂ) : ℂ := s ^ 2 / den w s

/-- Second-order allpass with the same poles. -/
noncomputable def ap (w : ℝ) (s : ℂ) : ℂ := num w s / den w s

/-- `N·D = w⁴ + s⁴`, because `(√2)² = 2`. -/
theorem num_mul_den (w : ℝ) (s : ℂ) : num w s * den w s = ((w : ℂ) ^ 2) ^ 2 + (s ^ 2) ^ 2 := by
  have h2 : ((Real.sqrt 2 : ℝ) : ℂ) ^ 2 = 2 := by
    rw [← Complex.ofReal_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)]
    norm_num
  unfold num den
  linear_combination (-(w : ℂ) ^ 2 * s ^ 2) * h2

/-- A fourth-order Linkwitz–Riley crossover sums to an allpass:
`LP² + HP² = N/D` wherever `D(s) ≠ 0`. -/
theorem lr4_sum (w : ℝ) (s : ℂ) (h : den w s ≠ 0) : lp w s ^ 2 + hp w s ^ 2 = ap w s := by
  unfold lp hp ap
  rw [div_pow, div_pow, ← add_div, ← num_mul_den]
  field_simp

/-- On the imaginary axis the numerator is the conjugate of the denominator. -/
theorem num_imag (w y : ℝ) : num w (y * I) = (starRingEnd ℂ) (den w (y * I)) := by
  apply Complex.ext <;> simp [num, den, pow_two]

/-- The denominator has no zero on the imaginary axis when `w > 0`. -/
theorem den_imag_ne_zero (w y : ℝ) (hw : 0 < w) : den w (y * I) ≠ 0 := by
  have hs : (0 : ℝ) < Real.sqrt 2 := Real.sqrt_pos.2 (by norm_num)
  have ere : (den w (y * I)).re = w ^ 2 - y ^ 2 := by
    simp [den, pow_two]
    ring
  have eim : (den w (y * I)).im = Real.sqrt 2 * w * y := by simp [den, pow_two]
  intro h
  rw [h, Complex.zero_re] at ere
  rw [h, Complex.zero_im] at eim
  have hy : y = 0 := (mul_eq_zero.1 eim.symm).resolve_left (mul_ne_zero hs.ne' hw.ne')
  subst hy
  nlinarith

/-- The allpass has magnitude 1 at every point `y·i` of the imaginary axis. -/
theorem ap_norm_imag (w y : ℝ) (hw : 0 < w) : ‖ap w (y * I)‖ = 1 := by
  have hd := den_imag_ne_zero w y hw
  unfold ap
  rw [norm_div, num_imag, Complex.norm_conj, div_self (norm_ne_zero_iff.2 hd)]

/-- The bilinear transform maps the unit circle to the imaginary axis:
`Re((z − 1)/(z + 1)) = 0` when `‖z‖ = 1`. (At `z = −1` Lean's division by zero
gives 0, which is also on the axis.) -/
theorem bilinear_re (z : ℂ) (hz : ‖z‖ = 1) : ((z - 1) / (z + 1)).re = 0 := by
  have h : z.re * z.re + z.im * z.im = 1 := by
    rw [← Complex.normSq_apply, Complex.normSq_eq_norm_sq, hz]
    norm_num
  rw [Complex.div_re]
  simp only [Complex.sub_re, Complex.add_re, Complex.one_re, Complex.sub_im,
    Complex.add_im, Complex.one_im, sub_zero, add_zero]
  rw [← add_div]
  have h0 : (z.re - 1) * (z.re + 1) + z.im * z.im = 0 := by linear_combination h
  rw [h0, zero_div]

/-- The bilinear transform `s = c·(z − 1)/(z + 1)`. -/
noncomputable def bilinear (c : ℝ) (z : ℂ) : ℂ := c * ((z - 1) / (z + 1))

/-- A point of the unit circle goes to a point `y·i` of the imaginary axis. -/
theorem bilinear_imag (c : ℝ) (z : ℂ) (hz : ‖z‖ = 1) :
    bilinear c z = ((bilinear c z).im : ℂ) * I := by
  have hre : (bilinear c z).re = 0 := by
    simp [bilinear, Complex.mul_re, bilinear_re z hz]
  apply Complex.ext <;> simp [hre]

/-- The low band: the low-pass of the lower crossover (`w₁`, `c₁`), squared, then
the allpass of the upper crossover (`w₂`, `c₂`), which matches its phase. -/
noncomputable def low (w₁ c₁ w₂ c₂ : ℝ) (z : ℂ) : ℂ :=
  ap w₂ (bilinear c₂ z) * lp w₁ (bilinear c₁ z) ^ 2

/-- The mid band: the lower crossover's high-pass, then the upper one's low-pass. -/
noncomputable def mid (w₁ c₁ w₂ c₂ : ℝ) (z : ℂ) : ℂ :=
  lp w₂ (bilinear c₂ z) ^ 2 * hp w₁ (bilinear c₁ z) ^ 2

/-- The high band: both crossovers' high-passes. -/
noncomputable def high (w₁ c₁ w₂ c₂ : ℝ) (z : ℂ) : ℂ :=
  hp w₂ (bilinear c₂ z) ^ 2 * hp w₁ (bilinear c₁ z) ^ 2

/-- The three bands add up to the product of the two crossovers' allpasses. -/
theorem split_sum (w₁ c₁ w₂ c₂ : ℝ) (z : ℂ) (h₁ : den w₁ (bilinear c₁ z) ≠ 0)
    (h₂ : den w₂ (bilinear c₂ z) ≠ 0) :
    low w₁ c₁ w₂ c₂ z + mid w₁ c₁ w₂ c₂ z + high w₁ c₁ w₂ c₂ z =
      ap w₂ (bilinear c₂ z) * ap w₁ (bilinear c₁ z) := by
  unfold low mid high
  rw [← lr4_sum w₁ _ h₁, ← lr4_sum w₂ _ h₂]
  ring

/-- **The split is flat.** At every point of the unit circle (every frequency of
the digital filters) the sum of the three bands has magnitude exactly 1, for any
two crossovers with `w₁, w₂ > 0`. -/
theorem split_flat (w₁ c₁ w₂ c₂ : ℝ) (hw₁ : 0 < w₁) (hw₂ : 0 < w₂) (z : ℂ) (hz : ‖z‖ = 1) :
    ‖low w₁ c₁ w₂ c₂ z + mid w₁ c₁ w₂ c₂ z + high w₁ c₁ w₂ c₂ z‖ = 1 := by
  have e₁ := bilinear_imag c₁ z hz
  have e₂ := bilinear_imag c₂ z hz
  have h₁ : den w₁ (bilinear c₁ z) ≠ 0 := by
    rw [e₁]
    exact den_imag_ne_zero w₁ _ hw₁
  have h₂ : den w₂ (bilinear c₂ z) ≠ 0 := by
    rw [e₂]
    exact den_imag_ne_zero w₂ _ hw₂
  rw [split_sum w₁ c₁ w₂ c₂ z h₁ h₂, norm_mul, e₁, e₂, ap_norm_imag w₁ _ hw₁,
    ap_norm_imag w₂ _ hw₂, one_mul]

end MixingCore
