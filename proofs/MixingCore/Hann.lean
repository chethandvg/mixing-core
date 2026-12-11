/-
SPDX-License-Identifier: Apache-2.0
SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama
-/
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic

/-!
# Window sums of the key-keeping stage

The periodic Hann window of length `n` is `w(i) = 1/2 − 1/2·cos(2πi/n)`. Here it is
written as a function of the phase `θ = 2πi/n`: moving `i` by `n/2` adds `π` to the
phase, by `n/4` adds `π/2`.

* `hann_half`: two windows half a window apart sum to 1, so overlap-add with hop
  `n/2` (the percussive branch) needs no division (`mix:HANN-OLA`).
* `hann_sq_quarter`: the squares of four windows a quarter window apart sum to 3/2,
  so analysis and synthesis with the same window at hop `n/4` (the split and the
  phase vocoder) are undone by the factor 2/3.
-/

namespace MixingCore

open Real

/-- The periodic Hann window at phase `θ`. -/
noncomputable def hann (θ : ℝ) : ℝ := 1 / 2 - cos θ / 2

/-- **Hop n/2:** two windows half a window apart sum to exactly 1. -/
theorem hann_half (θ : ℝ) : hann θ + hann (θ + π) = 1 := by
  unfold hann
  rw [cos_add_pi]
  ring

/-- **Hop n/4:** the squares of four windows a quarter window apart sum to exactly 3/2. -/
theorem hann_sq_quarter (θ : ℝ) :
    hann θ ^ 2 + hann (θ + π / 2) ^ 2 + hann (θ + π) ^ 2 + hann (θ + 3 * π / 2) ^ 2 = 3 / 2 := by
  have h1 : cos (θ + π / 2) = -sin θ := cos_add_pi_div_two θ
  have h3 : cos (θ + 3 * π / 2) = sin θ := by
    rw [show θ + 3 * π / 2 = (θ + π / 2) + π by ring, cos_add_pi, h1]
    ring
  unfold hann
  rw [h1, cos_add_pi, h3]
  linear_combination (1 / 2 : ℝ) * sin_sq_add_cos_sq θ

/-- Both sums at once: the identities the stage's overlap-add relies on. -/
theorem hann_ola (θ : ℝ) :
    hann θ + hann (θ + π) = 1 ∧
      hann θ ^ 2 + hann (θ + π / 2) ^ 2 + hann (θ + π) ^ 2 + hann (θ + 3 * π / 2) ^ 2 = 3 / 2 :=
  ⟨hann_half θ, hann_sq_quarter θ⟩

end MixingCore
