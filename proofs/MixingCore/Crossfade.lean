/-
SPDX-License-Identifier: Apache-2.0
SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama
-/
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic

/-!
# Crossfader laws

The fader position `x` runs from 0 (only deck A) to 1 (only deck B). The Rust
function `crossfade_gains` returns the two gains `(a, b)`.

* **Smooth** (constant power): `a = sin(π/2·(1 − x))`, `b = sin(π/2·x)`.
  `smooth_power`: `a² + b² = 1` at every position (`mix:CROSSFADE-CONSTANT-POWER`);
  `smooth_ends`, `smooth_symm`, `smooth_mid`, `smoothB_mono`, `smooth_range`.
* **Sharp** (cut): `a = min(1, (1 − x)/w)`, `b = min(1, x/w)` for a cut width
  `w > 0`. `sharp_*`: both decks are at full level between `w` and `1 − w`, each
  gain stays in `[0, 1]`, and a deck is silent at the far end
  (`mix:CROSSFADE-CUT`).
-/

namespace MixingCore

open Real

/-- Smooth law, gain of deck A. -/
noncomputable def smoothA (x : ℝ) : ℝ := sin (π / 2 * (1 - x))

/-- Smooth law, gain of deck B. -/
noncomputable def smoothB (x : ℝ) : ℝ := sin (π / 2 * x)

/-- **Constant power:** `a² + b² = 1` at every fader position. -/
theorem smooth_power (x : ℝ) : smoothA x ^ 2 + smoothB x ^ 2 = 1 := by
  unfold smoothA smoothB
  rw [show π / 2 * (1 - x) = π / 2 - π / 2 * x by ring, sin_pi_div_two_sub]
  exact cos_sq_add_sin_sq _

/-- At the ends one deck is at full level and the other silent. -/
theorem smooth_ends : smoothA 0 = 1 ∧ smoothB 0 = 0 ∧ smoothA 1 = 0 ∧ smoothB 1 = 1 := by
  simp [smoothA, smoothB]

/-- The law is the same seen from either side. -/
theorem smooth_symm (x : ℝ) : smoothA x = smoothB (1 - x) := rfl

/-- In the middle both gains are `√2/2`, that is −3.01 dB each. -/
theorem smooth_mid : smoothA (1 / 2) = √2 / 2 ∧ smoothB (1 / 2) = √2 / 2 := by
  have h : π / 2 * (1 / 2) = π / 4 := by ring
  have h' : π / 2 * (1 - 1 / 2) = π / 4 := by ring
  simp only [smoothA, smoothB, h, h', sin_pi_div_four, and_self]

/-- Moving the fader towards B always raises B's gain (on `[0, 1]`). -/
theorem smoothB_mono : StrictMonoOn smoothB (Set.Icc 0 1) := by
  intro x hx y hy hxy
  apply strictMonoOn_sin
  · constructor <;> nlinarith [pi_pos, hx.1, hx.2]
  · constructor <;> nlinarith [pi_pos, hy.1, hy.2]
  · nlinarith [pi_pos]

/-- On `[0, 1]` both gains lie in `[0, 1]`. -/
theorem smooth_range (x : ℝ) (hx : x ∈ Set.Icc (0 : ℝ) 1) :
    0 ≤ smoothB x ∧ smoothB x ≤ 1 ∧ 0 ≤ smoothA x ∧ smoothA x ≤ 1 := by
  have hb : 0 ≤ smoothB x := by
    apply sin_nonneg_of_nonneg_of_le_pi <;> nlinarith [pi_pos, hx.1, hx.2]
  have ha : 0 ≤ smoothA x := by
    apply sin_nonneg_of_nonneg_of_le_pi <;> nlinarith [pi_pos, hx.1, hx.2]
  exact ⟨hb, sin_le_one _, ha, sin_le_one _⟩

/-- Sharp law, gain of deck A, cut width `w`. -/
noncomputable def sharpA (w x : ℝ) : ℝ := min 1 ((1 - x) / w)

/-- Sharp law, gain of deck B, cut width `w`. -/
noncomputable def sharpB (w x : ℝ) : ℝ := min 1 (x / w)

/-- The sharp law is the same seen from either side. -/
theorem sharp_symm (w x : ℝ) : sharpA w x = sharpB w (1 - x) := rfl

/-- Deck B is silent at the A end. -/
theorem sharp_zero (w : ℝ) : sharpB w 0 = 0 := by simp [sharpB]

/-- Deck B is at full level once the fader is at least `w` from the A end. -/
theorem sharp_full (w x : ℝ) (hw : 0 < w) (hx : w ≤ x) : sharpB w x = 1 :=
  min_eq_left ((one_le_div hw).2 hx)

/-- Between `w` and `1 − w` both decks are at full level. -/
theorem sharp_both_full (w x : ℝ) (hw : 0 < w) (h₁ : w ≤ x) (h₂ : x ≤ 1 - w) :
    sharpA w x = 1 ∧ sharpB w x = 1 :=
  ⟨sharp_full w (1 - x) hw (by linarith), sharp_full w x hw h₁⟩

/-- Each sharp gain stays in `[0, 1]` for a fader position in `[0, 1]`. -/
theorem sharp_range (w x : ℝ) (hw : 0 < w) (hx : x ∈ Set.Icc (0 : ℝ) 1) :
    0 ≤ sharpB w x ∧ sharpB w x ≤ 1 ∧ 0 ≤ sharpA w x ∧ sharpA w x ≤ 1 :=
  ⟨le_min zero_le_one (div_nonneg hx.1 hw.le), min_le_left _ _,
    le_min zero_le_one (div_nonneg (by linarith [hx.2]) hw.le), min_le_left _ _⟩

end MixingCore
