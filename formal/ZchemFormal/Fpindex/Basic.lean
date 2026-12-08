module

public import Mathlib

/-!
The similarity measures of `src/fpindex.zig` (`Metric.score`) and the
popcount bounds the index skips bins with (`Metric.bound`), in exact
rational arithmetic.

A fingerprint is a `Finset α`; `a = |A|` is the popcount of the query,
`b = |B|` that of the target and `c = |A ∩ B|` the bits they share.
-/

@[expose] public section

namespace Zchem.Fpindex

/-! ## The scores, written as the Zig code writes them -/

/-- `Metric.score` for `.tanimoto`: `c / (a + b - c)`, 0 when both are empty. -/
def tanimoto (a b c : ℕ) : ℚ :=
  if a + b = 0 then 0 else (c : ℚ) / ((a : ℚ) + b - c)

/-- `Metric.score` for `.dice`: `2 c / (a + b)`, 0 when both are empty. -/
def dice (a b c : ℕ) : ℚ :=
  if 0 < a + b then 2 * (c : ℚ) / ((a : ℚ) + b) else 0

/-- The denominator of the Tversky score. -/
def tverskyDen (α β : ℚ) (a b c : ℕ) : ℚ :=
  α * a + β * b + (1 - α - β) * c

/-- `Metric.score` for `.tversky`: 0 when either side is empty, 1 when the
denominator is 0, `c / (α a + β b + (1 - α - β) c)` otherwise. -/
def tversky (α β : ℚ) (a b c : ℕ) : ℚ :=
  if a = 0 ∨ b = 0 then 0
  else if tverskyDen α β a b c = 0 then 1
  else (c : ℚ) / tverskyDen α β a b c

/-- `Metric.bound`: the score with all of the smaller set in common. -/
def tanimotoBound (a b : ℕ) : ℚ := tanimoto a b (min a b)
/-- `Metric.bound` for Dice. -/
def diceBound (a b : ℕ) : ℚ := dice a b (min a b)
/-- `Metric.bound` for Tversky. -/
def tverskyBound (α β : ℚ) (a b : ℕ) : ℚ := tversky α β a b (min a b)

/-! ## Bits in common -/

theorem card_inter_le_min {α : Type*} [DecidableEq α] (A B : Finset α) :
    (A ∩ B).card ≤ min A.card B.card :=
  le_min (Finset.card_le_card Finset.inter_subset_left)
    (Finset.card_le_card Finset.inter_subset_right)

/-! ## Tversky: the general case -/

section Tversky

variable {α β : ℚ} {a b c c' : ℕ}

/-- With `c ≤ min a b` the denominator is `α (a - c) + β (b - c) + c ≥ c`:
it cannot vanish or change sign once a bit is shared. -/
theorem le_tverskyDen (hα : 0 ≤ α) (hβ : 0 ≤ β) (hca : c ≤ a) (hcb : c ≤ b) :
    (c : ℚ) ≤ tverskyDen α β a b c := by
  have h1 : (0 : ℚ) ≤ (a : ℚ) - c := by
    have : (c : ℚ) ≤ a := by exact_mod_cast hca
    linarith
  have h2 : (0 : ℚ) ≤ (b : ℚ) - c := by
    have : (c : ℚ) ≤ b := by exact_mod_cast hcb
    linarith
  have := mul_nonneg hα h1
  have := mul_nonneg hβ h2
  unfold tverskyDen
  nlinarith

theorem tverskyDen_pos (hα : 0 ≤ α) (hβ : 0 ≤ β) (hc : 0 < c) (hca : c ≤ a) (hcb : c ≤ b) :
    0 < tverskyDen α β a b c := by
  have h := le_tverskyDen hα hβ hca hcb
  have : (0 : ℚ) < c := by exact_mod_cast hc
  linarith

/-- The score when a bit is shared. -/
theorem tversky_eq_div (hα : 0 ≤ α) (hβ : 0 ≤ β) (hc : 0 < c) (hca : c ≤ a) (hcb : c ≤ b) :
    tversky α β a b c = (c : ℚ) / tverskyDen α β a b c := by
  have hd := tverskyDen_pos hα hβ hc hca hcb
  have ha : a ≠ 0 := by omega
  have hb : b ≠ 0 := by omega
  simp [tversky, ha, hb, hd.ne']

theorem tversky_nonneg (hα : 0 ≤ α) (hβ : 0 ≤ β) (hca : c ≤ a) (hcb : c ≤ b) :
    0 ≤ tversky α β a b c := by
  unfold tversky
  split_ifs with h1 h2
  · exact le_rfl
  · exact zero_le_one
  · have h := le_tverskyDen hα hβ hca hcb
    have : (0 : ℚ) ≤ c := by positivity
    exact div_nonneg this (by linarith)

/-- A score never exceeds 1 (for nonnegative weights). -/
theorem tversky_le_one (hα : 0 ≤ α) (hβ : 0 ≤ β) (hca : c ≤ a) (hcb : c ≤ b) :
    tversky α β a b c ≤ 1 := by
  unfold tversky
  split_ifs with h1 h2
  · exact zero_le_one
  · exact le_rfl
  · have h := le_tverskyDen hα hβ hca hcb
    have hc0 : (0 : ℚ) ≤ c := by positivity
    have hd : 0 < tverskyDen α β a b c := lt_of_le_of_ne (by linarith) (Ne.symm h2)
    rw [div_le_one hd]
    exact h

/-- **Every measure grows with `c`** (the comment on `Metric.bound`): for
weights `α, β ≥ 0` the Tversky score is monotone in the number of common
bits, as long as `c' ≤ min a b`. -/
theorem tversky_mono (hα : 0 ≤ α) (hβ : 0 ≤ β) (hcc : c ≤ c') (hca : c' ≤ a) (hcb : c' ≤ b) :
    tversky α β a b c ≤ tversky α β a b c' := by
  rcases Nat.eq_or_lt_of_le hcc with rfl | hlt
  · exact le_rfl
  have hc' : 0 < c' := by omega
  have ha : a ≠ 0 := by omega
  have hb : b ≠ 0 := by omega
  have ha0 : (0 : ℚ) < a := by exact_mod_cast Nat.pos_of_ne_zero ha
  have hb0 : (0 : ℚ) < b := by exact_mod_cast Nat.pos_of_ne_zero hb
  have hd' := tverskyDen_pos hα hβ hc' hca hcb
  rw [tversky_eq_div hα hβ hc' hca hcb]
  have hle := le_tverskyDen (a := a) (b := b) (c := c) hα hβ (by omega) (by omega)
  have hc0 : (0 : ℚ) ≤ c := by positivity
  have hccq : (c : ℚ) < c' := by exact_mod_cast hlt
  unfold tversky
  simp only [ha, hb, or_self, ite_false]
  split_ifs with hd
  · -- The denominator vanishes only for c = 0 and α = β = 0: every score is 1.
    have hc00 : (c : ℚ) = 0 := by linarith
    have hK : α * a + β * b = 0 := by
      unfold tverskyDen at hd
      rw [hc00] at hd
      linarith
    have hαa : 0 ≤ α * a := mul_nonneg hα ha0.le
    have hβb : 0 ≤ β * b := mul_nonneg hβ hb0.le
    have hα0 : α = 0 := by
      have : α * a = 0 := by linarith
      rcases mul_eq_zero.mp this with h | h
      · exact h
      · exact absurd h ha0.ne'
    have hβ0 : β = 0 := by
      have : β * b = 0 := by linarith
      rcases mul_eq_zero.mp this with h | h
      · exact h
      · exact absurd h hb0.ne'
    have hc'0 : (c' : ℚ) ≠ 0 := by positivity
    simp [tverskyDen, hα0, hβ0, hc'0]
  · have hdpos : 0 < tverskyDen α β a b c := lt_of_le_of_ne (by linarith) (Ne.symm hd)
    rw [div_le_div_iff₀ hdpos hd']
    have hK : 0 ≤ α * a + β * b := add_nonneg (mul_nonneg hα ha0.le) (mul_nonneg hβ hb0.le)
    unfold tverskyDen
    nlinarith [mul_nonneg hK (sub_nonneg.mpr hccq.le)]

/-- **The popcount bound** (`Metric.bound`): no target with `b` bits scores
above the bound, whatever bits it shares with the query. -/
theorem tversky_le_bound (hα : 0 ≤ α) (hβ : 0 ≤ β) (hca : c ≤ a) (hcb : c ≤ b) :
    tversky α β a b c ≤ tverskyBound α β a b :=
  tversky_mono hα hβ (le_min hca hcb) (min_le_left a b) (min_le_right a b)

/-- The bound on fingerprints. -/
theorem tversky_finset_le_bound {ι : Type*} [DecidableEq ι] (A B : Finset ι)
    (hα : 0 ≤ α) (hβ : 0 ≤ β) :
    tversky α β A.card B.card (A ∩ B).card ≤ tverskyBound α β A.card B.card :=
  tversky_le_bound hα hβ (Finset.card_le_card Finset.inter_subset_left)
    (Finset.card_le_card Finset.inter_subset_right)

/-- The bound below the query's popcount: `b / (α a + (1 - α) b)`. -/
theorem tverskyBound_of_le (hα : 0 ≤ α) (hβ : 0 ≤ β) (hb : 0 < b) (hba : b ≤ a) :
    tverskyBound α β a b = (b : ℚ) / (α * a + (1 - α) * b) := by
  unfold tverskyBound
  rw [min_eq_right hba, tversky_eq_div hα hβ hb hba le_rfl]
  congr 1
  unfold tverskyDen
  ring

/-- The bound above the query's popcount: `a / ((1 - β) a + β b)`. -/
theorem tverskyBound_of_ge (hα : 0 ≤ α) (hβ : 0 ≤ β) (ha : 0 < a) (hab : a ≤ b) :
    tverskyBound α β a b = (a : ℚ) / ((1 - β) * a + β * b) := by
  unfold tverskyBound
  rw [min_eq_left hab, tversky_eq_div hα hβ ha le_rfl hab]
  congr 1
  unfold tverskyDen
  ring

theorem tverskyBound_zero_left : tverskyBound α β 0 b = 0 := by
  simp [tverskyBound, tversky]

theorem tverskyBound_zero_right : tverskyBound α β a 0 = 0 := by
  simp [tverskyBound, tversky]

theorem tverskyBound_nonneg (hα : 0 ≤ α) (hβ : 0 ≤ β) : 0 ≤ tverskyBound α β a b :=
  tversky_nonneg hα hβ (min_le_left a b) (min_le_right a b)

end Tversky

/-! ## Tanimoto and Dice are Tversky with weights (1, 1) and (1/2, 1/2) -/

theorem tanimoto_eq_tversky {a b c : ℕ} (hca : c ≤ a) (hcb : c ≤ b) :
    tanimoto a b c = tversky 1 1 a b c := by
  have hcaq : (c : ℚ) ≤ a := by exact_mod_cast hca
  have hcbq : (c : ℚ) ≤ b := by exact_mod_cast hcb
  have hc0 : (0 : ℚ) ≤ c := by positivity
  have hden : tverskyDen 1 1 a b c = (a : ℚ) + b - c := by unfold tverskyDen; ring
  unfold tanimoto tversky
  rw [hden]
  by_cases ha : a = 0
  · subst ha
    have hc : c = 0 := by omega
    subst hc
    by_cases hb : b = 0 <;> simp [hb]
  by_cases hb : b = 0
  · subst hb
    have hc : c = 0 := by omega
    subst hc
    simp
  have ha0 : (0 : ℚ) < a := by exact_mod_cast Nat.pos_of_ne_zero ha
  have hne : (a : ℚ) + b - c ≠ 0 := by
    have : (0 : ℚ) < (a : ℚ) + b - c := by linarith
    exact this.ne'
  have hab : a + b ≠ 0 := by omega
  simp [ha, hb, hne]

theorem dice_eq_tversky {a b c : ℕ} (hca : c ≤ a) (hcb : c ≤ b) :
    dice a b c = tversky (1 / 2) (1 / 2) a b c := by
  have hden : tverskyDen (1 / 2) (1 / 2) a b c = ((a : ℚ) + b) / 2 := by
    unfold tverskyDen; ring
  unfold dice tversky
  rw [hden]
  by_cases ha : a = 0
  · subst ha
    have hc : c = 0 := by omega
    subst hc
    by_cases hb : b = 0 <;> simp [hb]
  by_cases hb : b = 0
  · subst hb
    have hc : c = 0 := by omega
    subst hc
    simp
  have ha0 : (0 : ℚ) < a := by exact_mod_cast Nat.pos_of_ne_zero ha
  have hb0 : (0 : ℚ) < b := by exact_mod_cast Nat.pos_of_ne_zero hb
  have hne : ((a : ℚ) + b) / 2 ≠ 0 := by positivity
  have hab : 0 < a + b := by omega
  simp only [ha, hb, or_self, ite_false, hab, ite_true, hne]
  field_simp

theorem tanimotoBound_eq_tversky (a b : ℕ) : tanimotoBound a b = tverskyBound 1 1 a b :=
  tanimoto_eq_tversky (min_le_left a b) (min_le_right a b)

theorem diceBound_eq_tversky (a b : ℕ) : diceBound a b = tverskyBound (1 / 2) (1 / 2) a b :=
  dice_eq_tversky (min_le_left a b) (min_le_right a b)

/-! ## The bounds of Tanimoto and Dice in closed form -/

/-- Swamidass and Baldi's bound: `min(a, b) / max(a, b)` (0 for two empty
fingerprints, as `0 / 0 = 0` in Lean and in `Metric.score`). -/
theorem tanimotoBound_eq (a b : ℕ) :
    tanimotoBound a b = ((min a b : ℕ) : ℚ) / ((max a b : ℕ) : ℚ) := by
  unfold tanimotoBound tanimoto
  rcases le_total a b with h | h
  · rw [min_eq_left h, max_eq_right h]
    by_cases h0 : a + b = 0
    · have : a = 0 := by omega
      simp [this]
    · simp only [h0, ↓reduceIte]
      congr 1
      ring
  · rw [min_eq_right h, max_eq_left h]
    by_cases h0 : a + b = 0
    · have : b = 0 := by omega
      simp [this]
    · simp only [h0, ↓reduceIte]
      congr 1
      ring

theorem diceBound_eq (a b : ℕ) :
    diceBound a b = 2 * ((min a b : ℕ) : ℚ) / ((a : ℚ) + b) := by
  unfold diceBound dice
  by_cases h0 : 0 < a + b
  · simp [h0]
  · have ha : a = 0 := by omega
    have hb : b = 0 := by omega
    simp [ha, hb]

/-- Tanimoto: `c / (a + b - c) ≤ min(a, b) / max(a, b)`. -/
theorem tanimoto_le_bound {a b c : ℕ} (hca : c ≤ a) (hcb : c ≤ b) :
    tanimoto a b c ≤ ((min a b : ℕ) : ℚ) / ((max a b : ℕ) : ℚ) := by
  rw [← tanimotoBound_eq, tanimotoBound_eq_tversky, tanimoto_eq_tversky hca hcb]
  exact tversky_le_bound zero_le_one zero_le_one hca hcb

/-- Dice: `2 c / (a + b) ≤ 2 min(a, b) / (a + b)`. -/
theorem dice_le_bound {a b c : ℕ} (hca : c ≤ a) (hcb : c ≤ b) :
    dice a b c ≤ 2 * ((min a b : ℕ) : ℚ) / ((a : ℚ) + b) := by
  rw [← diceBound_eq, diceBound_eq_tversky, dice_eq_tversky hca hcb]
  exact tversky_le_bound (by norm_num) (by norm_num) hca hcb

theorem tanimoto_finset_le_bound {ι : Type*} [DecidableEq ι] (A B : Finset ι) :
    tanimoto A.card B.card (A ∩ B).card
      ≤ ((min A.card B.card : ℕ) : ℚ) / ((max A.card B.card : ℕ) : ℚ) :=
  tanimoto_le_bound (Finset.card_le_card Finset.inter_subset_left)
    (Finset.card_le_card Finset.inter_subset_right)

theorem dice_finset_le_bound {ι : Type*} [DecidableEq ι] (A B : Finset ι) :
    dice A.card B.card (A ∩ B).card
      ≤ 2 * ((min A.card B.card : ℕ) : ℚ) / ((A.card : ℚ) + B.card) :=
  dice_le_bound (Finset.card_le_card Finset.inter_subset_left)
    (Finset.card_le_card Finset.inter_subset_right)

/-- Monotone in `c` for Tanimoto. -/
theorem tanimoto_mono {a b c c' : ℕ} (hcc : c ≤ c') (hca : c' ≤ a) (hcb : c' ≤ b) :
    tanimoto a b c ≤ tanimoto a b c' := by
  rw [tanimoto_eq_tversky (hcc.trans hca) (hcc.trans hcb), tanimoto_eq_tversky hca hcb]
  exact tversky_mono zero_le_one zero_le_one hcc hca hcb

/-- Monotone in `c` for Dice. -/
theorem dice_mono {a b c c' : ℕ} (hcc : c ≤ c') (hca : c' ≤ a) (hcb : c' ≤ b) :
    dice a b c ≤ dice a b c' := by
  rw [dice_eq_tversky (hcc.trans hca) (hcc.trans hcb), dice_eq_tversky hca hcb]
  exact tversky_mono (by norm_num) (by norm_num) hcc hca hcb

end Zchem.Fpindex
