module

public import ZchemFormal.Fpindex.Basic

/-!
Bin skipping: soundness for a threshold, the shape of the bound as a
function of the target's popcount (it rises up to the query's popcount and
falls after it), and the popcount range `[lo, hi]` a threshold leaves.

Zig: `candidateBins`, `Block.active`, `Block.scan` in `src/fpindex.zig`.
-/

@[expose] public section

namespace Zchem.Fpindex

variable {α β t : ℚ} {a b b' c : ℕ}

/-! ## Threshold search: a bin whose bound is below the threshold has no hit -/

/-- `candidateBins` drops a bin when `bound(a, b) < T` (the code adds a
slack to the bound, which only keeps more bins). No fingerprint in that bin
reaches the threshold. -/
theorem tversky_skip_sound (hα : 0 ≤ α) (hβ : 0 ≤ β) (hca : c ≤ a) (hcb : c ≤ b)
    (h : tverskyBound α β a b < t) : tversky α β a b c < t :=
  lt_of_le_of_lt (tversky_le_bound hα hβ hca hcb) h

theorem tanimoto_skip_sound (hca : c ≤ a) (hcb : c ≤ b)
    (h : tanimotoBound a b < t) : tanimoto a b c < t := by
  rw [tanimotoBound_eq] at h
  exact lt_of_le_of_lt (tanimoto_le_bound hca hcb) h

theorem dice_skip_sound (hca : c ≤ a) (hcb : c ≤ b)
    (h : diceBound a b < t) : dice a b c < t := by
  rw [diceBound_eq] at h
  exact lt_of_le_of_lt (dice_le_bound hca hcb) h

/-- The same on fingerprints: with `B` in a skipped bin, `B` is no hit. -/
theorem skip_bin_sound {ι : Type*} [DecidableEq ι] (A B : Finset ι)
    (hα : 0 ≤ α) (hβ : 0 ≤ β) (h : tverskyBound α β A.card B.card < t) :
    tversky α β A.card B.card (A ∩ B).card < t :=
  tversky_skip_sound hα hβ (Finset.card_le_card Finset.inter_subset_left)
    (Finset.card_le_card Finset.inter_subset_right) h

/-! ## The bound is unimodal in the target's popcount

`Block.scan` reads the bins outward from the popcounts of its queries and
stops on a side at the first bin no query can use: "beyond every member's
popcount the bounds only fall". -/

/-- Below the query's popcount the bound rises with `b`. -/
theorem tverskyBound_mono_below (hα : 0 ≤ α) (hβ : 0 ≤ β) (hbb : b ≤ b') (hba : b' ≤ a) :
    tverskyBound α β a b ≤ tverskyBound α β a b' := by
  rcases Nat.eq_zero_or_pos b with rfl | hb
  · rw [tverskyBound_zero_right]
    exact tverskyBound_nonneg hα hβ
  have hb' : 0 < b' := by omega
  rw [tverskyBound_of_le hα hβ hb (hbb.trans hba), tverskyBound_of_le hα hβ hb' hba]
  have hbq : (0 : ℚ) < b := by exact_mod_cast hb
  have hbbq : (b : ℚ) ≤ b' := by exact_mod_cast hbb
  have hbaq : (b' : ℚ) ≤ a := by exact_mod_cast hba
  have hd : ∀ x : ℚ, 0 < x → x ≤ a → 0 < α * a + (1 - α) * x := by
    intro x hx hxa
    have := mul_nonneg hα (sub_nonneg.mpr hxa)
    nlinarith
  rw [div_le_div_iff₀ (hd b hbq (hbbq.trans hbaq)) (hd b' (by linarith) hbaq)]
  have h1 : 0 ≤ α * a := mul_nonneg hα (by linarith)
  nlinarith [mul_nonneg h1 (sub_nonneg.mpr hbbq)]

/-- Above the query's popcount the bound falls with `b`. -/
theorem tverskyBound_anti_above (hα : 0 ≤ α) (hβ : 0 ≤ β) (hab : a ≤ b) (hbb : b ≤ b') :
    tverskyBound α β a b' ≤ tverskyBound α β a b := by
  rcases Nat.eq_zero_or_pos a with rfl | ha
  · rw [tverskyBound_zero_left, tverskyBound_zero_left]
  rw [tverskyBound_of_ge hα hβ ha hab, tverskyBound_of_ge hα hβ ha (hab.trans hbb)]
  have haq : (0 : ℚ) < a := by exact_mod_cast ha
  have habq : (a : ℚ) ≤ b := by exact_mod_cast hab
  have hbbq : (b : ℚ) ≤ b' := by exact_mod_cast hbb
  have hd : ∀ x : ℚ, (a : ℚ) ≤ x → 0 < (1 - β) * a + β * x := by
    intro x hx
    have := mul_nonneg hβ (sub_nonneg.mpr hx)
    nlinarith
  apply div_le_div_of_nonneg_left haq.le (hd b habq)
  have := mul_nonneg hβ (sub_nonneg.mpr hbbq)
  linarith

/-- The best bin is the query's own popcount. -/
theorem tverskyBound_le_self (hα : 0 ≤ α) (hβ : 0 ≤ β) :
    tverskyBound α β a b ≤ tverskyBound α β a a := by
  rcases le_total b a with h | h
  · exact tverskyBound_mono_below hα hβ h le_rfl
  · exact tverskyBound_anti_above hα hβ le_rfl h

/-- Once a bin above the query's popcount is below a level, so is every
bin further up (`Block.scan`, the rising side). -/
theorem stop_above (hα : 0 ≤ α) (hβ : 0 ≤ β) (hab : a ≤ b) (hbb : b ≤ b')
    (h : tverskyBound α β a b < t) : tverskyBound α β a b' < t :=
  lt_of_le_of_lt (tverskyBound_anti_above hα hβ hab hbb) h

/-- Once a bin below the query's popcount is below a level, so is every
bin further down (`Block.scan`, the falling side). -/
theorem stop_below (hα : 0 ≤ α) (hβ : 0 ≤ β) (hbb : b ≤ b') (hba : b' ≤ a)
    (h : tverskyBound α β a b' < t) : tverskyBound α β a b < t :=
  lt_of_le_of_lt (tverskyBound_mono_below hα hβ hbb hba) h

theorem tanimotoBound_mono_below (hbb : b ≤ b') (hba : b' ≤ a) :
    tanimotoBound a b ≤ tanimotoBound a b' := by
  rw [tanimotoBound_eq_tversky, tanimotoBound_eq_tversky]
  exact tverskyBound_mono_below zero_le_one zero_le_one hbb hba

theorem tanimotoBound_anti_above (hab : a ≤ b) (hbb : b ≤ b') :
    tanimotoBound a b' ≤ tanimotoBound a b := by
  rw [tanimotoBound_eq_tversky, tanimotoBound_eq_tversky]
  exact tverskyBound_anti_above zero_le_one zero_le_one hab hbb

theorem diceBound_mono_below (hbb : b ≤ b') (hba : b' ≤ a) :
    diceBound a b ≤ diceBound a b' := by
  rw [diceBound_eq_tversky, diceBound_eq_tversky]
  exact tverskyBound_mono_below (by norm_num) (by norm_num) hbb hba

theorem diceBound_anti_above (hab : a ≤ b) (hbb : b ≤ b') :
    diceBound a b' ≤ diceBound a b := by
  rw [diceBound_eq_tversky, diceBound_eq_tversky]
  exact tverskyBound_anti_above (by norm_num) (by norm_num) hab hbb

/-! ## The popcount range of a threshold

The bins with `bound(a, b) ≥ T` are exactly an interval of popcounts, with
closed forms in exact arithmetic. -/

/-- Tversky: for `0 < T ≤ 1`, weights `≥ 0` and a non-empty query, the bins
that reach `T` are those with

  `max(1, ⌈T α a / (1 - T + T α)⌉) ≤ b`  and  (`β = 0` or `b ≤ ⌊a (1 - T + T β) / (T β)⌋`).

With `β = 0` there is no upper limit. (When `1 - T + T α = 0`, that is
`T = 1` and `α = 0`, the quotient is `0` by Lean's convention and the lower
limit is 1, which is right: every non-empty subset of the query scores 1.) -/
theorem tverskyBound_ge_iff (hα : 0 ≤ α) (hβ : 0 ≤ β) (ht : 0 < t) (ht1 : t ≤ 1) (ha : 0 < a) :
    t ≤ tverskyBound α β a b ↔
      max 1 ⌈t * α * a / (1 - t + t * α)⌉₊ ≤ b ∧
        (β = 0 ∨ b ≤ ⌊(a : ℚ) * (1 - t + t * β) / (t * β)⌋₊) := by
  have haq : (0 : ℚ) < a := by exact_mod_cast ha
  have hlo_nonneg : 0 ≤ 1 - t + t * α := by nlinarith [mul_nonneg ht.le hα]
  -- The lower limit never exceeds the query's popcount.
  have hlo_le : t * α * a / (1 - t + t * α) ≤ a := by
    rcases eq_or_lt_of_le hlo_nonneg with h0 | hpos
    · rw [← h0, div_zero]; exact haq.le
    · rw [div_le_iff₀ hpos]; nlinarith
  rcases Nat.eq_zero_or_pos b with rfl | hb
  · -- An empty target scores 0.
    rw [tverskyBound_zero_right]
    constructor
    · intro h; exact absurd h (not_le.mpr ht)
    · rintro ⟨h, -⟩
      have : 1 ≤ 0 := le_trans (le_max_left _ _) h
      omega
  have hbq : (0 : ℚ) < b := by exact_mod_cast hb
  rcases le_or_gt b a with hba | hab
  · -- Below the query's popcount: only the lower limit matters.
    have hbaq : (b : ℚ) ≤ a := by exact_mod_cast hba
    have hden : 0 < α * a + (1 - α) * b := by
      have := mul_nonneg hα (sub_nonneg.mpr hbaq)
      nlinarith
    rw [tverskyBound_of_le hα hβ hb hba, le_div_iff₀ hden]
    have hupper : β = 0 ∨ b ≤ ⌊(a : ℚ) * (1 - t + t * β) / (t * β)⌋₊ := by
      rcases eq_or_lt_of_le hβ with h0 | hβpos
      · exact Or.inl h0.symm
      · right
        have htβ : 0 < t * β := mul_pos ht hβpos
        apply Nat.le_floor
        rw [le_div_iff₀ htβ]
        nlinarith [mul_nonneg haq.le (sub_nonneg.mpr ht1), mul_nonneg htβ.le (sub_nonneg.mpr hbaq)]
    constructor
    · intro h
      refine ⟨max_le hb ?_, hupper⟩
      apply Nat.ceil_le.mpr
      rcases eq_or_lt_of_le hlo_nonneg with h0 | hpos
      · rw [← h0, div_zero]; exact hbq.le
      · rw [div_le_iff₀ hpos]; nlinarith
    · rintro ⟨h, -⟩
      have hceil : t * α * a / (1 - t + t * α) ≤ b :=
        Nat.ceil_le.mp (le_trans (le_max_right _ _) h)
      rcases eq_or_lt_of_le hlo_nonneg with h0 | hpos
      · -- T = 1 and α = 0: the bound is 1.
        have hα0 : t * α = 0 := by
          have h1 : 0 ≤ 1 - t := sub_nonneg.mpr ht1
          have h2 : 0 ≤ t * α := mul_nonneg ht.le hα
          linarith
        have ht1' : t = 1 := by linarith
        have : α = 0 := by
          rcases mul_eq_zero.mp hα0 with h | h
          · exact absurd h ht.ne'
          · exact h
        subst this
        rw [ht1']
        linarith
      · rw [div_le_iff₀ hpos] at hceil
        nlinarith
  · -- Above the query's popcount: only the upper limit matters.
    have habq : (a : ℚ) < b := by exact_mod_cast hab
    have hden : 0 < (1 - β) * a + β * b := by
      have := mul_nonneg hβ (sub_nonneg.mpr habq.le)
      nlinarith
    rw [tverskyBound_of_ge hα hβ ha hab.le, le_div_iff₀ hden]
    have hlower : max 1 ⌈t * α * a / (1 - t + t * α)⌉₊ ≤ b := by
      refine max_le hb ?_
      have : ⌈t * α * a / (1 - t + t * α)⌉₊ ≤ a := Nat.ceil_le.mpr hlo_le
      omega
    constructor
    · intro h
      refine ⟨hlower, ?_⟩
      rcases eq_or_lt_of_le hβ with h0 | hβpos
      · exact Or.inl h0.symm
      · right
        have htβ : 0 < t * β := mul_pos ht hβpos
        apply Nat.le_floor
        rw [le_div_iff₀ htβ]
        nlinarith
    · rintro ⟨-, h | h⟩
      · subst h
        nlinarith
      · rcases eq_or_lt_of_le hβ with h0 | hβpos
        · rw [← h0]; nlinarith
        · have htβ : 0 < t * β := mul_pos ht hβpos
          have hfl : (b : ℚ) ≤ (a : ℚ) * (1 - t + t * β) / (t * β) := by
            have hnn : 0 ≤ (a : ℚ) * (1 - t + t * β) / (t * β) := by
              apply div_nonneg _ htβ.le
              exact mul_nonneg haq.le (by nlinarith)
            exact (Nat.le_floor_iff hnn).mp h
          rw [le_div_iff₀ htβ] at hfl
          nlinarith

/-- Tanimoto (Swamidass and Baldi): the bins that reach `T` are exactly
`⌈a T⌉ ≤ b ≤ ⌊a / T⌋`. -/
theorem tanimotoBound_ge_iff (ht : 0 < t) (ht1 : t ≤ 1) (ha : 0 < a) :
    t ≤ tanimotoBound a b ↔ ⌈(a : ℚ) * t⌉₊ ≤ b ∧ b ≤ ⌊(a : ℚ) / t⌋₊ := by
  have haq : (0 : ℚ) < a := by exact_mod_cast ha
  rw [tanimotoBound_eq_tversky, tverskyBound_ge_iff zero_le_one zero_le_one ht ht1 ha]
  have h1 : t * 1 * (a : ℚ) / (1 - t + t * 1) = a * t := by
    have : (1 : ℚ) - t + t * 1 = 1 := by ring
    rw [this]; ring
  have h2 : (a : ℚ) * (1 - t + t * 1) / (t * 1) = a / t := by
    have : (1 : ℚ) - t + t * 1 = 1 := by ring
    rw [this]; ring
  rw [h1, h2]
  have hpos : 0 < ⌈(a : ℚ) * t⌉₊ := Nat.ceil_pos.mpr (mul_pos haq ht)
  rw [max_eq_right hpos]
  simp

/-- Dice: the bins that reach `T` are exactly
`⌈a T / (2 - T)⌉ ≤ b ≤ ⌊a (2 - T) / T⌋`. -/
theorem diceBound_ge_iff (ht : 0 < t) (ht1 : t ≤ 1) (ha : 0 < a) :
    t ≤ diceBound a b ↔ ⌈(a : ℚ) * t / (2 - t)⌉₊ ≤ b ∧ b ≤ ⌊(a : ℚ) * (2 - t) / t⌋₊ := by
  have haq : (0 : ℚ) < a := by exact_mod_cast ha
  have h2t : (0 : ℚ) < 2 - t := by linarith
  rw [diceBound_eq_tversky, tverskyBound_ge_iff (by norm_num) (by norm_num) ht ht1 ha]
  have h1 : t * (1 / 2) * (a : ℚ) / (1 - t + t * (1 / 2)) = a * t / (2 - t) := by
    field_simp
    ring
  have h2 : (a : ℚ) * (1 - t + t * (1 / 2)) / (t * (1 / 2)) = a * (2 - t) / t := by
    field_simp
    ring
  rw [h1, h2]
  have hpos : 0 < ⌈(a : ℚ) * t / (2 - t)⌉₊ := Nat.ceil_pos.mpr (div_pos (mul_pos haq ht) h2t)
  rw [max_eq_right hpos]
  simp

end Zchem.Fpindex
