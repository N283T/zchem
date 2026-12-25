module

public import ZchemFormal.Fpindex.Basic

/-!
The floating-point side of `Metric.score` and `Metric.bound`.

`fl` stands for rounding to a double.

* Tanimoto and Dice (requiring only `Monotone fl`, any rounding mode and
  precision): the *computed* score is monotone in `c`, so the computed
  bound dominates every computed score in the bin **exactly**. The integers
  `c`, `a + b - c`, `2 c`, `a + b` are below 2^53 and exact as doubles, so
  each score is one rounded division, `fl (p / q)`. `bound_slack` is not
  needed for these two measures, and no true hit can be skipped whatever
  `n_bits` is.

* Tversky, when the computed `1 - α - β` is `≤ 0` (α + β ≥ 1 up to
  rounding) and the computed denominator at `c = min(a, b)` is positive:
  again exact, for any weights (`tverskyFl_mono_of_nonpos`).

* Tversky, general case for `0 ≤ α, β ≤ 1` and `a, b ≤ 65536`
  (`Spec.max_bits`), under `RoundingModel fl u η` (monotone, `fl 0 = 0`,
  idempotent, and `|fl x - x| ≤ u |x| + η` on `|x| ≤ 2^20`, which IEEE 754
  binary64 round-to-nearest satisfies with `u = 2^-53` and `η = 2^-1075`):
  - `tverskyDenFl_pos`: for `1 ≤ c ≤ min(a, b)`, the computed denominator is
    strictly positive;
  - `tverskyFl_abs_sub_le`: the computed score differs from the exact
    Tversky score by at most `10 u + 200000 η` (`< 2e-15` in binary64), for
    all `0 ≤ c ≤ min(a, b)` (including `c = 0`, `a = 0`, `b = 0`, and
    `α = β = 0`);
  - `tverskyFl_mono_slack`, `tverskyFl_le_bound_slack`: for `c ≤ c' ≤ min(a, b)`,
    `tverskyFl c ≤ tverskyFl c' + 1e-9`, justifying both the bin-bound slack
    `bound_slack = 1e-9` and `neededCommon`'s bisection (`tverskyFl_skip_sound`,
    `tverskyFl_neededCommon_sound`).

Outside `0 ≤ α, β ≤ 1`, `Metric.bound` is *not* an upper bound (and
`fpindex.Metric.validate` / `bound` / `search` reject such weights):

* a negative weight (exact arithmetic): α = -1, β = 0, a = b = 4 gives
  score 3/2 for c = 3 and bound 1 for c = 4;
* weights around 1e16 and more (rounding): the computed denominator at
  `c = min(a, b)` cancels to 0 or below.
-/

@[expose] public section

namespace Zchem.Fpindex

variable (fl : ℚ → ℚ) {α β : ℚ} {a b c c' : ℕ}

/-- `Metric.score` for Tanimoto as computed: one rounded division of two
exact integers. -/
def tanimotoFl (a b c : ℕ) : ℚ :=
  if a + b = 0 then 0 else fl ((c : ℚ) / ((a : ℚ) + b - c))

/-- `Metric.score` for Dice as computed (`2 * x` and `y + z` are exact). -/
def diceFl (a b c : ℕ) : ℚ :=
  if 0 < a + b then fl (2 * (c : ℚ) / ((a : ℚ) + b)) else 0

/-- The computed `1 - alpha - beta`. -/
def gFl (α β : ℚ) : ℚ := fl (fl (1 - α) - β)

/-- The computed Tversky denominator, one rounding per operation, in the
order Zig evaluates `alpha * y + beta * z + (1 - alpha - beta) * x`. -/
def tverskyDenFl (α β : ℚ) (a b c : ℕ) : ℚ :=
  fl (fl (fl (α * a) + fl (β * b)) + fl (gFl fl α β * c))

/-- `Metric.score` for Tversky as computed. -/
def tverskyFl (α β : ℚ) (a b c : ℕ) : ℚ :=
  if a = 0 ∨ b = 0 then 0
  else if tverskyDenFl fl α β a b c = 0 then 1
  else fl ((c : ℚ) / tverskyDenFl fl α β a b c)

variable {fl}

/-- The computed Tanimoto score is monotone in `c`: no slack is needed. -/
theorem tanimotoFl_mono (hfl : Monotone fl) (hcc : c ≤ c') (hca : c' ≤ a) (hcb : c' ≤ b) :
    tanimotoFl fl a b c ≤ tanimotoFl fl a b c' := by
  have h := tanimoto_mono hcc hca hcb
  unfold tanimoto at h
  unfold tanimotoFl
  split_ifs with h0
  · exact le_rfl
  · simp only [h0, ↓reduceIte] at h
    exact hfl h

/-- No computed Tanimoto score in a bin exceeds the computed bound. -/
theorem tanimotoFl_le_bound (hfl : Monotone fl) (hca : c ≤ a) (hcb : c ≤ b) :
    tanimotoFl fl a b c ≤ tanimotoFl fl a b (min a b) :=
  tanimotoFl_mono hfl (le_min hca hcb) (min_le_left a b) (min_le_right a b)

theorem diceFl_mono (hfl : Monotone fl) (hcc : c ≤ c') (hca : c' ≤ a) (hcb : c' ≤ b) :
    diceFl fl a b c ≤ diceFl fl a b c' := by
  have h := dice_mono hcc hca hcb
  unfold dice at h
  unfold diceFl
  split_ifs with h0
  · simp only [h0, ↓reduceIte] at h
    exact hfl h
  · exact le_rfl

/-- No computed Dice score in a bin exceeds the computed bound. -/
theorem diceFl_le_bound (hfl : Monotone fl) (hca : c ≤ a) (hcb : c ≤ b) :
    diceFl fl a b c ≤ diceFl fl a b (min a b) :=
  diceFl_mono hfl (le_min hca hcb) (min_le_left a b) (min_le_right a b)

/-- With a computed `1 - α - β ≤ 0` the computed denominator falls as `c`
grows. -/
theorem tverskyDenFl_anti (hfl : Monotone fl) (hg : gFl fl α β ≤ 0) (hcc : c ≤ c') :
    tverskyDenFl fl α β a b c' ≤ tverskyDenFl fl α β a b c := by
  unfold tverskyDenFl
  apply hfl
  have hccq : (c : ℚ) ≤ c' := by exact_mod_cast hcc
  have : gFl fl α β * c' ≤ gFl fl α β * c := mul_le_mul_of_nonpos_left hccq hg
  have := hfl this
  linarith

/-- **Tversky, α + β ≥ 1**: if the computed `1 - α - β` is `≤ 0` and the
computed denominator at `c'` is positive, the computed score at any
`c ≤ c'` is at most the computed score at `c'`. With `c' = min(a, b)`:
the computed bound dominates every computed score, exactly. -/
theorem tverskyFl_mono_of_nonpos (hfl : Monotone fl) (hg : gFl fl α β ≤ 0) (hcc : c ≤ c')
    (hpos : 0 < tverskyDenFl fl α β a b c') :
    tverskyFl fl α β a b c ≤ tverskyFl fl α β a b c' := by
  have hden := tverskyDenFl_anti (a := a) (b := b) hfl hg hcc
  have hpos' : 0 < tverskyDenFl fl α β a b c := lt_of_lt_of_le hpos hden
  unfold tverskyFl
  by_cases h0 : a = 0 ∨ b = 0
  · simp [h0]
  · simp only [h0, hpos.ne', hpos'.ne', ↓reduceIte]
    apply hfl
    have hccq : (c : ℚ) ≤ c' := by exact_mod_cast hcc
    have hc0 : (0 : ℚ) ≤ c := by positivity
    calc (c : ℚ) / tverskyDenFl fl α β a b c
        ≤ (c' : ℚ) / tverskyDenFl fl α β a b c := by
          apply div_le_div_of_nonneg_right hccq hpos'.le
      _ ≤ (c' : ℚ) / tverskyDenFl fl α β a b c' := by
          apply div_le_div_of_nonneg_left (by positivity) hpos hden

/-! ## General Tversky rounding error (`0 ≤ α, β ≤ 1`, `a, b ≤ 65536`) -/

/-- Rounding model for IEEE 754 floating point on the bounded range
`|x| ≤ 2^20` (no overflow occurs in `tverskyFl` for `n_bits ≤ 65536`).
For binary64 round-to-nearest, `u = 2^-53` and `η = 2^-1075`. -/
structure RoundingModel (fl : ℚ → ℚ) (u η : ℚ) : Prop where
  mono : Monotone fl
  zero : fl 0 = 0
  idem : ∀ x, fl (fl x) = fl x
  err : ∀ x, |x| ≤ (2 : ℚ) ^ 20 → |fl x - x| ≤ u * |x| + η

section TverskyError

variable {u η : ℚ}

private lemma fl_nonneg (M : RoundingModel fl u η) {x : ℚ} (hx : 0 ≤ x) : 0 ≤ fl x := by
  rw [← M.zero]; exact M.mono hx

/-- Error of the computed `g = 1 - α - β`. -/
theorem gFl_abs_sub_le (M : RoundingModel fl u η)
    (hu0 : 0 ≤ u) (hu : u ≤ 1 / 2 ^ 53) (hη0 : 0 ≤ η) (hη : η ≤ 1 / 2 ^ 100)
    (hα0 : 0 ≤ α) (hα1 : α ≤ 1) (hβ0 : 0 ≤ β) (hβ1 : β ≤ 1) :
    |gFl fl α β - (1 - α - β)| ≤ (201 / 100 : ℚ) * u + 2 * η := by
  have h1α_abs : |1 - α| ≤ 1 := by
    rw [abs_le]; constructor <;> linarith
  have h1α_err : |fl (1 - α) - (1 - α)| ≤ u * |1 - α| + η :=
    M.err (1 - α) (by linarith [show (1 : ℚ) ≤ 2 ^ 20 by norm_num])
  have h1α_err' : |fl (1 - α) - (1 - α)| ≤ u + η := by
    nlinarith
  have hg1_nn : 0 ≤ fl (1 - α) := fl_nonneg M (by linarith)
  have hg1_le : fl (1 - α) ≤ 1 + u + η := by
    have := (abs_le.mp h1α_err').2; linarith
  have hdiff_abs : |fl (1 - α) - β| ≤ 1 + u + η := by
    rw [abs_le]; constructor <;> linarith
  have hdiff_bnd : |fl (1 - α) - β| ≤ (2 : ℚ) ^ 20 := by
    have : (1 : ℚ) + u + η ≤ 2 ^ 20 := by linarith [hu, hη]
    linarith
  have hg_err : |gFl fl α β - (fl (1 - α) - β)| ≤ u * |fl (1 - α) - β| + η :=
    M.err (fl (1 - α) - β) hdiff_bnd
  have htri : |gFl fl α β - (1 - α - β)|
      ≤ |gFl fl α β - (fl (1 - α) - β)| + |fl (1 - α) - (1 - α)| := by
    have : gFl fl α β - (1 - α - β) = (gFl fl α β - (fl (1 - α) - β)) + (fl (1 - α) - (1 - α)) := by
      ring
    rw [this]; exact abs_add_le _ _
  have huη : u + η ≤ 1 / 100 := by
    have : (1 : ℚ) / 2 ^ 53 + 1 / 2 ^ 100 ≤ 1 / 100 := by norm_num
    linarith
  nlinarith

/-- Error of the computed `K = α a + β b`. -/
theorem KFl_abs_sub_le (M : RoundingModel fl u η)
    (hu0 : 0 ≤ u) (hu : u ≤ 1 / 2 ^ 53) (hη0 : 0 ≤ η) (hη : η ≤ 1 / 2 ^ 100)
    (hα0 : 0 ≤ α) (hα1 : α ≤ 1) (hβ0 : 0 ≤ β) (hβ1 : β ≤ 1)
    (ha : a ≤ 65536) (hb : b ≤ 65536) :
    |fl (fl (α * a) + fl (β * b)) - (α * a + β * b)|
      ≤ (201 / 100 : ℚ) * u * (α * a + β * b) + 4 * η := by
  have haq : (a : ℚ) ≤ 65536 := by exact_mod_cast ha
  have hbq : (b : ℚ) ≤ 65536 := by exact_mod_cast hb
  have ha0 : (0 : ℚ) ≤ a := by positivity
  have hb0 : (0 : ℚ) ≤ b := by positivity
  have hαa_nn : 0 ≤ α * a := mul_nonneg hα0 ha0
  have hβb_nn : 0 ≤ β * b := mul_nonneg hβ0 hb0
  have hαa_le : α * a ≤ 65536 := by nlinarith
  have hβb_le : β * b ≤ 65536 := by nlinarith
  have he1 : |fl (α * a) - α * a| ≤ u * (α * a) + η := by
    have h := M.err (α * a) (by rw [abs_of_nonneg hαa_nn]; linarith [show (65536 : ℚ) ≤ 2 ^ 20 by norm_num])
    rwa [abs_of_nonneg hαa_nn] at h
  have he2 : |fl (β * b) - β * b| ≤ u * (β * b) + η := by
    have h := M.err (β * b) (by rw [abs_of_nonneg hβb_nn]; linarith [show (65536 : ℚ) ≤ 2 ^ 20 by norm_num])
    rwa [abs_of_nonneg hβb_nn] at h
  have hsum_nn : 0 ≤ fl (α * a) + fl (β * b) := add_nonneg (fl_nonneg M hαa_nn) (fl_nonneg M hβb_nn)
  have hsum_err : |(fl (α * a) + fl (β * b)) - (α * a + β * b)| ≤ u * (α * a + β * b) + 2 * η := by
    have : (fl (α * a) + fl (β * b)) - (α * a + β * b)
        = (fl (α * a) - α * a) + (fl (β * b) - β * b) := by ring
    rw [this]
    linarith [abs_add_le (fl (α * a) - α * a) (fl (β * b) - β * b)]
  have hsum_le : fl (α * a) + fl (β * b) ≤ (1 + u) * (α * a + β * b) + 2 * η := by
    have := (abs_le.mp hsum_err).2; linarith
  have hsum_bnd : |fl (α * a) + fl (β * b)| ≤ (2 : ℚ) ^ 20 := by
    rw [abs_of_nonneg hsum_nn]
    have hK : α * a + β * b ≤ 131072 := by linarith
    have hu1 : u ≤ 1 := by linarith [hu, show (1 : ℚ) / 2 ^ 53 ≤ 1 by norm_num]
    have hη1 : η ≤ 1 := by linarith [hη, show (1 : ℚ) / 2 ^ 100 ≤ 1 by norm_num]
    nlinarith [show (2 : ℚ) ^ 20 = 1048576 by norm_num]
  have he3 : |fl (fl (α * a) + fl (β * b)) - (fl (α * a) + fl (β * b))|
      ≤ u * (fl (α * a) + fl (β * b)) + η := by
    have h := M.err (fl (α * a) + fl (β * b)) hsum_bnd
    rwa [abs_of_nonneg hsum_nn] at h
  have htri : |fl (fl (α * a) + fl (β * b)) - (α * a + β * b)|
      ≤ |fl (fl (α * a) + fl (β * b)) - (fl (α * a) + fl (β * b))|
        + |(fl (α * a) + fl (β * b)) - (α * a + β * b)| := by
    have : fl (fl (α * a) + fl (β * b)) - (α * a + β * b)
        = (fl (fl (α * a) + fl (β * b)) - (fl (α * a) + fl (β * b)))
          + ((fl (α * a) + fl (β * b)) - (α * a + β * b)) := by ring
    rw [this]; exact abs_add_le _ _
  have hu_small : u ≤ 1 / 100 := by
    linarith [hu, show (1 : ℚ) / 2 ^ 53 ≤ 1 / 100 by norm_num]
  have hK_nn : 0 ≤ α * a + β * b := add_nonneg hαa_nn hβb_nn
  have huK_nn : 0 ≤ u * (α * a + β * b) := mul_nonneg hu0 hK_nn
  have hstep1 : u * (fl (α * a) + fl (β * b)) ≤ u * ((1 + u) * (α * a + β * b) + 2 * η) :=
    mul_le_mul_of_nonneg_left hsum_le hu0
  have hstep2 : u * (u * (α * a + β * b)) ≤ (1 / 100 : ℚ) * (u * (α * a + β * b)) :=
    mul_le_mul_of_nonneg_right hu_small huK_nn
  nlinarith

/-- Error of the computed Tversky denominator, relative to `d = tverskyDen`. -/
theorem tverskyDenFl_abs_sub_le (M : RoundingModel fl u η)
    (hu0 : 0 ≤ u) (hu : u ≤ 1 / 2 ^ 53) (hη0 : 0 ≤ η) (hη : η ≤ 1 / 2 ^ 100)
    (hα0 : 0 ≤ α) (hα1 : α ≤ 1) (hβ0 : 0 ≤ β) (hβ1 : β ≤ 1)
    (ha : a ≤ 65536) (hb : b ≤ 65536) (hc : 0 < c) (hca : c ≤ a) (hcb : c ≤ b) :
    |tverskyDenFl fl α β a b c - tverskyDen α β a b c|
      ≤ ((805 / 100 : ℚ) * u + 131079 * η) * tverskyDen α β a b c := by
  set d := tverskyDen α β a b c
  set K := α * (a : ℚ) + β * (b : ℚ)
  set g := (1 : ℚ) - α - β
  set K' := fl (fl (α * a) + fl (β * b))
  set g' := gFl fl α β
  set C' := fl (g' * c)
  have hd_ge_c : (c : ℚ) ≤ d := le_tverskyDen hα0 hβ0 hca hcb
  have hc1 : (1 : ℚ) ≤ c := by exact_mod_cast hc
  have hd1 : (1 : ℚ) ≤ d := le_trans hc1 hd_ge_c
  have hcq : (c : ℚ) ≤ 65536 := by exact_mod_cast le_trans hca ha
  have haq : (a : ℚ) ≤ 65536 := by exact_mod_cast ha
  have hbq : (b : ℚ) ≤ 65536 := by exact_mod_cast hb
  have hcaq : (c : ℚ) ≤ a := by exact_mod_cast hca
  have hcbq : (c : ℚ) ≤ b := by exact_mod_cast hcb
  -- `K ≤ 2 d` for all `α, β ∈ [0, 1]` and `c ≤ min a b`
  have hK_le_2d : K ≤ 2 * d := by
    have : 2 * d - K = α * ((a : ℚ) - c) + β * ((b : ℚ) - c) + (2 - α - β) * c := by
      simp only [d, K, tverskyDen]; ring
    have h1 : 0 ≤ α * ((a : ℚ) - c) := mul_nonneg hα0 (by linarith)
    have h2 : 0 ≤ β * ((b : ℚ) - c) := mul_nonneg hβ0 (by linarith)
    have h3 : 0 ≤ (2 - α - β) * (c : ℚ) := mul_nonneg (by linarith) (by linarith)
    linarith
  have hd_le : d ≤ 196608 := by
    have : d = α * ((a : ℚ) - c) + β * ((b : ℚ) - c) + c := by simp only [d, tverskyDen]; ring
    nlinarith
  have hg_err : |g' - g| ≤ (201 / 100 : ℚ) * u + 2 * η :=
    gFl_abs_sub_le M hu0 hu hη0 hη hα0 hα1 hβ0 hβ1
  have hg_abs : |g| ≤ 1 := by
    rw [abs_le]; constructor <;> linarith
  have hg'_abs : |g'| ≤ 1 + (201 / 100 : ℚ) * u + 2 * η := by
    have h := abs_add_le (g' - g) g
    have : g' = (g' - g) + g := by ring
    rw [this]; linarith
  have huη_small : (201 / 100 : ℚ) * u + 2 * η ≤ 1 / 100 := by
    have : (201 / 100 : ℚ) * (1 / 2 ^ 53) + 2 * (1 / 2 ^ 100) ≤ 1 / 100 := by norm_num
    linarith
  have hg'c_bnd : |g' * (c : ℚ)| ≤ (2 : ℚ) ^ 20 := by
    rw [abs_mul, abs_of_nonneg (by linarith : (0 : ℚ) ≤ c)]
    have : |g'| ≤ 2 := by linarith
    nlinarith [show (2 : ℚ) ^ 20 = 1048576 by norm_num]
  have hC'_err1 : |C' - g' * c| ≤ u * |g' * c| + η := M.err (g' * c) hg'c_bnd
  have hC'_err : |C' - g * c| ≤ (302 / 100 : ℚ) * u * c + (2 * c + 1) * η := by
    have htri : |C' - g * c| ≤ |C' - g' * c| + |g' * c - g * c| := by
      have : C' - g * c = (C' - g' * c) + (g' * c - g * c) := by ring
      rw [this]; exact abs_add_le _ _
    have hmul : |g' * c - g * c| = |g' - g| * c := by
      rw [← sub_mul, abs_mul, abs_of_nonneg (by linarith : (0 : ℚ) ≤ c)]
    have habsg'c : |g' * (c : ℚ)| = |g'| * c := by
      rw [abs_mul, abs_of_nonneg (by linarith : (0 : ℚ) ≤ c)]
    rw [habsg'c] at hC'_err1
    have hg'_101 : |g'| ≤ 101 / 100 := by linarith
    have huc_nn : 0 ≤ u * (c : ℚ) := mul_nonneg hu0 (by linarith)
    have hmul_g' : |g'| * (u * (c : ℚ)) ≤ (101 / 100 : ℚ) * (u * (c : ℚ)) :=
      mul_le_mul_of_nonneg_right hg'_101 huc_nn
    nlinarith
  have hK'_err : |K' - K| ≤ (201 / 100 : ℚ) * u * K + 4 * η :=
    KFl_abs_sub_le M hu0 hu hη0 hη hα0 hα1 hβ0 hβ1 ha hb
  have hsum_err : |(K' + C') - d| ≤ (704 / 100 : ℚ) * u * d + 131077 * η := by
    have htri : |(K' + C') - d| ≤ |K' - K| + |C' - g * c| := by
      have : (K' + C') - d = (K' - K) + (C' - g * c) := by
        simp only [d, K, g, tverskyDen]; ring
      rw [this]; exact abs_add_le _ _
    nlinarith
  have hsum_abs : |K' + C'| ≤ d + (704 / 100 : ℚ) * u * d + 131077 * η := by
    have h := abs_add_le ((K' + C') - d) d
    rw [abs_of_nonneg (by linarith : 0 ≤ d)] at h
    have : K' + C' = ((K' + C') - d) + d := by ring
    rw [this]
    linarith
  have hsum_bnd : |K' + C'| ≤ (2 : ℚ) ^ 20 := by
    have h1 : (704 / 100 : ℚ) * u ≤ 1 := by
      have : (704 / 100 : ℚ) * (1 / 2 ^ 53) ≤ 1 := by norm_num
      linarith
    have h2 : 131077 * η ≤ 1 := by
      have : (131077 : ℚ) * (1 / 2 ^ 100) ≤ 1 := by norm_num
      linarith
    nlinarith [show (2 : ℚ) ^ 20 = 1048576 by norm_num]
  have hd'_err1 : |tverskyDenFl fl α β a b c - (K' + C')| ≤ u * |K' + C'| + η :=
    M.err (K' + C') hsum_bnd
  have htri_final : |tverskyDenFl fl α β a b c - d|
      ≤ |tverskyDenFl fl α β a b c - (K' + C')| + |(K' + C') - d| := by
    have : tverskyDenFl fl α β a b c - d
        = (tverskyDenFl fl α β a b c - (K' + C')) + ((K' + C') - d) := by ring
    rw [this]; exact abs_add_le _ _
  have hu_tiny : (704 / 100 : ℚ) * u ≤ 1 / 100 := by
    have : (704 / 100 : ℚ) * (1 / 2 ^ 53) ≤ 1 / 100 := by norm_num
    linarith
  have hη_tiny : 131077 * u ≤ 1 := by
    have : (131077 : ℚ) * (1 / 2 ^ 53) ≤ 1 := by norm_num
    linarith
  have hstep1 : u * |K' + C'| ≤ u * (d + (704 / 100 : ℚ) * u * d + 131077 * η) :=
    mul_le_mul_of_nonneg_left hsum_abs hu0
  have hud_nn : 0 ≤ u * d := mul_nonneg hu0 (by linarith)
  have hstep2 : (704 / 100 : ℚ) * u * (u * d) ≤ (1 / 100 : ℚ) * (u * d) :=
    mul_le_mul_of_nonneg_right hu_tiny hud_nn
  have hstep3 : 131077 * η * u ≤ η := by nlinarith
  have hstep4 : 131079 * η ≤ 131079 * η * d := by nlinarith
  nlinarith

/-- For `1 ≤ c ≤ min(a, b)`, `0 ≤ α, β ≤ 1`, and `a, b ≤ 65536`, the
computed Tversky denominator is strictly positive. -/
theorem tverskyDenFl_pos (M : RoundingModel fl u η)
    (hu0 : 0 ≤ u) (hu : u ≤ 1 / 2 ^ 53) (hη0 : 0 ≤ η) (hη : η ≤ 1 / 2 ^ 100)
    (hα0 : 0 ≤ α) (hα1 : α ≤ 1) (hβ0 : 0 ≤ β) (hβ1 : β ≤ 1)
    (ha : a ≤ 65536) (hb : b ≤ 65536) (hc : 0 < c) (hca : c ≤ a) (hcb : c ≤ b) :
    0 < tverskyDenFl fl α β a b c := by
  have hd_pos := tverskyDen_pos hα0 hβ0 hc hca hcb
  have herr := tverskyDenFl_abs_sub_le M hu0 hu hη0 hη hα0 hα1 hβ0 hβ1 ha hb hc hca hcb
  have hε : (805 / 100 : ℚ) * u + 131079 * η ≤ 1 / 1000 := by
    have : (805 / 100 : ℚ) * (1 / 2 ^ 53) + 131079 * (1 / 2 ^ 100) ≤ 1 / 1000 := by norm_num
    linarith
  have := (abs_le.mp herr).1
  nlinarith

/-- **Tversky rounding error bound.** For valid weights `α, β ∈ [0, 1]`
representable as floats (`fl α = α`, `fl β = β`) and `a, b ≤ 65536`, every
computed Tversky score is within `10 u + 200000 η` (`< 2e-15` in binary64)
of the exact rational Tversky score. -/
theorem tverskyFl_abs_sub_le (M : RoundingModel fl u η)
    (hu0 : 0 ≤ u) (hu : u ≤ 1 / 2 ^ 53) (hη0 : 0 ≤ η) (hη : η ≤ 1 / 2 ^ 100)
    (hα0 : 0 ≤ α) (hα1 : α ≤ 1) (hβ0 : 0 ≤ β) (hβ1 : β ≤ 1)
    (hα_fl : fl α = α) (hβ_fl : fl β = β)
    (ha : a ≤ 65536) (hb : b ≤ 65536) (hca : c ≤ a) (hcb : c ≤ b) :
    |tverskyFl fl α β a b c - tversky α β a b c| ≤ 10 * u + 200000 * η := by
  by_cases h0 : a = 0 ∨ b = 0
  · simp only [tverskyFl, tversky, h0, ↓reduceIte, sub_self, abs_zero]
    linarith
  push Not at h0
  obtain ⟨ha0, hb0⟩ := h0
  rcases Nat.eq_zero_or_pos c with rfl | hc
  · -- `c = 0`, `a > 0`, `b > 0`: both formulas return 1 iff `α = β = 0`, else 0.
    by_cases hαβ : α = 0 ∧ β = 0
    · obtain ⟨rfl, rfl⟩ := hαβ
      have hd0 : tverskyDen 0 0 a b 0 = 0 := by simp [tverskyDen]
      have hdfl0 : tverskyDenFl fl 0 0 a b 0 = 0 := by
        simp [tverskyDenFl, M.zero]
      simp only [tverskyFl, tversky, ha0, hb0, or_self, ↓reduceIte, hd0, hdfl0, sub_self, abs_zero]
      linarith
    · have ha1 : (1 : ℚ) ≤ a := by exact_mod_cast Nat.pos_of_ne_zero ha0
      have hb1 : (1 : ℚ) ≤ b := by exact_mod_cast Nat.pos_of_ne_zero hb0
      have hd_pos : 0 < tverskyDen α β a b 0 := by
        unfold tverskyDen
        simp only [Nat.cast_zero, mul_zero, add_zero]
        rcases eq_or_lt_of_le hα0 with rfl | hαp
        · have hβp : 0 < β := lt_of_le_of_ne hβ0 (fun h => hαβ ⟨rfl, h.symm⟩)
          nlinarith
        · nlinarith
      have hK_pos : 0 < fl (fl (α * a) + fl (β * b)) := by
        have h1 : 0 ≤ fl (α * a) := fl_nonneg M (by positivity)
        have h2 : 0 ≤ fl (β * b) := fl_nonneg M (by positivity)
        rcases eq_or_lt_of_le hα0 with rfl | hαp
        · have hβp : 0 < β := lt_of_le_of_ne hβ0 (fun h => hαβ ⟨rfl, h.symm⟩)
          have hβle : β ≤ fl (β * b) := by
            calc β = fl β := hβ_fl.symm
              _ ≤ fl (β * b) := M.mono (by nlinarith)
          have hsum : fl (β * b) ≤ fl (fl (0 * (a : ℚ)) + fl (β * b)) := by
            calc fl (β * b) = fl (fl (β * b)) := (M.idem _).symm
              _ ≤ fl (fl (0 * (a : ℚ)) + fl (β * b)) := M.mono (by linarith [M.zero])
          linarith
        · have hαle : α ≤ fl (α * a) := by
            calc α = fl α := hα_fl.symm
              _ ≤ fl (α * a) := M.mono (by nlinarith)
          have hsum : fl (α * a) ≤ fl (fl (α * a) + fl (β * b)) := by
            calc fl (α * a) = fl (fl (α * a)) := (M.idem _).symm
              _ ≤ fl (fl (α * a) + fl (β * b)) := M.mono (by linarith)
          linarith
      have hdfl_pos : 0 < tverskyDenFl fl α β a b 0 := by
        unfold tverskyDenFl
        simp only [Nat.cast_zero, mul_zero, M.zero, add_zero, M.idem]
        exact hK_pos
      simp only [tverskyFl, tversky, ha0, hb0, or_self, ↓reduceIte, hd_pos.ne', hdfl_pos.ne',
        Nat.cast_zero, zero_div, M.zero, sub_self, abs_zero]
      linarith
  · -- `1 ≤ c ≤ min(a, b)`
    set d := tverskyDen α β a b c
    set d' := tverskyDenFl fl α β a b c
    set ε := (805 / 100 : ℚ) * u + 131079 * η
    have hd_pos : 0 < d := tverskyDen_pos hα0 hβ0 hc hca hcb
    have hd'_pos : 0 < d' := tverskyDenFl_pos M hu0 hu hη0 hη hα0 hα1 hβ0 hβ1 ha hb hc hca hcb
    have hd_err : |d' - d| ≤ ε * d :=
      tverskyDenFl_abs_sub_le M hu0 hu hη0 hη hα0 hα1 hβ0 hβ1 ha hb hc hca hcb
    have hε_le : ε ≤ 1 / 1000 := by
      dsimp only [ε]
      have : (805 / 100 : ℚ) * (1 / 2 ^ 53) + 131079 * (1 / 2 ^ 100) ≤ 1 / 1000 := by norm_num
      linarith
    have hd'_ge : (999 / 1000 : ℚ) * d ≤ d' := by
      have := (abs_le.mp hd_err).1; nlinarith
    have hc_le_d : (c : ℚ) ≤ d := le_tverskyDen hα0 hβ0 hca hcb
    have hc_nn : (0 : ℚ) ≤ c := by positivity
    have hq_nn : 0 ≤ (c : ℚ) / d' := div_nonneg hc_nn hd'_pos.le
    have hq_le : (c : ℚ) / d' ≤ 1000 / 999 := by
      rw [div_le_iff₀ hd'_pos]; nlinarith
    have hq_bnd : |(c : ℚ) / d'| ≤ (2 : ℚ) ^ 20 := by
      rw [abs_of_nonneg hq_nn]
      linarith [show (1000 / 999 : ℚ) ≤ 2 ^ 20 by norm_num]
    have hdiv_err : |fl ((c : ℚ) / d') - (c : ℚ) / d'| ≤ u * ((c : ℚ) / d') + η := by
      have h := M.err ((c : ℚ) / d') hq_bnd
      rwa [abs_of_nonneg hq_nn] at h
    have hfrac_err : |(c : ℚ) / d' - (c : ℚ) / d| ≤ (1000 / 999 : ℚ) * ε := by
      have heq : (c : ℚ) / d' - (c : ℚ) / d = ((c : ℚ) / d) * ((d - d') / d') := by
        field_simp [hd_pos.ne', hd'_pos.ne']
      rw [heq, abs_mul, abs_of_nonneg (div_nonneg hc_nn hd_pos.le),
        abs_div, abs_of_pos hd'_pos, abs_sub_comm]
      have hcd_le1 : (c : ℚ) / d ≤ 1 := (div_le_one hd_pos).mpr hc_le_d
      have hdd'_le : |d' - d| / d' ≤ (1000 / 999 : ℚ) * ε := by
        rw [div_le_iff₀ hd'_pos]
        have hε0 : 0 ≤ ε := by positivity
        nlinarith
      have hdd'_nn : 0 ≤ |d' - d| / d' := div_nonneg (abs_nonneg _) hd'_pos.le
      nlinarith
    have htfl : tverskyFl fl α β a b c = fl ((c : ℚ) / d') := by
      simp [tverskyFl, ha0, hb0, hd'_pos.ne', d']
    have htex : tversky α β a b c = (c : ℚ) / d :=
      tversky_eq_div hα0 hβ0 hc hca hcb
    rw [htfl, htex]
    have htri : |fl ((c : ℚ) / d') - (c : ℚ) / d|
        ≤ |fl ((c : ℚ) / d') - (c : ℚ) / d'| + |(c : ℚ) / d' - (c : ℚ) / d| := by
      have : fl ((c : ℚ) / d') - (c : ℚ) / d
          = (fl ((c : ℚ) / d') - (c : ℚ) / d') + ((c : ℚ) / d' - (c : ℚ) / d) := by ring
      rw [this]; exact abs_add_le _ _
    dsimp only [ε] at hfrac_err
    have h1 : (1000 / 999 : ℚ) * (805 / 100) + 1000 / 999 ≤ 10 := by norm_num
    have h2 : (1000 / 999 : ℚ) * 131079 + 1 ≤ 200000 := by norm_num
    nlinarith

/-- Binary64 error is well below `bound_slack / 2` (`1e-9 / 2`). -/
theorem tverskyFl_abs_sub_lt_half_slack (M : RoundingModel fl u η)
    (hu0 : 0 ≤ u) (hu : u ≤ 1 / 2 ^ 53) (hη0 : 0 ≤ η) (hη : η ≤ 1 / 2 ^ 100)
    (hα0 : 0 ≤ α) (hα1 : α ≤ 1) (hβ0 : 0 ≤ β) (hβ1 : β ≤ 1)
    (hα_fl : fl α = α) (hβ_fl : fl β = β)
    (ha : a ≤ 65536) (hb : b ≤ 65536) (hca : c ≤ a) (hcb : c ≤ b) :
    |tverskyFl fl α β a b c - tversky α β a b c| < (1 : ℚ) / (2 * 10 ^ 9) := by
  have h := tverskyFl_abs_sub_le M hu0 hu hη0 hη hα0 hα1 hβ0 hβ1 hα_fl hβ_fl ha hb hca hcb
  have hnum : (10 : ℚ) * (1 / 2 ^ 53) + 200000 * (1 / 2 ^ 100) < 1 / (2 * 10 ^ 9) := by norm_num
  linarith

/-- **Monotonicity with slack (`bound_slack = 1e-9`).** For valid Tversky
weights in `[0, 1]` and `a, b ≤ 65536`, increasing `c` can decrease the
computed score by less than `1e-9`. -/
theorem tverskyFl_mono_slack (M : RoundingModel fl u η)
    (hu0 : 0 ≤ u) (hu : u ≤ 1 / 2 ^ 53) (hη0 : 0 ≤ η) (hη : η ≤ 1 / 2 ^ 100)
    (hα0 : 0 ≤ α) (hα1 : α ≤ 1) (hβ0 : 0 ≤ β) (hβ1 : β ≤ 1)
    (hα_fl : fl α = α) (hβ_fl : fl β = β)
    (ha : a ≤ 65536) (hb : b ≤ 65536) (hcc : c ≤ c') (hca : c' ≤ a) (hcb : c' ≤ b) :
    tverskyFl fl α β a b c ≤ tverskyFl fl α β a b c' + (1 : ℚ) / 10 ^ 9 := by
  have he1 := tverskyFl_abs_sub_lt_half_slack M hu0 hu hη0 hη hα0 hα1 hβ0 hβ1 hα_fl hβ_fl
    ha hb (hcc.trans hca) (hcc.trans hcb)
  have he2 := tverskyFl_abs_sub_lt_half_slack M hu0 hu hη0 hη hα0 hα1 hβ0 hβ1 hα_fl hβ_fl
    ha hb hca hcb
  have hmono := tversky_mono hα0 hβ0 hcc hca hcb
  have h1 := (abs_lt.mp he1).2
  have h2 := (abs_lt.mp he2).1
  linarith

/-- **Popcount bound with slack (`Metric.bound` + `bound_slack`).** No
computed Tversky score in a bin exceeds the computed bound plus `1e-9`. -/
theorem tverskyFl_le_bound_slack (M : RoundingModel fl u η)
    (hu0 : 0 ≤ u) (hu : u ≤ 1 / 2 ^ 53) (hη0 : 0 ≤ η) (hη : η ≤ 1 / 2 ^ 100)
    (hα0 : 0 ≤ α) (hα1 : α ≤ 1) (hβ0 : 0 ≤ β) (hβ1 : β ≤ 1)
    (hα_fl : fl α = α) (hβ_fl : fl β = β)
    (ha : a ≤ 65536) (hb : b ≤ 65536) (hca : c ≤ a) (hcb : c ≤ b) :
    tverskyFl fl α β a b c ≤ tverskyFl fl α β a b (min a b) + (1 : ℚ) / 10 ^ 9 :=
  tverskyFl_mono_slack M hu0 hu hη0 hη hα0 hα1 hβ0 hβ1 hα_fl hβ_fl ha hb
    (le_min hca hcb) (min_le_left a b) (min_le_right a b)

/-- **Bin skipping is sound in floating point (`candidateBins`, `Block.active`).**
If `bound + 1e-9 < T`, no target of popcount `b` has computed score `≥ T`. -/
theorem tverskyFl_skip_sound (M : RoundingModel fl u η)
    (hu0 : 0 ≤ u) (hu : u ≤ 1 / 2 ^ 53) (hη0 : 0 ≤ η) (hη : η ≤ 1 / 2 ^ 100)
    (hα0 : 0 ≤ α) (hα1 : α ≤ 1) (hβ0 : 0 ≤ β) (hβ1 : β ≤ 1)
    (hα_fl : fl α = α) (hβ_fl : fl β = β)
    (ha : a ≤ 65536) (hb : b ≤ 65536) (hca : c ≤ a) (hcb : c ≤ b) {T : ℚ}
    (hskip : tverskyFl fl α β a b (min a b) + (1 : ℚ) / 10 ^ 9 < T) :
    tverskyFl fl α β a b c < T :=
  lt_of_le_of_lt
    (tverskyFl_le_bound_slack M hu0 hu hη0 hη hα0 hα1 hβ0 hβ1 hα_fl hβ_fl ha hb hca hcb)
    hskip

/-- **Bisection in `neededCommon` is sound in floating point.** If `m` common
bits fail the test with slack (`score(m) + 1e-9 < T`), then every `c ≤ m`
has computed score `< T`. -/
theorem tverskyFl_neededCommon_sound (M : RoundingModel fl u η)
    (hu0 : 0 ≤ u) (hu : u ≤ 1 / 2 ^ 53) (hη0 : 0 ≤ η) (hη : η ≤ 1 / 2 ^ 100)
    (hα0 : 0 ≤ α) (hα1 : α ≤ 1) (hβ0 : 0 ≤ β) (hβ1 : β ≤ 1)
    (hα_fl : fl α = α) (hβ_fl : fl β = β)
    (ha : a ≤ 65536) (hb : b ≤ 65536) {m : ℕ} (hcm : c ≤ m) (hma : m ≤ a) (hmb : m ≤ b) {T : ℚ}
    (hfail : tverskyFl fl α β a b m + (1 : ℚ) / 10 ^ 9 < T) :
    tverskyFl fl α β a b c < T :=
  lt_of_le_of_lt
    (tverskyFl_mono_slack M hu0 hu hη0 hη hα0 hα1 hβ0 hβ1 hα_fl hβ_fl ha hb hcm hma hmb)
    hfail

end TverskyError

end Zchem.Fpindex
