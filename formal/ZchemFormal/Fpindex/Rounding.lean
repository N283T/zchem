module

public import ZchemFormal.Fpindex.Basic

/-!
The floating-point side of `Metric.score` and `Metric.bound`.

`fl` stands for rounding to a double. All this file assumes about it is
that it is monotone (`x ≤ y → fl x ≤ fl y`), which round-to-nearest is;
nothing else about IEEE 754 is used, so the results hold for every
rounding mode and precision.

What is proved here (in Lean):

* Tanimoto and Dice: the *computed* score is monotone in `c`, so the
  computed bound dominates every computed score in the bin **exactly**.
  The integers `c`, `a + b - c`, `2 c`, `a + b` are below 2^53 and exact
  as doubles, so each score is one rounded division, `fl (p / q)`.
  `bound_slack` is not needed for these two measures, and no true hit can
  be skipped whatever `n_bits` is.

* Tversky, when the computed `1 - α - β` is `≤ 0` (α + β ≥ 1 up to
  rounding) and the computed denominator at `c = min(a, b)` is positive:
  again exact, for any weights.

What is proved on paper (below), for the weights the command line accepts
(`0 ≤ α, β ≤ 1`) and `n_bits ≤ 65536` (`Spec.max_bits`), with
`u = 2^-53`:

* The positivity premise holds. Write `K = α a + β b`, `g = 1 - α - β`,
  `d = K + g c` (exact) and hats for the computed values. Then
  `|ĝ - g| ≤ 2.01 u`, `|K̂ - K| ≤ 2.01 u K`, `|fl(ĝ c) - g c| ≤ 3.1 u c`.
  For `1 ≤ c ≤ min(a, b)`, `d = α (a - c) + β (b - c) + c ≥ c ≥ 1`
  (`le_tverskyDen`), while `K ≤ 2^17` and `c ≤ 2^16`, so the sum before
  the last rounding is at least `1 - 2^-33 > 0` and rounds to a positive
  number.

* When `ĝ > 0` every term of the denominator is nonnegative, so nothing
  cancels: `d̂ = d (1 + θ)` with `|θ| ≤ 5.1 u` (three roundings, plus the
  error of `ĝ`, which is at most `2.01 u c ≤ 2.01 u d`). When `ĝ ≤ 0`,
  `K ≤ 2 d` and `c ≤ d` give `|θ| ≤ 7.2 u`. Either way the computed
  score is within `8.3 u < 1e-15` of the exact one, which is at most 1
  (`tversky_le_one`). Hence

    computed score ≤ exact score + 1e-15 ≤ exact bound + 1e-15
                   ≤ computed bound + 2e-15 < computed bound + 1e-9,

  so a bin (or, in `Block.scan`, a whole side) dropped with
  `bound + bound_slack < T` holds no computed score `≥ T`: the slack is
  about 500,000 times what rounding can do, and no true hit is skipped.

Outside that range `Metric.bound` is *not* an upper bound, in two ways the
command line rules out (it checks `0 ≤ α, β ≤ 1`):

* a negative weight (exact arithmetic): α = -1, β = 0, a = b = 4 gives
  score 3/2 for c = 3 and bound 1 for c = 4;
* weights around 1e16 and more (rounding): the computed denominator at
  `c = min(a, b)` cancels to 0 or below. A Zig unit test in
  `src/fpindex.zig` reproduces one.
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

end Zchem.Fpindex
