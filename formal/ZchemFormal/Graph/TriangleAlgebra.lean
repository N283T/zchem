import Mathlib

/-!
# Triangle smoothing: one pivot step on symmetric bound functions

The order-theoretic core of `triangleSmooth` (`src/embed.zig`), free of the
matrix layout and of the loop order: `U` and `L` are the upper and lower
bounds as symmetric functions of two indices, and `PivotSpec k U L U' L'`
says what one pivot `k` does to them. `TriangleSmooth.lean` proves that the
loops of the Zig code realize this relation.

`Good S U L` is the invariant of the outer loop after the pivots in `S`.
-/

namespace ZchemFormal.Graph.Triangle

variable {ι : Type*} {α : Type*} [Field α] [LinearOrder α] [IsStrictOrderedRing α]

/-- What pivot `k` does when no tolerance is in play and the pass does not
stop: pairs with `k` keep their bounds, every other pair gets the smaller
upper bound through `k`, the larger lower bound through `k`, and passes the
check `lower ≤ upper`. -/
structure PivotSpec (k : ι) (U L U' L' : ι → ι → α) : Prop where
  keepU : ∀ i, i ≠ k → U' i k = U i k
  keepL : ∀ i, i ≠ k → L' i k = L i k
  newU : ∀ i j, i ≠ j → i ≠ k → j ≠ k → U' i j = min (U i j) (U i k + U k j)
  newL : ∀ i j, i ≠ j → i ≠ k → j ≠ k →
    L' i j = max (L i j) (max (L i k - U k j) (L j k - U i k))
  chk : ∀ i j, i ≠ j → i ≠ k → j ≠ k → L' i j ≤ U' i j

/-- The invariant after the pivots in `S`: symmetric, non-negative,
consistent bounds, closed under the triangle inequality (upper bounds) and
the inverse triangle inequality (lower bounds) through every pivot of `S`. -/
structure Good (S : Set ι) (U L : ι → ι → α) : Prop where
  symU : ∀ i j, U i j = U j i
  symL : ∀ i j, L i j = L j i
  nonnegU : ∀ i j, i ≠ j → 0 ≤ U i j
  nonnegL : ∀ i j, i ≠ j → 0 ≤ L i j
  cons : ∀ i j, i ≠ j → L i j ≤ U i j
  triU : ∀ m ∈ S, ∀ i j, i ≠ j → i ≠ m → j ≠ m → U i j ≤ U i m + U m j
  triL : ∀ m ∈ S, ∀ i j, i ≠ j → i ≠ m → j ≠ m → L i m - U m j ≤ L i j

theorem Good.step {S : Set ι} {k : ι} {U L U' L' : ι → ι → α}
    (g : Good S U L) (p : PivotSpec k U L U' L')
    (symU' : ∀ i j, U' i j = U' j i) (symL' : ∀ i j, L' i j = L' j i) :
    Good (insert k S) U' L' := by
  have keepU' : ∀ i, i ≠ k → U' k i = U i k := fun i h => by rw [symU', p.keepU i h]
  have keepL' : ∀ i, i ≠ k → L' k i = L i k := fun i h => by rw [symL', p.keepL i h]
  have nnU' : ∀ i j, i ≠ j → 0 ≤ U' i j := by
    intro i j hij
    by_cases hi : i = k
    · subst hi; rw [keepU' j (Ne.symm hij)]; exact g.nonnegU _ _ (Ne.symm hij)
    by_cases hj : j = k
    · subst hj; rw [p.keepU i hi]; exact g.nonnegU _ _ hij
    rw [p.newU i j hij hi hj]
    have h1 := g.nonnegU i j hij
    have h2 := g.nonnegU i k hi
    have h3 := g.nonnegU k j (Ne.symm hj)
    exact le_min h1 (by linarith)
  have nnL' : ∀ i j, i ≠ j → 0 ≤ L' i j := by
    intro i j hij
    by_cases hi : i = k
    · subst hi; rw [keepL' j (Ne.symm hij)]; exact g.nonnegL _ _ (Ne.symm hij)
    by_cases hj : j = k
    · subst hj; rw [p.keepL i hi]; exact g.nonnegL _ _ hij
    rw [p.newL i j hij hi hj]
    exact le_max_of_le_left (g.nonnegL i j hij)
  have cons' : ∀ i j, i ≠ j → L' i j ≤ U' i j := by
    intro i j hij
    by_cases hi : i = k
    · subst hi
      rw [keepL' j (Ne.symm hij), keepU' j (Ne.symm hij)]
      exact g.cons _ _ (Ne.symm hij)
    by_cases hj : j = k
    · subst hj; rw [p.keepL i hi, p.keepU i hi]; exact g.cons _ _ hij
    exact p.chk i j hij hi hj
  refine ⟨symU', symL', nnU', nnL', cons', ?_, ?_⟩
  · -- triangle inequality of the upper bounds through `m`
    intro m hm i j hij him hjm
    rcases hm with rfl | hm
    · rw [p.newU i j hij him hjm, p.keepU i him, keepU' j hjm, g.symU j m]
      exact min_le_right _ _
    by_cases hmk : m = k
    · subst hmk
      rw [p.newU i j hij him hjm, p.keepU i him, keepU' j hjm, g.symU j m]
      exact min_le_right _ _
    by_cases hi : i = k
    · subst hi
      rw [keepU' j (Ne.symm hij), keepU' m hmk, p.newU m j (Ne.symm hjm) hmk (Ne.symm hij)]
      have h1 := g.triU m hm i j hij him hjm
      have h2 := g.nonnegU m i hmk
      have s1 := g.symU j i
      have s2 := g.symU m i
      simp only [min_def]
      split_ifs <;> linarith
    by_cases hj : j = k
    · subst hj
      rw [p.keepU i hi, p.keepU m hmk, p.newU i m him hi hmk]
      have h1 := g.triU m hm i j hij him hjm
      have h2 := g.nonnegU m j hmk
      have s1 := g.symU j m
      simp only [min_def]
      split_ifs <;> linarith
    rw [p.newU i j hij hi hj, p.newU i m him hi hmk, p.newU m j (Ne.symm hjm) hmk hj]
    have h1 := g.triU m hm i j hij him hjm
    have h2 := g.triU m hm k j (Ne.symm hj) (Ne.symm hmk) hjm
    have h3 := g.triU m hm i k hi him (Ne.symm hmk)
    have h4 := g.nonnegU k m (Ne.symm hmk)
    have s1 := g.symU m k
    simp only [min_def]
    split_ifs <;> linarith
  · -- inverse triangle inequality of the lower bounds through `m`
    intro m hm i j hij him hjm
    have viaK : ∀ i j, i ≠ j → i ≠ k → j ≠ k → L' i k - U' k j ≤ L' i j := by
      intro i j hij hi hj
      rw [p.newL i j hij hi hj, p.keepL i hi, keepU' j hj, g.symU j k]
      exact le_trans (le_max_left _ _) (le_max_right _ _)
    rcases hm with rfl | hm
    · exact viaK i j hij him hjm
    by_cases hmk : m = k
    · subst hmk; exact viaK i j hij him hjm
    by_cases hi : i = k
    · subst hi
      rw [keepL' j (Ne.symm hij), keepL' m hmk, p.newU m j (Ne.symm hjm) hmk (Ne.symm hij)]
      have h1 := g.triL m hm i j hij him hjm
      have h2 := g.cons m i hmk
      have h3 := g.nonnegL j i (Ne.symm hij)
      have h4 := g.nonnegU i j hij
      have s1 := g.symL i m
      have s2 := g.symL i j
      have s3 := g.symU m i
      simp only [min_def]
      split_ifs <;> linarith
    by_cases hj : j = k
    · subst hj
      rw [p.keepL i hi, p.keepU m hmk, p.newL i m him hi hmk]
      have h1 := g.triL m hm i j hij him hjm
      have h2 := g.cons m j hmk
      have h3 := g.nonnegU m j hmk
      have h4 := g.nonnegU i j hij
      have h5 := g.nonnegL i j hij
      have s1 := g.symU j m
      refine sub_le_iff_le_add.mpr (max_le (by linarith) (max_le (by linarith) (by linarith)))
    rw [p.newL i j hij hi hj, p.newL i m him hi hmk, p.newU m j (Ne.symm hjm) hmk hj]
    have h1 := g.triL m hm i j hij him hjm
    have h2 := g.triL m hm i k hi him (Ne.symm hmk)
    have h3 := g.triU m hm k j (Ne.symm hj) (Ne.symm hmk) hjm
    have h4 := g.nonnegU k m (Ne.symm hmk)
    have h5 := g.triL m hm k j (Ne.symm hj) (Ne.symm hmk) hjm
    have h6 := g.cons m k hmk
    have h7 := g.nonnegL i j hij
    have h8 := g.nonnegU i k hi
    have h9 := g.nonnegU k j (Ne.symm hj)
    have s1 := g.symU m k
    have s2 := g.symL k j
    have s3 := g.symL k m
    have a1 := le_max_left (L i j) (max (L i k - U k j) (L j k - U i k))
    have a2 : L i k - U k j ≤ max (L i j) (max (L i k - U k j) (L j k - U i k)) :=
      le_trans (le_max_left _ _) (le_max_right _ _)
    have a3 : L j k - U i k ≤ max (L i j) (max (L i k - U k j) (L j k - U i k)) :=
      le_trans (le_max_right _ _) (le_max_right _ _)
    generalize max (L i j) (max (L i k - U k j) (L j k - U i k)) = X at *
    refine sub_le_iff_le_add.mpr (max_le ?_ (max_le ?_ ?_)) <;>
      simp only [min_def] <;> split_ifs <;> linarith

/-- A pair of bound functions that needs no smoothing: symmetric, the upper
bounds satisfy the triangle inequality and the lower bounds its inverse. -/
structure Closed (W M : ι → ι → α) : Prop where
  symW : ∀ i j, W i j = W j i
  symM : ∀ i j, M i j = M j i
  triW : ∀ m i j, i ≠ j → i ≠ m → j ≠ m → W i j ≤ W i m + W m j
  triM : ∀ m i j, i ≠ j → i ≠ m → j ≠ m → M i m - W m j ≤ M i j

/-- `W ≤ U` and `L ≤ M` off the diagonal. -/
def Within (W M U L : ι → ι → α) : Prop :=
  ∀ i j, i ≠ j → W i j ≤ U i j ∧ L i j ≤ M i j

/-- A pivot step keeps every closed pair that lies within the bounds
within them: nothing that is consistent with the triangle inequalities is
cut off. -/
theorem Within.step {k : ι} {U L U' L' W M : ι → ι → α}
    (symU : ∀ i j, U i j = U j i) (symU' : ∀ i j, U' i j = U' j i)
    (symL' : ∀ i j, L' i j = L' j i)
    (p : PivotSpec k U L U' L') (c : Closed W M) (w : Within W M U L) :
    Within W M U' L' := by
  intro i j hij
  by_cases hi : i = k
  · subst hi
    rw [symU', symL', p.keepU j (Ne.symm hij), p.keepL j (Ne.symm hij), c.symW, c.symM]
    exact w j i (Ne.symm hij)
  by_cases hj : j = k
  · subst hj; rw [p.keepU i hi, p.keepL i hi]; exact w i j hij
  rw [p.newU i j hij hi hj, p.newL i j hij hi hj]
  have h1 := w i j hij
  have h2 := w i k hi
  have h3 := w k j (Ne.symm hj)
  have h4 := w j k hj
  have h5 := c.triW k i j hij hi hj
  have h6 := c.triM k i j hij hi hj
  have h7 := c.triM k j i (Ne.symm hij) hj hi
  have h8 := c.symM j i
  have h9 := c.symW k i
  have h10 := symU k j
  constructor
  · exact le_min h1.1 (by linarith)
  · exact max_le h1.2 (max_le (by linarith) (by linarith))

omit [IsStrictOrderedRing α] in
/-- Bounds only get tighter. -/
theorem PivotSpec.mono {k : ι} {U L U' L' : ι → ι → α}
    (symU' : ∀ i j, U' i j = U' j i) (symL' : ∀ i j, L' i j = L' j i)
    (symU : ∀ i j, U i j = U j i) (symL : ∀ i j, L i j = L j i)
    (p : PivotSpec k U L U' L') : Within U' L' U L := by
  intro i j hij
  by_cases hi : i = k
  · subst hi
    rw [symU', symL', p.keepU j (Ne.symm hij), p.keepL j (Ne.symm hij), symU, symL]
    exact ⟨le_refl _, le_refl _⟩
  by_cases hj : j = k
  · subst hj; rw [p.keepU i hi, p.keepL i hi]; exact ⟨le_refl _, le_refl _⟩
  rw [p.newU i j hij hi hj, p.newL i j hij hi hj]
  exact ⟨min_le_left _ _, le_max_left _ _⟩

end ZchemFormal.Graph.Triangle
