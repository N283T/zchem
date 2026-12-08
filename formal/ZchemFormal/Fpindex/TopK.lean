module

public import Mathlib

/-!
k-nearest searches: which candidates may be left unread without changing
the k best.

Hits are the elements of a linear order in which `x < y` reads "x is the
better hit" (`better` in `src/fpindex.zig`: higher score, then earlier
input line; lines are distinct, so the order is total). The k best of a set
are the elements with fewer than k better ones.

Zig: `TopK`, `Scanner.scan`, `searchParallel`, `Block.active`, `Block.scan`.
-/

@[expose] public section

namespace Zchem.Fpindex

variable {ι : Type*} [LinearOrder ι] {k : ℕ} {S S' T : Finset ι} {x y : ι}

/-- The elements of `S` that beat `x`. -/
def betterThan (S : Finset ι) (x : ι) : Finset ι := S.filter (· < x)

/-- The `k` best elements of `S`: what a search with `k` must return. -/
def topK (k : ℕ) (S : Finset ι) : Finset ι := S.filter (fun x => (betterThan S x).card < k)

theorem topK_subset : topK k S ⊆ S := Finset.filter_subset _ _

theorem betterThan_mono (h : S ⊆ T) : betterThan S x ⊆ betterThan T x :=
  Finset.filter_subset_filter _ h

theorem betterThan_trans (h : x < y) : betterThan S x ⊆ betterThan S y := by
  intro z hz
  have := Finset.mem_filter.mp hz
  exact Finset.mem_filter.mpr ⟨this.1, lt_trans this.2 h⟩

@[simp] theorem topK_empty : topK k (∅ : Finset ι) = ∅ := by simp [topK]

/-- A candidate beaten by `k` elements of `S` is beaten by `k` of the `k`
best of `S`: to reject it, the heap is all a search needs to look at. -/
theorem topK_dominates (y : ι) (hy : k ≤ (betterThan S y).card) :
    k ≤ (betterThan (topK k S) y).card := by
  by_contra hlt
  have hBT : betterThan (topK k S) y ⊆ betterThan S y := betterThan_mono topK_subset
  have hne : (betterThan S y \ betterThan (topK k S) y).Nonempty := by
    rw [← Finset.card_pos, Finset.card_sdiff_of_subset hBT]
    omega
  -- The best element that beats y but is not among the k best.
  have hm := Finset.min'_mem _ hne
  set m := (betterThan S y \ betterThan (topK k S) y).min' hne with hmdef
  have hmB : m ∈ betterThan S y := (Finset.mem_sdiff.mp hm).1
  have hmS : m ∈ S := (Finset.mem_filter.mp hmB).1
  have hmy : m < y := (Finset.mem_filter.mp hmB).2
  have hmT : m ∉ topK k S := fun h =>
    (Finset.mem_sdiff.mp hm).2 (Finset.mem_filter.mpr ⟨h, hmy⟩)
  have hk : k ≤ (betterThan S m).card := by
    by_contra h
    exact hmT (Finset.mem_filter.mpr ⟨hmS, not_le.mp h⟩)
  -- Everything that beats m is among the k best, by the choice of m.
  have hsub : betterThan S m ⊆ betterThan (topK k S) y := by
    intro z hz
    have hzS := (Finset.mem_filter.mp hz).1
    have hzm : z < m := (Finset.mem_filter.mp hz).2
    have hzB : z ∈ betterThan S y := Finset.mem_filter.mpr ⟨hzS, lt_trans hzm hmy⟩
    by_contra hnot
    have hz' : z ∈ betterThan S y \ betterThan (topK k S) y := Finset.mem_sdiff.mpr ⟨hzB, hnot⟩
    exact absurd (Finset.min'_le _ z hz') (not_le.mpr hzm)
  have := Finset.card_le_card hsub
  omega

/-- **Skipping is lossless.** If every element left out of `S'` is beaten
by `k` elements that were kept, the `k` best of `S'` are the `k` best of
`S`: same hits, and the same order, since the order is that of `ι`. -/
theorem topK_eq_of_dominated (hsub : S' ⊆ S)
    (h : ∀ x ∈ S, x ∉ S' → k ≤ (betterThan S' x).card) : topK k S = topK k S' := by
  ext x
  simp only [topK, Finset.mem_filter]
  constructor
  · rintro ⟨hxS, hlt⟩
    have hle := Finset.card_le_card (betterThan_mono (x := x) hsub)
    refine ⟨?_, by omega⟩
    by_contra hx
    have := h x hxS hx
    omega
  · rintro ⟨hxS', hlt⟩
    refine ⟨hsub hxS', ?_⟩
    have hsub' : betterThan S x ⊆ betterThan S' x := by
      intro z hz
      have hzS := (Finset.mem_filter.mp hz).1
      have hzx : z < x := (Finset.mem_filter.mp hz).2
      by_contra hnot
      have hzS' : z ∉ S' := fun hz' => hnot (Finset.mem_filter.mpr ⟨hz', hzx⟩)
      have h1 := h z hzS hzS'
      have h2 := Finset.card_le_card (betterThan_trans (S := S') hzx)
      omega
    have := Finset.card_le_card hsub'
    omega

/-- `TopK.offer`: the k best after one more candidate depend only on the
k best before it. -/
theorem topK_insert (x : ι) : topK k (insert x S) = topK k (insert x (topK k S)) := by
  apply topK_eq_of_dominated (Finset.insert_subset_insert x topK_subset)
  intro y hy hy'
  have hyx : y ≠ x := fun h => hy' (h ▸ Finset.mem_insert_self _ _)
  have hyS : y ∈ S := (Finset.mem_insert.mp hy).resolve_left hyx
  have hyT : y ∉ topK k S := fun h => hy' (Finset.mem_insert_of_mem h)
  have hk : k ≤ (betterThan S y).card := by
    by_contra h
    exact hyT (Finset.mem_filter.mpr ⟨hyS, not_le.mp h⟩)
  exact (topK_dominates y hk).trans
    (Finset.card_le_card (betterThan_mono (Finset.subset_insert _ _)))

/-- A candidate beaten by `k` members of the heap need not be offered
(nor read): the k best stay what they are. -/
theorem topK_skip (h : k ≤ (betterThan (topK k S) x).card) : topK k (insert x S) = topK k S := by
  apply topK_eq_of_dominated (Finset.subset_insert _ _)
  intro y hy hy'
  have hyx : y = x := (Finset.mem_insert.mp hy).resolve_right hy'
  subst hyx
  exact h.trans (Finset.card_le_card (betterThan_mono topK_subset))

/-- **The k-th score only rises**: a candidate the heap rejects now is
rejected by every later heap (`Block.scan` gives up on a side for good, and
`Scanner.scan` may skip segments in any order). -/
theorem dominated_mono (hsub : S ⊆ S') (h : k ≤ (betterThan (topK k S) x).card) :
    k ≤ (betterThan (topK k S') x).card := by
  apply topK_dominates
  have h1 := Finset.card_le_card (betterThan_mono (x := x) (topK_subset (k := k) (S := S)))
  have h2 := Finset.card_le_card (betterThan_mono (x := x) hsub)
  omega

/-- `searchParallel`: the k best of the union are the k best of the
workers' k best. -/
theorem topK_union (S T : Finset ι) : topK k (S ∪ T) = topK k (topK k S ∪ topK k T) := by
  apply topK_eq_of_dominated (Finset.union_subset_union topK_subset topK_subset)
  intro y hy hy'
  have hyS : y ∉ topK k S := fun h => hy' (Finset.mem_union_left _ h)
  have hyT : y ∉ topK k T := fun h => hy' (Finset.mem_union_right _ h)
  rcases Finset.mem_union.mp hy with h | h
  · have hk : k ≤ (betterThan S y).card := by
      by_contra hc
      exact hyS (Finset.mem_filter.mpr ⟨h, not_le.mp hc⟩)
    exact (topK_dominates y hk).trans
      (Finset.card_le_card (betterThan_mono Finset.subset_union_left))
  · have hk : k ≤ (betterThan T y).card := by
      by_contra hc
      exact hyT (Finset.mem_filter.mpr ⟨h, not_le.mp hc⟩)
    exact (topK_dominates y hk).trans
      (Finset.card_le_card (betterThan_mono Finset.subset_union_right))

/-! ## The scan as a whole -/

/-- One step of a k search: the candidate is either skipped (by a bin
bound, a stop rule, an early exit from the popcount loop: anything) or
offered to the heap. -/
def scanStep (k : ℕ) (skip : Finset ι → ι → Bool) (H : Finset ι) (x : ι) : Finset ι :=
  if skip H x then H else topK k (insert x H)

/-- **Invariant of every k search in the file.** Whatever rule decides to
skip a candidate, as long as it only skips candidates that `k` members of
the current heap beat, the heap after the scan holds exactly the k best of
all candidates, in whatever order they were visited. -/
theorem scan_correct (skip : Finset ι → ι → Bool)
    (hskip : ∀ H x, skip H x = true → k ≤ (betterThan H x).card) (l : List ι) :
    l.foldl (scanStep k skip) ∅ = topK k l.toFinset := by
  have key : ∀ (l : List ι) (S : Finset ι),
      l.foldl (scanStep k skip) (topK k S) = topK k (S ∪ l.toFinset) := by
    intro l
    induction l with
    | nil => intro S; simp
    | cons x l ih =>
      intro S
      have hstep : scanStep k skip (topK k S) x = topK k (insert x S) := by
        unfold scanStep
        split_ifs with hs
        · exact (topK_skip (hskip _ _ hs)).symm
        · exact (topK_insert x).symm
      rw [List.foldl_cons, hstep, ih (insert x S)]
      congr 1
      ext z
      simp only [Finset.mem_union, Finset.mem_insert, List.toFinset_cons]
      tauto
  have := key l ∅
  simpa using this

/-! ## From scores to the order

`score` is any function the order respects: a strictly higher score is a
better hit (ties are broken by the input line, which the bound knows
nothing about). -/

/-- **The skip rule of `Scanner.scan` and `Block.active`.** The heap is
full (`k` hits) and the candidate's score is at most `B`, a bound that is
strictly below the score of every hit in the heap (that is, below the
worst of them). Then `k` hits beat the candidate. With `B` equal to the
worst score the candidate must still be read: it may win the tie. -/
theorem skip_of_bound_lt_worst (score : ι → ℚ) (hscore : ∀ u v, score v < score u → u < v)
    {H : Finset ι} {B : ℚ} (hfull : H.card = k) (hB : ∀ h ∈ H, B < score h)
    (hx : score x ≤ B) : k ≤ (betterThan H x).card := by
  have : betterThan H x = H := by
    apply Finset.filter_true_of_mem
    intro h hh
    exact hscore h x (lt_of_le_of_lt hx (hB h hh))
  rw [this, hfull]

end Zchem.Fpindex
