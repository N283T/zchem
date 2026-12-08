import ZchemFormal.Graph.Matching

/-!
# Berge's lemma and "every root once"

* `berge`: a matching smaller than some other matching has an augmenting
  path;
* `maximum_iff_no_augPath`: a matching is of maximum size exactly when it
  has no augmenting path;
* `maximum_of_tried_once`: the loop `for (roots) |v| _ = matcher.augment(v)`
  of `kekulize` (first phase, failures ignored) ends with a maximum
  matching, provided each search is complete.

The proof of `berge` avoids counting the components of a symmetric
difference: while the larger matching `N` misses a vertex that `M` covers,
`N` is changed to contain the `M`-edge at that vertex, which keeps its size
and brings it closer to `M`; once `N` covers everything `M` covers,
`exists_augPath_of_cover` gives the path.
-/

namespace ZchemFormal.Graph

set_option linter.unusedSectionVars false
-- The theorems are about finite graphs with decidable equality of
-- vertices, as in the code, also where only a proof needs them.
set_option linter.unusedDecidableInType false
set_option linter.unusedFintypeInType false

variable {V : Type*} [DecidableEq V] [Fintype V] {G : SimpleGraph V}

/-- The number of covered vertices: twice the number of edges. -/
def Matching.size (M : Matching G) : ℕ :=
  (Finset.univ.filter fun v => M.mate v ≠ none).card

/-- The vertices where `M` has an edge that `N` does not have. -/
def Matching.missing (M N : Matching G) : Finset V :=
  Finset.univ.filter fun v => M.mate v ≠ none ∧ N.mate v ≠ M.mate v

/-- **Berge's lemma.** If some matching covers more vertices than `M`,
there is an `M`-augmenting path. -/
theorem berge (M : Matching G) :
    ∀ (d : ℕ) (N : Matching G), (M.missing N).card = d → M.size < N.size →
      ∃ u p, IsAugPath M u p := by
  intro d
  induction d using Nat.strong_induction_on with
  | _ d ih =>
    intro N hd hlt
    by_cases hall : ∀ v, M.mate v ≠ none → N.mate v ≠ none
    · -- `N` covers everything `M` covers, and something more
      have : ∃ u, N.mate u ≠ none ∧ M.mate u = none := by
        by_contra hcon
        push Not at hcon
        refine absurd hlt (not_lt.mpr (Finset.card_le_card ?_))
        intro v hv
        simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hv ⊢
        exact hcon v hv
      obtain ⟨u, hNu, hMu⟩ := this
      obtain ⟨p, hp⟩ := exists_augPath_of_cover M N hMu hNu hall
      exact ⟨u, p, hp⟩
    · push Not at hall
      obtain ⟨w, hMw, hNw⟩ := hall
      obtain ⟨w', hw'⟩ := Option.ne_none_iff_exists'.mp hMw
      have hww' : G.Adj w w' := M.adj hw'
      have u1 : (N.unmatch w').mate w = none := by
        rw [Matching.unmatch_mate]; split_ifs
        · rfl
        · exact hNw
      have u2 : (N.unmatch w').mate w' = none := by
        rw [Matching.unmatch_mate, ifPos (Or.inl rfl)]
      -- `N` with the `M`-edge `w w'` in place of its edge at `w'`
      let N' := (N.unmatch w').link w w' u1 u2 hww'
      have hN'w : N'.mate w = some w' := by
        change (if w = w then some w' else _) = _
        rw [ifPos rfl]
      have hN'w' : N'.mate w' = some w := by
        change (if w' = w then some w' else if w' = w' then some w else _) = _
        rw [ifNeg hww'.ne', ifPos rfl]
      have hN'other : ∀ v, v ≠ w → v ≠ w' → N.mate v ≠ some w' → N'.mate v = N.mate v := by
        intro v h1 h2 h3
        change (if v = w then some w' else if v = w' then some w else (N.unmatch w').mate v) = _
        rw [ifNeg h1, ifNeg h2, Matching.unmatch_mate, ifNeg]
        rintro (e | e)
        · exact h2 e
        · exact h3 e
      have hsize : N.size ≤ N'.size := by
        unfold Matching.size
        refine Finset.card_le_card_of_injOn (fun v => if N.mate v = some w' then w else v) ?_ ?_
        · intro v hv
          simp only [Finset.coe_filter, Finset.mem_univ, true_and, Set.mem_ofPred_eq] at hv ⊢
          by_cases c : N.mate v = some w'
          · rw [ifPos c, hN'w]; simp
          · rw [ifNeg c]
            by_cases c2 : v = w'
            · rw [c2, hN'w']; simp
            · have c3 : v ≠ w := fun e => hv (e ▸ hNw)
              rw [hN'other v c3 c2 c]; exact hv
        · intro v1 h1 v2 h2 heq
          simp only [Finset.coe_filter, Finset.mem_univ, true_and, Set.mem_ofPred_eq] at h1 h2
          by_cases c1 : N.mate v1 = some w'
          · by_cases c2 : N.mate v2 = some w'
            · exact N.mate_inj c1 c2
            · simp only [ifPos c1, ifNeg c2] at heq
              exact absurd (heq ▸ hNw) h2
          · by_cases c2 : N.mate v2 = some w'
            · simp only [ifNeg c1, ifPos c2] at heq
              exact absurd (heq ▸ hNw) h1
            · simpa only [ifNeg c1, ifNeg c2] using heq
      have hless : (M.missing N').card < d := by
        rw [← hd]
        apply Finset.card_lt_card
        rw [Finset.ssubset_iff_of_subset]
        · refine ⟨w, ?_, ?_⟩
          · simp only [Matching.missing, Finset.mem_filter, Finset.mem_univ, true_and]
            exact ⟨hMw, by rw [hNw, hw']; simp⟩
          · simp only [Matching.missing, Finset.mem_filter, Finset.mem_univ, true_and, not_and,
              not_not]
            intro _
            rw [hN'w, hw']
        · intro v hv
          simp only [Matching.missing, Finset.mem_filter, Finset.mem_univ, true_and] at hv ⊢
          refine ⟨hv.1, fun heq => hv.2 ?_⟩
          have hvw : v ≠ w := fun e => by
            rw [e, hNw] at heq
            exact hMw heq.symm
          have hvw' : v ≠ w' := fun e => by
            rw [e, M.symm hw'] at heq
            have := N.symm heq
            rw [hNw] at this
            cases this
          have h3 : N.mate v ≠ some w' := fun e => by
            rw [e] at heq
            exact hvw (M.mate_inj heq.symm hw')
          rw [hN'other v hvw hvw' h3]
          exact heq
      exact ih _ hless N' rfl (lt_of_lt_of_le hlt hsize)

/-- An augmenting path gives a matching that covers more vertices. -/
theorem exists_larger_of_augPath (M : Matching G) {u : V} {p : List (V × V)}
    (h : IsAugPath M u p) : ∃ N : Matching G, M.size < N.size := by
  obtain ⟨N, hN⟩ := exists_flip p M u h.2.1 h.1 h.2.2
  refine ⟨N, Finset.card_lt_card ?_⟩
  rw [Finset.ssubset_iff_of_subset]
  · refine ⟨u, ?_, ?_⟩
    · simp only [Finset.mem_filter, Finset.mem_univ, true_and]
      exact (hN u).mpr (Or.inr h.2.1.start_mem)
    · simp [h.1]
  · intro v hv
    simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hv ⊢
    exact (hN v).mpr (Or.inl hv)

/-- **Berge's lemma**, both directions: a matching is of maximum size
exactly when it has no augmenting path. -/
theorem maximum_iff_no_augPath (M : Matching G) :
    (∀ N : Matching G, N.size ≤ M.size) ↔ ¬∃ u p, IsAugPath M u p := by
  constructor
  · rintro hmax ⟨u, p, hp⟩
    obtain ⟨N, hN⟩ := exists_larger_of_augPath M hp
    exact absurd (hmax N) (not_le.mpr hN)
  · intro hno N
    by_contra hlt
    exact hno (berge M _ N rfl (not_le.mp hlt))

/-- **Every root once.** Suppose that for every vertex `u` that the final
matching `Mf` leaves free, a search from `u` failed at some earlier
matching `M` (one that covers no more than `Mf`). Then `Mf` is of maximum
size. This is the first loop of `kekulize`: one `augment` per vertex, a
failure is never retried. -/
theorem maximum_of_tried_once (Mf : Matching G)
    (h : ∀ u, Mf.mate u = none → ∃ M : Matching G, M.mate u = none ∧
      (∀ v, M.mate v ≠ none → Mf.mate v ≠ none) ∧ ¬∃ p, IsAugPath M u p) :
    ∀ N : Matching G, N.size ≤ Mf.size := by
  rw [maximum_iff_no_augPath]
  rintro ⟨u, p, hp⟩
  obtain ⟨M, hMu, hgrow, hno⟩ := h u hp.1
  exact no_augPath_later M Mf hMu hno hgrow ⟨p, hp⟩

end ZchemFormal.Graph
