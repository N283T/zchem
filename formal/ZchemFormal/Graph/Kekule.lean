import ZchemFormal.Graph.Matching

/-!
# Kekulization as a matching problem

`kekulize` in `src/kekulize.zig` builds the graph of the candidate atoms
(the aromatic atoms that need a double bond, and the aromatic dummy atoms,
which may take one) joined by aromatic bonds, and looks for a matching that
covers every atom that needs a double bond.

* `KekuleStructure`, `kekule_iff_perfectMatching`, `kekule_iff_mate`: a
  Kekulé structure of the candidate graph (a set of double bonds with
  exactly one at every atom) is a perfect matching, in Mathlib's sense
  (`SimpleGraph.Subgraph.IsPerfectMatching`) and as a `match` array;
* `exists_path_of_required_cover`, `exists_flip_release`,
  `release_iff_cover`: what a search with `release_optional` decides;
* `loop_none`, `loop_some`: the loop
  `for (required) |v| if (!matcher.augment(v)) return error.CannotKekulize`
  returns the error only when no matching covers every required atom, and
  otherwise ends with all of them covered, given a search that is sound
  and complete (the blossom search itself is not verified here; the unit
  tests of `kekulize.zig` compare it with brute force).
-/

namespace ZchemFormal.Graph

set_option linter.unusedSectionVars false
-- The theorems are about finite graphs with decidable equality of
-- vertices, as in the code, also where only a proof needs them.
set_option linter.unusedDecidableInType false
set_option linter.unusedFintypeInType false

variable {V : Type*} [DecidableEq V] {G : SimpleGraph V}

/-! ## Specification -/

/-- A Kekulé structure of the candidate graph `G`: the aromatic bonds that
become double bonds, exactly one at every atom. -/
structure KekuleStructure (G : SimpleGraph V) where
  double : Set (Sym2 V)
  sub : double ⊆ G.edgeSet
  unique : ∀ v, ∃! w, s(v, w) ∈ double

/-- The double bonds as a subgraph. -/
def KekuleStructure.toSubgraph (K : KekuleStructure G) : G.Subgraph where
  verts := Set.univ
  Adj v w := s(v, w) ∈ K.double
  adj_sub h := K.sub h
  edge_vert _ := Set.mem_univ _
  symm := ⟨fun v w h => by rw [Sym2.eq_swap]; exact h⟩

theorem KekuleStructure.isPerfectMatching (K : KekuleStructure G) :
    K.toSubgraph.IsPerfectMatching :=
  SimpleGraph.Subgraph.isPerfectMatching_iff.mpr K.unique

/-- The edges of a perfect matching as double bonds. -/
def KekuleStructure.ofPerfectMatching {M : G.Subgraph} (h : M.IsPerfectMatching) :
    KekuleStructure G where
  double := M.edgeSet
  sub := M.edgeSet_subset
  unique v := by
    simpa only [SimpleGraph.Subgraph.mem_edgeSet] using
      SimpleGraph.Subgraph.isPerfectMatching_iff.mp h v

/-- **Kekulé structures are perfect matchings** of the candidate graph. -/
theorem kekule_iff_perfectMatching :
    Nonempty (KekuleStructure G) ↔ ∃ M : G.Subgraph, M.IsPerfectMatching :=
  ⟨fun ⟨K⟩ => ⟨K.toSubgraph, K.isPerfectMatching⟩,
    fun ⟨_, h⟩ => ⟨KekuleStructure.ofPerfectMatching h⟩⟩

/-- The double bonds of a `match` array that covers every vertex. -/
def KekuleStructure.ofMate (M : Matching G) (h : ∀ v, M.mate v ≠ none) : KekuleStructure G where
  double := {e | ∃ v w, M.mate v = some w ∧ e = s(v, w)}
  sub := by
    rintro e ⟨v, w, hvw, rfl⟩
    exact M.adj hvw
  unique v := by
    obtain ⟨w, hw⟩ := Option.ne_none_iff_exists'.mp (h v)
    refine ⟨w, ⟨v, w, hw, rfl⟩, ?_⟩
    rintro y ⟨a, b, hab, he⟩
    rcases Sym2.eq_iff.mp he with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
    · rw [hw] at hab; exact (Option.some.inj hab).symm
    · have := M.symm hab
      rw [hw] at this
      exact (Option.some.inj this).symm

/-- **The code's form of the specification.** The candidate graph has a
Kekulé structure exactly when some `match` array covers every vertex:
`matcher.match[u] == v` marks the double bonds. -/
theorem kekule_iff_mate :
    Nonempty (KekuleStructure G) ↔ ∃ M : Matching G, ∀ v, M.mate v ≠ none := by
  constructor
  · rintro ⟨K⟩
    classical
    refine ⟨⟨fun v => some (K.unique v).choose, ?_, ?_⟩, fun v => by simp⟩
    · intro u v h
      have hv : v = (K.unique u).choose := (Option.some.inj h).symm
      have h1 := (K.unique u).choose_spec.1
      rw [← hv] at h1
      have h2 := (K.unique v).choose_spec.2 u (by
        change s(v, u) ∈ K.double
        rw [Sym2.eq_swap]; exact h1)
      rw [h2]
    · intro u v h
      have hv : v = (K.unique u).choose := (Option.some.inj h).symm
      have h1 := (K.unique u).choose_spec.1
      rw [← hv] at h1
      exact K.sub h1
  · rintro ⟨M, h⟩
    exact ⟨KekuleStructure.ofMate M h⟩

/-! ## Searches that may free an optional vertex -/

/-- What a search with `release_optional` may end with instead of an
augmenting path: an alternating path from the free vertex `u` to a vertex
matched to `z`, where `z` is optional (not in `Req`) and not on the path.
Re-pairing along it frees `z` and covers `u`. -/
def IsReleasePath (M : Matching G) (Req : V → Prop) (u : V) (p : List (V × V)) (z : V) : Prop :=
  M.mate u = none ∧ AltTail M u p (some z) ∧ (verts p).Nodup ∧ z ∉ verts p ∧ ¬Req z

theorem AltTail.release_end {M : Matching G} {a z : V} {p : List (V × V)} {e : Option V}
    (h : AltTail M a p e) (he : e = some z) : ∃ q ∈ p, M.mate q.2 = some z := by
  induction h with
  | @last a b hab hb => cases he
  | @release a b z' hab hb =>
    cases he
    exact ⟨(a, b), by simp, hb⟩
  | @step a b a' p e hab hb _ ih =>
    obtain ⟨q, hq, hz⟩ := ih he
    exact ⟨q, List.mem_cons_of_mem _ hq, hz⟩

/-- With `z` freed (`match[v] = none` in `findPath`), a path that ends at
the partner of `z` is an augmenting path. -/
theorem AltTail.unmatch {M : Matching G} {a z : V} {p : List (V × V)} {e : Option V}
    (h : AltTail M a p e) (he : e = some z) (hz : z ∉ verts p) :
    AltTail (M.unmatch z) a p none := by
  induction h with
  | @last a b hab hb => cases he
  | @release a b z' hab hb =>
    cases he
    exact AltTail.last hab (by rw [Matching.unmatch_mate, ifPos (Or.inr hb)])
  | @step a b a' p e hab hb ht ih =>
    rw [verts_cons] at hz
    simp only [List.mem_cons, not_or] at hz
    refine AltTail.step hab ?_ (ih he hz.2.2)
    rw [Matching.unmatch_mate, ifNeg, hb]
    rintro (c | c)
    · exact hz.2.1 c.symm
    · rw [hb] at c
      exact hz.2.2 ((Option.some.inj c) ▸ ht.start_mem)

/-- **Re-pairing along a release path**: the new matching covers what was
covered, except `z`, and the start of the path. -/
theorem exists_flip_release (M : Matching G) {Req : V → Prop} {u z : V} {p : List (V × V)}
    (h : IsReleasePath M Req u p z) :
    ∃ M' : Matching G, ∀ v, M'.mate v ≠ none ↔ ((M.mate v ≠ none ∧ v ≠ z) ∨ v ∈ verts p) := by
  obtain ⟨hu, hp, hnd, hz, -⟩ := h
  have hu' : (M.unmatch z).mate u = none := by
    rw [Matching.unmatch_mate]; split_ifs
    · rfl
    · exact hu
  obtain ⟨M', hM'⟩ := exists_flip p (M.unmatch z) u (hp.unmatch rfl hz) hu' hnd
  obtain ⟨q, hq, hqz⟩ := hp.release_end rfl
  refine ⟨M', fun v => ?_⟩
  rw [hM' v, Matching.unmatch_mate]
  constructor
  · rintro (h1 | h1)
    · by_cases c : v = z ∨ M.mate v = some z
      · rw [ifPos c] at h1; exact absurd rfl h1
      · rw [ifNeg c] at h1
        exact Or.inl ⟨h1, fun e => c (Or.inl e)⟩
    · exact Or.inr h1
  · rintro (⟨h1, h2⟩ | h1)
    · by_cases c : M.mate v = some z
      · exact Or.inr (M.mate_inj c hqz ▸ snd_mem_verts hq)
      · left
        rw [ifNeg (by rintro (e | e); exacts [h2 e, c e])]
        exact h1
    · exact Or.inr h1

/-- **The second loop of `kekulize` finds a path whenever it should.** If
some matching covers the free vertex `r` and every required vertex that `M`
covers, there is an augmenting path from `r` or a release path from `r`. -/
theorem exists_path_of_required_cover [Fintype V] (M N : Matching G) (Req : V → Prop) {r : V}
    (hr : M.mate r = none) (hNr : N.mate r ≠ none)
    (hcov : ∀ v, Req v → M.mate v ≠ none → N.mate v ≠ none) :
    (∃ p, IsAugPath M r p) ∨ ∃ p z, IsReleasePath M Req r p z := by
  obtain ⟨p, e, hp, hnd, -, hz⟩ := exists_altTail M N Req hcov r hr
    _ {r} r rfl (by simp) (by simp) hNr (by simp) (by simp)
  cases e with
  | none => exact Or.inl ⟨p, hr, hp, hnd⟩
  | some z => exact Or.inr ⟨p, z, hr, hp, hnd, (hz z rfl).2.2, (hz z rfl).1⟩

/-- What a search with `release_optional` from the free vertex `r` decides:
whether `r` can be covered together with every required vertex that is
covered now. -/
theorem release_iff_cover [Fintype V] (M : Matching G) (Req : V → Prop) {r : V}
    (hr : M.mate r = none) :
    ((∃ p, IsAugPath M r p) ∨ ∃ p z, IsReleasePath M Req r p z) ↔
      ∃ N : Matching G, N.mate r ≠ none ∧ ∀ v, Req v → M.mate v ≠ none → N.mate v ≠ none := by
  constructor
  · rintro (⟨p, hp⟩ | ⟨p, z, hp⟩)
    · obtain ⟨N, hNr, hN⟩ := exists_cover_of_augPath M hp
      exact ⟨N, hNr, fun v _ hv => hN v hv⟩
    · obtain ⟨N, hN⟩ := exists_flip_release M hp
      refine ⟨N, (hN r).mpr (Or.inr hp.2.1.start_mem), fun v hv hMv => ?_⟩
      exact (hN v).mpr (Or.inl ⟨hMv, fun e => hp.2.2.2.2 (e ▸ hv)⟩)
  · rintro ⟨N, hNr, hcov⟩
    exact exists_path_of_required_cover M N Req hr hNr hcov

/-! ## The loop over the required atoms -/

/-- `matcher.augment(r)` as a function: the new matching, or `none` for
`false`. -/
abbrev Search (G : SimpleGraph V) := Matching G → V → Option (Matching G)

/-- A search is sound when a success covers the root and keeps every
required vertex covered (`Matcher.augment`: "Vertices that are already
matched stay matched", except optional ones with `release_optional`). -/
def Search.Sound (search : Search G) (Req : V → Prop) : Prop :=
  ∀ M r M', search M r = some M' →
    M'.mate r ≠ none ∧ ∀ v, Req v → M.mate v ≠ none → M'.mate v ≠ none

/-- A search is complete when it fails only at a free root without an
augmenting path and without a release path. -/
def Search.Complete (search : Search G) (Req : V → Prop) : Prop :=
  ∀ M r, search M r = none →
    M.mate r = none ∧ (¬∃ p, IsAugPath M r p) ∧ ¬∃ p z, IsReleasePath M Req r p z

/-- **`error.CannotKekulize` is right.** If the loop over the required
vertices stops at a failed search, no matching covers every required
vertex: the aromatic system has no Kekulé structure. -/
theorem loop_none [Fintype V] {search : Search G} {Req : V → Prop}
    (hc : search.Complete Req) :
    ∀ (roots : List V) (M : Matching G), (∀ r ∈ roots, Req r) →
      roots.foldlM search M = none → ¬∃ N : Matching G, ∀ v, Req v → N.mate v ≠ none
  | [], M, _, h => by cases h
  | r :: roots, M, hreq, h => by
    rw [List.foldlM_cons] at h
    cases hs : search M r with
    | none =>
      obtain ⟨hr, h1, h2⟩ := hc M r hs
      rintro ⟨N, hN⟩
      have := (release_iff_cover M Req hr).mpr
        ⟨N, hN r (hreq r (by simp)), fun v hv _ => hN v hv⟩
      rcases this with h | h
      · exact h1 h
      · exact h2 h
    | some M' =>
      rw [hs] at h
      exact loop_none hc roots M' (fun r hr => hreq r (List.mem_cons_of_mem _ hr)) h

/-- **A loop that runs through covers every root** (and every required
vertex that was covered at the start). -/
theorem loop_some {search : Search G} {Req : V → Prop} (hs : search.Sound Req) :
    ∀ (roots : List V) (M Mf : Matching G), (∀ r ∈ roots, Req r) →
      roots.foldlM search M = some Mf →
      (∀ r ∈ roots, Mf.mate r ≠ none) ∧ ∀ v, Req v → M.mate v ≠ none → Mf.mate v ≠ none
  | [], M, Mf, _, h => by
    cases h
    exact ⟨fun r hr => absurd hr (by simp), fun v _ hv => hv⟩
  | r :: roots, M, Mf, hreq, h => by
    rw [List.foldlM_cons] at h
    obtain ⟨M', h1, h2⟩ := Option.bind_eq_some_iff.mp h
    obtain ⟨s1, s2⟩ := hs M r M' h1
    obtain ⟨i1, i2⟩ := loop_some hs roots M' Mf
      (fun r hr => hreq r (List.mem_cons_of_mem _ hr)) h2
    refine ⟨fun x hx => ?_, fun v hv hMv => i2 v hv (s2 v hv hMv)⟩
    rcases List.mem_cons.mp hx with rfl | hx
    · exact i2 x (hreq x (by simp)) s1
    · exact i1 x hx

end ZchemFormal.Graph
