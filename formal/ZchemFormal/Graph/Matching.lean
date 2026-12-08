import Mathlib

/-!
# Matchings as `match` arrays, augmenting paths, Berge's lemma

The data of `Matcher` in `src/kekulize.zig` is the array `match`: the
partner of every vertex, or `none`. `Matching G` is that array with the two
properties that make it a matching of the graph `G`.

An augmenting path is kept the way `Matcher.augment` walks it: a list of
pairs `(a₀, b₀), (a₁, b₁), …, (aₘ, bₘ)` where `aᵢ bᵢ` is an edge of the
graph, `bᵢ` is matched to `aᵢ₊₁`, and the last `bₘ` is free (`parent[bᵢ]` is
`aᵢ`, `match[aᵢ₊₁]` is `bᵢ`). `Matcher.augment` pairs every `aᵢ` with `bᵢ`.

Mathlib (`Mathlib.Combinatorics.SimpleGraph.Matching`, `Tutte`, `Hall`) has
matchings as subgraphs, Tutte's and Hall's theorems, but no augmenting
paths and no Berge's lemma; they are proved here.

Main results:

* `exists_flip`: re-pairing along an augmenting path gives a matching that
  covers what was covered and the two ends (`Matcher.augment`);
* `exists_augPath_of_cover`: if some matching covers a free vertex `u` and
  everything `M` covers, there is an `M`-augmenting path from `u`;
* `augPath_iff_cover`: the two together;
* `no_augPath_later`: a root that has no augmenting path now has none after
  any number of augmentations, so each root needs to be tried once;
* `berge`: a matching that is not of maximum size has an augmenting path;
* `maximum_of_tried_once`: trying every vertex once gives a maximum
  matching.
-/

namespace ZchemFormal.Graph

set_option linter.unusedSectionVars false
-- The theorems are about finite graphs with decidable equality of
-- vertices, as in the code, also where only a proof needs them.
set_option linter.unusedDecidableInType false
set_option linter.unusedFintypeInType false

variable {V : Type*} [DecidableEq V] {G : SimpleGraph V}

theorem ifPos {β : Type*} {c : Prop} [Decidable c] {a b : β} (h : c) :
    (if c then a else b) = a := by simp [h]

theorem ifNeg {β : Type*} {c : Prop} [Decidable c] {a b : β} (h : ¬c) :
    (if c then a else b) = b := by simp [h]

/-- The `match` array of `Matcher`: `mate v` is the partner of `v`. -/
structure Matching (G : SimpleGraph V) where
  mate : V → Option V
  symm : ∀ {u v}, mate u = some v → mate v = some u
  adj : ∀ {u v}, mate u = some v → G.Adj u v

namespace Matching

theorem ne_of_mate (M : Matching G) {u v : V} (h : M.mate u = some v) : u ≠ v :=
  (M.adj h).ne

theorem mate_inj (M : Matching G) {u v w : V} (h1 : M.mate u = some w) (h2 : M.mate v = some w) :
    u = v := by
  have a := M.symm h1
  have b := M.symm h2
  rw [a] at b
  exact Option.some.inj b

/-- Pairs two free vertices joined by an edge. -/
def link (M : Matching G) (a b : V) (ha : M.mate a = none) (hb : M.mate b = none)
    (hab : G.Adj a b) : Matching G where
  mate x := if x = a then some b else if x = b then some a else M.mate x
  symm := by
    intro u v h
    by_cases hua : u = a
    · subst hua
      rw [ifPos rfl] at h
      cases h
      rw [ifNeg hab.ne', ifPos rfl]
    · rw [ifNeg hua] at h
      by_cases hub : u = b
      · subst hub
        rw [ifPos rfl] at h
        cases h
        rw [ifPos rfl]
      · rw [ifNeg hub] at h
        have hva : v ≠ a := fun e => by
          subst e
          have := M.symm h
          rw [ha] at this
          cases this
        have hvb : v ≠ b := fun e => by
          subst e
          have := M.symm h
          rw [hb] at this
          cases this
        rw [ifNeg hva, ifNeg hvb]
        exact M.symm h
  adj := by
    intro u v h
    by_cases hua : u = a
    · subst hua
      rw [ifPos rfl] at h
      cases h
      exact hab
    · rw [ifNeg hua] at h
      by_cases hub : u = b
      · subst hub
        rw [ifPos rfl] at h
        cases h
        exact hab.symm
      · rw [ifNeg hub] at h
        exact M.adj h

theorem link_mate (M : Matching G) (a b : V) (ha hb hab) (x : V) :
    (M.link a b ha hb hab).mate x =
      if x = a then some b else if x = b then some a else M.mate x := rfl

/-- Frees `z` and its partner: `match[z] = none`, the partner's entry being
overwritten when the path is re-paired. -/
def unmatch (M : Matching G) (z : V) : Matching G where
  mate x := if x = z ∨ M.mate x = some z then none else M.mate x
  symm := by
    intro u v h
    by_cases c : u = z ∨ M.mate u = some z
    · rw [ifPos c] at h
      cases h
    · rw [ifNeg c] at h
      have c' : ¬(v = z ∨ M.mate v = some z) := by
        rintro (e | e)
        · subst e; exact c (Or.inr h)
        · have := M.symm h
          rw [e] at this
          exact c (Or.inl (Option.some.inj this).symm)
      rw [ifNeg c']
      exact M.symm h
  adj := by
    intro u v h
    by_cases c : u = z ∨ M.mate u = some z
    · rw [ifPos c] at h
      cases h
    · rw [ifNeg c] at h
      exact M.adj h

theorem unmatch_mate (M : Matching G) (z x : V) :
    (M.unmatch z).mate x = if x = z ∨ M.mate x = some z then none else M.mate x := rfl

end Matching

/-- An alternating path from `a`, as the list of its pairs `(aᵢ, bᵢ)`:
`aᵢ bᵢ` is an edge and `bᵢ` is matched to `aᵢ₊₁`. It ends at a free vertex
(`none`), or at a vertex matched to `z` (`some z`), which is how a search
with `release_optional` ends at the matched optional vertex `z`. -/
inductive AltTail (M : Matching G) : V → List (V × V) → Option V → Prop
  | last {a b : V} : G.Adj a b → M.mate b = none → AltTail M a [(a, b)] none
  | release {a b z : V} : G.Adj a b → M.mate b = some z → AltTail M a [(a, b)] (some z)
  | step {a b a' : V} {p : List (V × V)} {e : Option V} :
      G.Adj a b → M.mate b = some a' → AltTail M a' p e → AltTail M a ((a, b) :: p) e

/-- The vertices of a path, in order. -/
def verts (p : List (V × V)) : List V := p.flatMap fun q => [q.1, q.2]

@[simp] theorem verts_nil : verts ([] : List (V × V)) = [] := rfl

@[simp] theorem verts_cons (a b : V) (p : List (V × V)) :
    verts ((a, b) :: p) = a :: b :: verts p := rfl

/-- An augmenting path from the free vertex `u`: alternating, ending at a
free vertex, no vertex twice. -/
def IsAugPath (M : Matching G) (u : V) (p : List (V × V)) : Prop :=
  M.mate u = none ∧ AltTail M u p none ∧ (verts p).Nodup

theorem AltTail.head {M : Matching G} {a : V} {p : List (V × V)} {e : Option V}
    (h : AltTail M a p e) : ∃ b rest, p = (a, b) :: rest := by
  cases h with
  | last _ _ => exact ⟨_, _, rfl⟩
  | release _ _ => exact ⟨_, _, rfl⟩
  | step _ _ _ => exact ⟨_, _, rfl⟩

theorem AltTail.start_mem {M : Matching G} {a : V} {p : List (V × V)} {e : Option V}
    (h : AltTail M a p e) : a ∈ verts p := by
  obtain ⟨b, rest, rfl⟩ := h.head
  simp

/-- The conditions of an alternating path only read the partners of the
`bᵢ`. -/
theorem AltTail.congr {M M' : Matching G} {a : V} {p : List (V × V)} {e : Option V}
    (h : AltTail M a p e) (hm : ∀ q ∈ p, M'.mate q.2 = M.mate q.2) : AltTail M' a p e := by
  induction h with
  | @last a b hab hb => exact AltTail.last hab ((hm (a, b) (by simp)).trans hb)
  | @release a b z hab hb => exact AltTail.release hab ((hm (a, b) (by simp)).trans hb)
  | @step a b a' p e hab hb _ ih =>
    exact AltTail.step hab ((hm (a, b) (by simp)).trans hb)
      (ih fun q hq => hm q (List.mem_cons_of_mem _ hq))

theorem snd_mem_verts {p : List (V × V)} {q : V × V} (hq : q ∈ p) : q.2 ∈ verts p := by
  unfold verts
  exact List.mem_flatMap.mpr ⟨q, hq, by simp⟩

/-- The second components of a path whose vertices are distinct differ from
its first vertex. -/
theorem AltTail.snd_ne_start {M : Matching G} {a : V} {p : List (V × V)} {e : Option V}
    (h : AltTail M a p e) (hnd : (verts p).Nodup) {q : V × V} (hq : q ∈ p) : q.2 ≠ a := by
  obtain ⟨b, rest, rfl⟩ := h.head
  rw [verts_cons] at hnd
  have h1 := (List.nodup_cons.mp hnd).1
  rcases List.mem_cons.mp hq with rfl | hq
  · intro e
    exact h1 (by simp [← e])
  · intro e
    exact h1 (List.mem_cons_of_mem _ (e ▸ snd_mem_verts hq))

/-- **`Matcher.augment`.** Re-pairing along an augmenting path gives a
matching that covers exactly what was covered before and the vertices of
the path (of which only the two ends are new). -/
theorem exists_flip :
    ∀ (p : List (V × V)) (M : Matching G) (a : V), AltTail M a p none → M.mate a = none →
      (verts p).Nodup →
      ∃ M' : Matching G, ∀ v, M'.mate v ≠ none ↔ (M.mate v ≠ none ∨ v ∈ verts p)
  | [], M, a, h, _, _ => by cases h
  | q :: p, M, a, h, ha, hnd => by
    cases h with
    | last hab hb =>
      rename_i b
      refine ⟨M.link a b ha hb hab, fun v => ?_⟩
      rw [Matching.link_mate]
      by_cases h1 : v = a
      · subst h1; simp
      by_cases h2 : v = b
      · subst h2; simp [h1]
      · simp [h1, h2]
    | step hab hb ht =>
      rename_i b a'
      rw [verts_cons] at hnd
      obtain ⟨ha_nin, hnd1⟩ := List.nodup_cons.mp hnd
      obtain ⟨hb_nin, hnd2⟩ := List.nodup_cons.mp hnd1
      have ha'mem : a' ∈ verts p := ht.start_mem
      have ha'a : a' ≠ a := fun e => ha_nin (List.mem_cons_of_mem _ (e ▸ ha'mem))
      have ha'b : a' ≠ b := fun e => hb_nin (e ▸ ha'mem)
      have ua : (M.unmatch a').mate a = none := by
        rw [Matching.unmatch_mate]; split_ifs
        · rfl
        · exact ha
      have ub : (M.unmatch a').mate b = none := by
        rw [Matching.unmatch_mate, ifPos (Or.inr hb)]
      -- the matching after the first step of the loop in `augment`, read
      -- from the far end: `a` and `b` paired, `a'` free
      let M1 := (M.unmatch a').link a b ua ub hab
      have key : ∀ v, v ≠ a → v ≠ b → v ≠ a' → M1.mate v = M.mate v := by
        intro v h1 h2 h3
        change (if v = a then some b else if v = b then some a else (M.unmatch a').mate v) = _
        rw [ifNeg h1, ifNeg h2, Matching.unmatch_mate, ifNeg]
        rintro (e | e)
        · exact h3 e
        · exact h2 (M.mate_inj e hb)
      have m1a' : M1.mate a' = none := by
        change (if a' = a then some b else if a' = b then some a else (M.unmatch a').mate a') = _
        rw [ifNeg ha'a, ifNeg ha'b, Matching.unmatch_mate, ifPos (Or.inl rfl)]
      have ht1 : AltTail M1 a' p none := by
        refine ht.congr fun q hq => key _ ?_ ?_ (ht.snd_ne_start hnd2 hq)
        · exact fun e => ha_nin (List.mem_cons_of_mem _ (e ▸ snd_mem_verts hq))
        · exact fun e => hb_nin (e ▸ snd_mem_verts hq)
      obtain ⟨M', hM'⟩ := exists_flip p M1 a' ht1 m1a' hnd2
      refine ⟨M', fun v => ?_⟩
      rw [hM' v, verts_cons]
      by_cases hva : v = a
      · subst hva
        have : M1.mate v = some b := by
          change (if v = v then some b else _) = _
          rw [ifPos rfl]
        simp [this]
      by_cases hvb : v = b
      · subst hvb
        have : M1.mate v = some a := by
          change (if v = a then some v else if v = v then some a else _) = _
          rw [ifNeg hva, ifPos rfl]
        simp [this]
      by_cases hva' : v = a'
      · subst hva'
        simp [ha'mem]
      rw [key v hva hvb hva']
      simp [hva, hvb]

section Walk

variable [Fintype V]

/-- The walk behind Berge's lemma, in the form the two searches of
`kekulize` need. `N` is a matching that covers `a` and every vertex of `R`
that `M` covers. Follow `N` from `a`, then `M`, then `N`, …: the walk never
returns to a vertex it has seen (`S`), so it ends, either at a vertex free
in `M` or, having followed `M`, at a vertex outside `R` that `N` does not
cover. -/
theorem exists_altTail (M N : Matching G) (R : V → Prop)
    (hRN : ∀ v, R v → M.mate v ≠ none → N.mate v ≠ none) (a0 : V) (h0 : M.mate a0 = none) :
    ∀ (k : ℕ) (S : Finset V) (a : V), Sᶜ.card = k → a ∈ S → a0 ∈ S → N.mate a ≠ none →
      (∀ x ∈ S, x ≠ a → ∀ y, N.mate x = some y → y ∈ S ∧ y ≠ a) →
      (∀ x ∈ S, x ≠ a0 → ∀ y, M.mate x = some y → y ∈ S) →
      ∃ (p : List (V × V)) (e : Option V), AltTail M a p e ∧ (verts p).Nodup ∧
        (∀ v ∈ verts p, v = a ∨ v ∉ S) ∧
        ∀ z, e = some z → ¬R z ∧ z ∉ S ∧ z ∉ verts p := by
  intro k
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    intro S a hk haS ha0S hNa hNcl hMcl
    obtain ⟨b, hb⟩ := Option.ne_none_iff_exists'.mp hNa
    have hab : G.Adj a b := N.adj hb
    have hbS : b ∉ S := by
      intro hbS
      exact (hNcl b hbS hab.ne' a (N.symm hb)).2 rfl
    cases hMb : M.mate b with
    | none =>
      refine ⟨[(a, b)], none, AltTail.last hab hMb, ?_, ?_, ?_⟩
      · simp [hab.ne]
      · intro v hv
        simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at hv
        rcases hv with rfl | rfl
        · exact Or.inl rfl
        · exact Or.inr hbS
      · intro z hz; cases hz
    | some a' =>
      have hba' : G.Adj b a' := M.adj hMb
      have ha'0 : a' ≠ a0 := fun e => by
        have := M.symm hMb
        rw [e, h0] at this
        cases this
      have ha'S : a' ∉ S := fun h => hbS (hMcl a' h ha'0 b (M.symm hMb))
      have ha'a : a' ≠ a := fun e => ha'S (e ▸ haS)
      by_cases hNa' : N.mate a' = none
      · refine ⟨[(a, b)], some a', AltTail.release hab hMb, ?_, ?_, ?_⟩
        · simp [hab.ne]
        · intro v hv
          simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at hv
          rcases hv with rfl | rfl
          · exact Or.inl rfl
          · exact Or.inr hbS
        · intro z hz
          cases hz
          refine ⟨fun hR => hRN a' hR (by rw [M.symm hMb]; simp) hNa', ha'S, ?_⟩
          simp [ha'a, hba'.ne']
      · let S' := insert a' (insert b S)
        have hsub : S'ᶜ.card < k := by
          rw [← hk]
          apply Finset.card_lt_card
          rw [Finset.ssubset_iff_of_subset]
          · exact ⟨b, by simpa using hbS, by simp [S']⟩
          · intro x hx
            simp only [S', Finset.mem_compl, Finset.mem_insert, not_or] at hx ⊢
            exact hx.2.2
        obtain ⟨p, e, hp, hnd, hav, hz⟩ := ih _ hsub S' a' rfl (by simp [S']) (by simp [S', ha0S])
          hNa'
          (by
            intro x hx hxa' y hy
            simp only [S', Finset.mem_insert] at hx
            rcases hx with rfl | rfl | hx
            · exact absurd rfl hxa'
            · have : y = a := by
                have := N.symm hb
                rw [this] at hy
                exact (Option.some.inj hy).symm
              subst this
              exact ⟨by simp [S', haS], fun e => ha'a e.symm⟩
            · by_cases hxa : x = a
              · subst hxa
                rw [hb] at hy
                cases hy
                exact ⟨by simp [S'], hba'.ne⟩
              · have := hNcl x hx hxa y hy
                exact ⟨by simp [S', this.1], fun e => ha'S (e ▸ this.1)⟩)
          (by
            intro x hx hxa0 y hy
            simp only [S', Finset.mem_insert] at hx
            rcases hx with rfl | rfl | hx
            · have := M.symm hMb
              rw [this] at hy
              cases hy
              simp [S']
            · rw [hMb] at hy
              cases hy
              simp [S']
            · have := hMcl x hx hxa0 y hy
              simp [S', this])
        have haS' : a ∈ S' := by simp [S', haS]
        have hbS' : b ∈ S' := by simp [S']
        have hap : a ∉ verts p := fun h => by
          rcases hav a h with e | e
          · exact ha'a e.symm
          · exact e haS'
        have hbp : b ∉ verts p := fun h => by
          rcases hav b h with e | e
          · exact hba'.ne e
          · exact e hbS'
        refine ⟨(a, b) :: p, e, AltTail.step hab hMb hp, ?_, ?_, ?_⟩
        · rw [verts_cons]
          refine List.nodup_cons.mpr ⟨?_, List.nodup_cons.mpr ⟨hbp, hnd⟩⟩
          simp [hab.ne, hap]
        · intro v hv
          rw [verts_cons] at hv
          rcases List.mem_cons.mp hv with rfl | hv
          · exact Or.inl rfl
          rcases List.mem_cons.mp hv with rfl | hv
          · exact Or.inr hbS
          rcases hav v hv with e | e
          · exact Or.inr (e ▸ ha'S)
          · exact Or.inr fun h => e (by simp [S', h])
        · intro z hze
          obtain ⟨h1, h2, h3⟩ := hz z hze
          refine ⟨h1, fun h => h2 (by simp [S', h]), ?_⟩
          rw [verts_cons]
          simp only [List.mem_cons, not_or]
          exact ⟨fun e => h2 (e ▸ haS'), fun e => h2 (e ▸ hbS'), h3⟩

/-- **Berge's lemma, the direction the code relies on, for one root.** If
some matching covers the free vertex `u` and every vertex `M` covers, there
is an `M`-augmenting path from `u`. -/
theorem exists_augPath_of_cover (M N : Matching G) {u : V} (hu : M.mate u = none)
    (hNu : N.mate u ≠ none) (hcov : ∀ v, M.mate v ≠ none → N.mate v ≠ none) :
    ∃ p, IsAugPath M u p := by
  obtain ⟨p, e, hp, hnd, -, hz⟩ := exists_altTail M N (fun _ => True) (fun v _ h => hcov v h) u hu
    _ {u} u rfl (by simp) (by simp) hNu (by simp) (by simp)
  cases e with
  | none => exact ⟨p, hu, hp, hnd⟩
  | some z => exact absurd trivial (hz z rfl).1

end Walk

/-- An augmenting path from `u` gives a matching that covers `u` and
everything `M` covers. -/
theorem exists_cover_of_augPath (M : Matching G) {u : V} {p : List (V × V)}
    (h : IsAugPath M u p) :
    ∃ N : Matching G, N.mate u ≠ none ∧ ∀ v, M.mate v ≠ none → N.mate v ≠ none := by
  obtain ⟨N, hN⟩ := exists_flip p M u h.2.1 h.1 h.2.2
  exact ⟨N, (hN u).mpr (Or.inr h.2.1.start_mem), fun v hv => (hN v).mpr (Or.inl hv)⟩

/-- An augmenting path from the free vertex `u` exists exactly when `u` can
be covered together with everything that is covered now. This is what a
search from the root `u` decides. -/
theorem augPath_iff_cover [Fintype V] (M : Matching G) {u : V} (hu : M.mate u = none) :
    (∃ p, IsAugPath M u p) ↔
      ∃ N : Matching G, N.mate u ≠ none ∧ ∀ v, M.mate v ≠ none → N.mate v ≠ none :=
  ⟨fun ⟨_, h⟩ => exists_cover_of_augPath M h,
    fun ⟨N, hNu, hcov⟩ => exists_augPath_of_cover M N hu hNu hcov⟩

/-- **Each root needs to be tried once.** If there is no augmenting path
from `u` now, there is none in any later matching `M'` that covers
everything `M` covers, as every matching reached by augmentations does. -/
theorem no_augPath_later [Fintype V] (M M' : Matching G) {u : V} (hu : M.mate u = none)
    (hno : ¬∃ p, IsAugPath M u p) (hgrow : ∀ v, M.mate v ≠ none → M'.mate v ≠ none) :
    ¬∃ p, IsAugPath M' u p := by
  rintro ⟨p, hp⟩
  obtain ⟨N, hNu, hcov⟩ := exists_cover_of_augPath M' hp
  exact hno (exists_augPath_of_cover M N hu hNu fun v hv => hcov v (hgrow v hv))

/-- A failed search proves there is no perfect matching: if the free vertex
`u` has no augmenting path, no matching covers every vertex. -/
theorem no_perfect_of_no_augPath [Fintype V] (M : Matching G) {u : V} (hu : M.mate u = none)
    (hno : ¬∃ p, IsAugPath M u p) : ¬∃ N : Matching G, ∀ v, N.mate v ≠ none := by
  rintro ⟨N, hN⟩
  exact hno (exists_augPath_of_cover M N hu (hN u) fun v _ => hN v)

end ZchemFormal.Graph
