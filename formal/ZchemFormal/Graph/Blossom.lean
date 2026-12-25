import ZchemFormal.Graph.Matching
import ZchemFormal.Graph.Kekule

/-!
# The blossom search of `Matcher.findPath`: soundness and completeness

This file models Edmonds' blossom search (`findPath`, `lca`, `markPath`,
`markBlossom`, `augment` in `src/kekulize.zig`) and proves both its
soundness and its completeness, in plain mode (`Req = fun _ => True`) and
in `release_optional` mode (`Req` = the required vertices):

* `findPath`: alternating-tree search with `lca`, `markPath` and blossom
  contraction via the `base` array.
* `findPath_sound_aug`: when `findPath` returns `.aug s v`, the `parent`
  chain from `v` is a simple augmenting path from `root` (`FindPathSound`).
* `findPath_sound_release`: when `findPath` returns `.release s v`, the
  `parent` chain from `M.mate v` is a simple release path from `root`
  freeing the optional vertex `v` (`IsReleasePath`).
* `findPath_complete`: when `findPath` returns `.none`, the final state's
  blossoms and inner vertices form a Tutte–Berge barrier (`|I| < |Bases|`,
  every blossom of odd cardinality, every edge leaving a blossom going to
  `I`), proving that no augmenting path (`FindPathComplete`) and no release
  path exists from `root`.
* `blossomSearch_sound`, `blossomSearch_complete`: the resulting `Search G`
  satisfies `Search.Sound Req` and `Search.Complete Req` of `Kekule.lean`,
  connecting directly to `maximum_of_tried_once`, `loop_none` and
  `loop_some`.
-/

namespace ZchemFormal.Graph.Blossom

set_option linter.unusedSectionVars false
set_option linter.unusedDecidableInType false
set_option linter.unusedFintypeInType false

variable {V : Type*} [DecidableEq V] {G : SimpleGraph V}

/-! ## State, outer vertices, chains and specification -/

/-- The arrays of a search in progress (`Matcher.parent`, `base`, `used`),
with `none` for the Zig sentinel. The queue holds the used vertices that
have not been scanned yet. -/
structure State (V : Type*) where
  root : V
  parent : V → Option V
  base : V → V
  used : V → Prop
  scanned : V → Prop

/-- A vertex is *outer* when an alternating path of even length from the
root to it is known. This is the test of the code for "`to` is outer":
`to == root or (match[to] != none and parent[match[to]] != none)`. -/
def Outer (M : Matching G) (s : State V) (v : V) : Prop :=
  v = s.root ∨ ∃ m, M.mate v = some m ∧ s.parent m ≠ none

/-- The path `Matcher.augment` re-pairs, read from its far end `v` as the
loop reads it: `pv = parent[v]`, `next = match[pv]`, continue at `next`;
the loop ends when `pv` is free, which is the root. The pairs come out in
the order of `AltTail`: root first. -/
inductive Chain (M : Matching G) (s : State V) : V → List (V × V) → Prop
  | root {v pv : V} : s.parent v = some pv → M.mate pv = none → Chain M s v [(pv, v)]
  | step {v pv next : V} {p : List (V × V)} :
      s.parent v = some pv → M.mate pv = some next → Chain M s next p →
      Chain M s v (p ++ [(pv, v)])

/-- The invariants of the search once scanning is complete (or between
iterations when unscanned outer vertices are accounted for). -/
structure Invariant (M : Matching G) (s : State V) : Prop where
  root_free : M.mate s.root = none
  root_used : s.used s.root
  used_iff : ∀ v, s.used v ↔ Outer M s v
  parent_adj : ∀ v p, s.parent v = some p → G.Adj v p ∧ M.mate v ≠ some p
  base_idem : ∀ v, s.base (s.base v) = s.base v
  base_used : ∀ v, s.used v → s.used (s.base v)
  blossom_used : ∀ v, s.base v ≠ v → s.used v
  blossom_matched : ∀ v m, v ≠ s.base v → M.mate v = some m → s.base m = s.base v
  chain : ∀ t v, s.parent t = some v → s.used v → ¬s.used t →
    ∃ p, Chain M s t p ∧ (verts p).Nodup ∧ ∀ q ∈ p, G.Adj q.1 q.2
  scanned_closed : ∀ v w, s.scanned v → G.Adj v w → M.mate v ≠ some w →
    s.base v = s.base w ∨ (¬Outer M s w ∧ s.parent w ≠ none) ∨ (Outer M s w ∧ ¬s.scanned w)

/-- Soundness of `findPath` when it returns a free vertex `v`. -/
def FindPathSound (M : Matching G) (s : State V) (v : V) : Prop :=
  ∃ p, Chain M s v p ∧ IsAugPath M s.root p

/-- Completeness of `findPath` when it returns `none`. -/
def FindPathComplete (M : Matching G) (root : V) : Prop :=
  ¬∃ p, IsAugPath M root p

/-! ## Helper lemmas on `verts`, `AltTail` and `Chain` -/

theorem verts_append (p q : List (V × V)) : verts (p ++ q) = verts p ++ verts q := by
  unfold verts
  exact List.flatMap_append

theorem verts_length (p : List (V × V)) : (verts p).length = 2 * p.length := by
  induction p with
  | nil => rfl
  | cons q rest ih =>
    rcases q with ⟨a, b⟩
    simp [verts_cons, ih]
    omega

theorem mem_verts_iff {p : List (V × V)} {x : V} :
    x ∈ verts p ↔ ∃ q ∈ p, x = q.1 ∨ x = q.2 := by
  unfold verts
  simp [List.mem_flatMap]

theorem altTail_snoc_none {M : Matching G} {a x b : V} {p : List (V × V)}
    (hp : AltTail M a p (some x)) (hxb : G.Adj x b) (hb : M.mate b = none) :
    AltTail M a (p ++ [(x, b)]) none := by
  generalize he : some x = e at hp
  induction hp with
  | last _ _ => cases he
  | @release u v z huv hv =>
    cases he
    exact AltTail.step huv hv (AltTail.last hxb hb)
  | @step u v u' rest e' huv hv _ ih =>
    exact AltTail.step huv hv (ih he)

theorem altTail_snoc_some {M : Matching G} {a x b y : V} {p : List (V × V)}
    (hp : AltTail M a p (some x)) (hxb : G.Adj x b) (hb : M.mate b = some y) :
    AltTail M a (p ++ [(x, b)]) (some y) := by
  generalize he : some x = e at hp
  induction hp with
  | last _ _ => cases he
  | @release u v z huv hv =>
    cases he
    exact AltTail.step huv hv (AltTail.release hxb hb)
  | @step u v u' rest e' huv hv _ ih =>
    exact AltTail.step huv hv (ih he)

theorem Chain.det {M : Matching G} {s : State V} {v : V} {p₁ p₂ : List (V × V)}
    (h1 : Chain M s v p₁) (h2 : Chain M s v p₂) : p₁ = p₂ := by
  induction h1 generalizing p₂ with
  | @root v pv hpv hm =>
    cases h2 with
    | root hpv2 _ =>
      rw [hpv] at hpv2; cases hpv2; rfl
    | step hpv2 hm2 _ =>
      rw [hpv] at hpv2; cases hpv2; rw [hm] at hm2; cases hm2
  | @step v pv next p hpv hm _ ih =>
    cases h2 with
    | root hpv2 hm2 =>
      rw [hpv] at hpv2; cases hpv2; rw [hm] at hm2; cases hm2
    | step hpv2 hm2 h2' =>
      rw [hpv] at hpv2; cases hpv2
      rw [hm] at hm2; cases hm2
      rw [ih h2']

theorem Chain.congr {M : Matching G} {s s' : State V} {v : V} {p : List (V × V)}
    (h : Chain M s v p) (heq : ∀ q ∈ p, s'.parent q.2 = s.parent q.2) :
    Chain M s' v p := by
  induction h with
  | @root v pv hpv hm =>
    exact Chain.root ((heq (pv, v) (by simp)).trans hpv) hm
  | @step v pv next p hpv hm _ ih =>
    exact Chain.step ((heq (pv, v) (by simp)).trans hpv) hm
      (ih fun q hq => heq q (List.mem_append_left _ hq))

theorem Chain.pair_prop {M : Matching G} {s : State V} {v : V} {p : List (V × V)}
    (h : Chain M s v p) :
    ∀ q ∈ p, s.parent q.2 = some q.1 := by
  induction h with
  | @root v pv hpv _ =>
    intro q hq; rw [List.mem_singleton] at hq; subst hq; exact hpv
  | @step v pv next p hpv _ _ ih =>
    intro q hq
    rcases List.mem_append.mp hq with hq | hq
    · exact ih q hq
    · rw [List.mem_singleton] at hq; subst hq; exact hpv

theorem Chain.toAltTail {M : Matching G} {s : State V}
    (hadj : ∀ v p, s.parent v = some p → G.Adj v p)
    (hfree : ∀ v p, s.parent v = some p → M.mate p = none → p = s.root)
    {v : V} {p : List (V × V)} (h : Chain M s v p) :
    AltTail M s.root p (M.mate v) := by
  induction h with
  | @root v pv hpv hm =>
    have hrt : pv = s.root := hfree v pv hpv hm
    subst hrt
    have hv : G.Adj s.root v := (hadj v s.root hpv).symm
    cases hmv : M.mate v with
    | none => exact AltTail.last hv hmv
    | some u => exact AltTail.release hv hmv
  | @step v pv next p hpv hm hc ih =>
    have hnext : M.mate next = some pv := M.symm hm
    rw [hnext] at ih
    have hv : G.Adj pv v := (hadj v pv hpv).symm
    cases hmv : M.mate v with
    | none => exact altTail_snoc_none ih hv hmv
    | some u => exact altTail_snoc_some ih hv hmv

theorem Chain.mem_verts_used_or_parent {M : Matching G} {s : State V}
    (hpused : ∀ v p, s.parent v = some p → s.used p)
    {v : V} {p : List (V × V)} (h : Chain M s v p) :
    ∀ x ∈ verts p, s.used x ∨ s.parent x ≠ none := by
  induction h with
  | @root v pv hpv _ =>
    intro x hx
    simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at hx
    rcases hx with hx | hx
    · rw [hx]; exact Or.inl (hpused v pv hpv)
    · rw [hx]; exact Or.inr (by simp [hpv])
  | @step v pv next p hpv _ _ ih =>
    intro x hx
    rw [verts_append, List.mem_append] at hx
    rcases hx with hx | hx
    · exact ih x hx
    · simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at hx
      rcases hx with hx | hx
      · rw [hx]; exact Or.inl (hpused v pv hpv)
      · rw [hx]; exact Or.inr (by simp [hpv])

theorem Chain.pair_adj {M : Matching G} {s : State V}
    (hadj : ∀ v p, s.parent v = some p → G.Adj v p)
    {v : V} {p : List (V × V)} (h : Chain M s v p) :
    ∀ q ∈ p, G.Adj q.1 q.2 :=
  fun q hq => (hadj q.2 q.1 (h.pair_prop q hq)).symm

/-! ## Strengthened inductive invariant -/

/-- The full inductive invariant maintained throughout `findPath`. -/
structure StateInv (M : Matching G) (Req : V → Prop) (s : State V) : Prop where
  root_free : M.mate s.root = none
  root_used : s.used s.root
  root_base : s.base s.root = s.root
  root_parent : s.parent s.root = none
  used_iff : ∀ v, s.used v ↔ Outer M s v
  used_free_eq_root : ∀ v, s.used v → M.mate v = none → v = s.root
  parent_adj : ∀ v p, s.parent v = some p → G.Adj v p ∧ M.mate v ≠ some p
  parent_used : ∀ v p, s.parent v = some p → s.used p
  inner_matched : ∀ w, ¬s.used w → s.parent w ≠ none → ∃ m, M.mate w = some m ∧ s.used m
  base_mate_inner : ∀ b, s.used b → s.base b = b → ∀ w, M.mate b = some w →
    ¬s.used w ∧ s.parent w ≠ none
  base_idem : ∀ v, s.base (s.base v) = s.base v
  base_used : ∀ v, s.used v → s.used (s.base v)
  blossom_used : ∀ v, s.base v ≠ v → s.used v
  blossom_matched : ∀ v m, v ≠ s.base v → M.mate v = some m → s.base m = s.base v
  blossom_parent_same : ∀ v p, s.used v → s.parent v = some p → s.base p = s.base v
  exists_rank : ∃ rank : V → ℕ, ∀ b m p, s.used b → s.base b = b →
    M.mate b = some m → s.parent m = some p → rank (s.base p) < rank b
  even_chain : ∀ u, s.used u → u ≠ s.root →
    ∃ m p, M.mate u = some m ∧ Chain M s m p ∧ (verts p).Nodup ∧ u ∉ verts p
  scanned_used : ∀ v, s.scanned v → s.used v
  scanned_req : ∀ v, s.scanned v → v ≠ s.root → Req v
  scanned_closed : ∀ v w, s.scanned v → G.Adj v w → M.mate v ≠ some w →
    s.base v = s.base w ∨ (¬s.used w ∧ s.parent w ≠ none) ∨ (s.used w ∧ ¬s.scanned w)

namespace StateInv

theorem base_of_not_used {M : Matching G} {Req : V → Prop} {s : State V}
    (I : StateInv M Req s) {v : V} (hv : ¬s.used v) : s.base v = v := by
  by_contra h
  exact hv (I.blossom_used v h)

theorem outer_mate_parent {M : Matching G} {Req : V → Prop} {s : State V}
    (I : StateInv M Req s) {u : V} (hu : s.used u) (hne : u ≠ s.root) :
    ∃ m, M.mate u = some m ∧ s.parent m ≠ none := by
  rcases (I.used_iff u).mp hu with rfl | h
  · exact absurd rfl hne
  · exact h

theorem inner_mate_is_base {M : Matching G} {Req : V → Prop} {s : State V}
    (I : StateInv M Req s) {w m : V} (hw : ¬s.used w) (hm : M.mate w = some m) :
    s.base m = m := by
  by_contra hne
  have hbm := I.blossom_matched m w (Ne.symm hne) (M.symm hm)
  have hbw := I.base_of_not_used hw
  rw [hbw] at hbm
  have hmu : s.used m := I.blossom_used m hne
  have hbu := I.base_used m hmu
  rw [← hbm] at hbu
  exact hw hbu

theorem blossom_mate_used {M : Matching G} {Req : V → Prop} {s : State V}
    (I : StateInv M Req s) {u m : V} (hu : s.used u) (hub : u ≠ s.base u)
    (hm : M.mate u = some m) : s.used m := by
  have hbm : s.base m = s.base u := I.blossom_matched u m hub hm
  by_contra hnm
  have hbw := I.base_of_not_used hnm
  rw [hbw] at hbm
  have hbu := I.base_used u hu
  rw [← hbm] at hbu
  exact hnm hbu

/-- Every vertex along a `Chain` from `M.mate u` has base rank `≤ rank (s.base u)`,
and every inner vertex along it has its mate's rank `≤ rank (s.base u)`. -/
theorem chain_rank_le {M : Matching G} {Req : V → Prop} {s : State V}
    (I : StateInv M Req s) {rank : V → ℕ}
    (hrank : ∀ b m p, s.used b → s.base b = b →
      M.mate b = some m → s.parent m = some p → rank (s.base p) < rank b)
    {u m : V} {p : List (V × V)} (hu : s.used u) (hm : M.mate u = some m) (hch : Chain M s m p) :
    (∀ x ∈ verts p, s.used x → rank (s.base x) ≤ rank (s.base u)) ∧
    (∀ x ∈ verts p, ¬s.used x → ∀ mx, M.mate x = some mx → rank (s.base mx) ≤ rank (s.base u)) := by
  induction hch generalizing u with
  | @root m pv hpv hfree =>
    have hstep : rank (s.base pv) ≤ rank (s.base u) := by
      by_cases hub : u = s.base u
      · have := hrank u m pv hu hub.symm hm hpv
        rw [← hub]; exact this.le
      · have hbm : s.base m = s.base u := I.blossom_matched u m hub hm
        have hmu : s.used m := I.blossom_mate_used hu hub hm
        have hbp := I.blossom_parent_same m pv hmu hpv
        rw [hbp, hbm]
    constructor
    · intro x hx hxu
      simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at hx
      rcases hx with hx | hx
      · rw [hx]; exact hstep
      · rw [hx] at hxu ⊢
        by_cases hub : u = s.base u
        · exact absurd hxu (I.base_mate_inner u hu hub.symm m hm).1
        · rw [I.blossom_matched u m hub hm]
    · intro x hx hnx mx hmx
      simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at hx
      rcases hx with hx | hx
      · rw [hx] at hnx; exact absurd (I.parent_used m pv hpv) hnx
      · rw [hx] at hmx
        have : mx = u := M.mate_inj (M.symm hmx) hm
        subst this; exact le_rfl
  | @step m pv next rest hpv hmpv hrest ih =>
    have hpvu : s.used pv := I.parent_used m pv hpv
    have hstep : rank (s.base pv) ≤ rank (s.base u) := by
      by_cases hub : u = s.base u
      · have := hrank u m pv hu hub.symm hm hpv
        rw [← hub]; exact this.le
      · have hbm : s.base m = s.base u := I.blossom_matched u m hub hm
        have hmu : s.used m := I.blossom_mate_used hu hub hm
        have hbp := I.blossom_parent_same m pv hmu hpv
        rw [hbp, hbm]
    obtain ⟨ih1, ih2⟩ := ih hpvu hmpv
    constructor
    · intro x hx hxu
      rw [verts_append, List.mem_append] at hx
      rcases hx with hx | hx
      · exact (ih1 x hx hxu).trans hstep
      · simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at hx
        rcases hx with hx | hx
        · rw [hx]; exact hstep
        · rw [hx] at hxu ⊢
          by_cases hub : u = s.base u
          · exact absurd hxu (I.base_mate_inner u hu hub.symm m hm).1
          · rw [I.blossom_matched u m hub hm]
    · intro x hx hnx mx hmx
      rw [verts_append, List.mem_append] at hx
      rcases hx with hx | hx
      · exact (ih2 x hx hnx mx hmx).trans hstep
      · simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at hx
        rcases hx with hx | hx
        · rw [hx] at hnx; exact absurd hpvu hnx
        · rw [hx] at hmx
          have : mx = u := M.mate_inj (M.symm hmx) hm
          subst this; exact le_rfl

theorem toInvariant {M : Matching G} {Req : V → Prop} {s : State V}
    (I : StateInv M Req s) : Invariant M s where
  root_free := I.root_free
  root_used := I.root_used
  used_iff := I.used_iff
  parent_adj := I.parent_adj
  base_idem := I.base_idem
  base_used := I.base_used
  blossom_used := I.blossom_used
  blossom_matched := I.blossom_matched
  chain := by
    intro t v hpt hv hnt
    by_cases hvr : v = s.root
    · rw [hvr] at hpt
      refine ⟨[(s.root, t)], Chain.root hpt I.root_free, ?_, ?_⟩
      · simp [(I.parent_adj t s.root hpt).1.ne']
      · intro q hq; rw [List.mem_singleton] at hq; subst hq; exact (I.parent_adj t s.root hpt).1.symm
    · obtain ⟨m, p, hm, hch, hnd, hvnp⟩ := I.even_chain v hv hvr
      obtain ⟨rank, hrank⟩ := I.exists_rank
      have htnp : t ∉ verts p := fun hmem => by
        obtain ⟨mt, hmt, hmtu⟩ := I.inner_matched t hnt (by simp [hpt])
        have hmtb : s.base mt = mt := I.inner_mate_is_base hnt hmt
        have hlt : rank (s.base v) < rank mt := hrank mt t v hmtu hmtb (M.symm hmt) hpt
        have hle := (I.chain_rank_le hrank hv hm hch).2 t hmem hnt mt hmt
        rw [hmtb] at hle
        omega
      refine ⟨p ++ [(v, t)], Chain.step hpt hm hch, ?_, ?_⟩
      · rw [verts_append]
        have hvt : v ≠ t := (I.parent_adj t v hpt).1.ne'
        refine List.nodup_append.mpr ⟨hnd, ?_, ?_⟩
        · simp [hvt]
        · intro x hx y hy
          simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at hy
          rcases hy with rfl | rfl
          · exact fun e => hvnp (e ▸ hx)
          · exact fun e => htnp (e ▸ hx)
      · intro q hq
        rcases List.mem_append.mp hq with hq | hq
        · exact hch.pair_adj (fun a b h => (I.parent_adj a b h).1) q hq
        · rw [List.mem_singleton] at hq; subst hq; exact (I.parent_adj t v hpt).1.symm
  scanned_closed := by
    intro v w hsc hadj hm
    rcases I.scanned_closed v w hsc hadj hm with h | ⟨h1, h2⟩ | ⟨h1, h2⟩
    · exact Or.inl h
    · exact Or.inr (Or.inl ⟨fun h => h1 ((I.used_iff w).mpr h), h2⟩)
    · exact Or.inr (Or.inr ⟨(I.used_iff w).mp h1, h2⟩)

end StateInv

/-! ## Completeness via Tutte–Berge parity counting -/

section Completeness

variable [Fintype V]

/-- A finite set closed under a matching (fixed-point-free involution) has
even cardinality. -/
theorem even_card_of_matching (M : Matching G) :
    ∀ (k : ℕ) (S : Finset V), S.card = k →
      (∀ x ∈ S, ∃ y ∈ S, M.mate x = some y) → Even S.card := by
  intro k
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    intro S hk hclosed
    rcases S.eq_empty_or_nonempty with rfl | ⟨x, hx⟩
    · simp
    · obtain ⟨y, hy, hxy⟩ := hclosed x hx
      have hne : x ≠ y := M.ne_of_mate hxy
      let S' := (S.erase x).erase y
      have hy' : y ∈ S.erase x := Finset.mem_erase.mpr ⟨hne.symm, hy⟩
      have hcard : S'.card + 2 = S.card := by
        have h1 : (S.erase x).card + 1 = S.card := Finset.card_erase_add_one hx
        have h2 : S'.card + 1 = (S.erase x).card := Finset.card_erase_add_one hy'
        omega
      have hclosed' : ∀ z ∈ S', ∃ w ∈ S', M.mate z = some w := by
        intro z hz
        have hzS : z ∈ S := Finset.mem_of_mem_erase (Finset.mem_of_mem_erase hz)
        have hzy : z ≠ y := (Finset.mem_erase.mp hz).1
        have hzx : z ≠ x := (Finset.mem_erase.mp (Finset.mem_of_mem_erase hz)).1
        obtain ⟨w, hwS, hzw⟩ := hclosed z hzS
        have hwx : w ≠ x := fun e => hzy (M.mate_inj (e ▸ hzw) (M.symm hxy))
        have hwy : w ≠ y := fun e => hzx (M.mate_inj (e ▸ hzw) hxy)
        exact ⟨w, Finset.mem_erase.mpr ⟨hwy, Finset.mem_erase.mpr ⟨hwx, hwS⟩⟩, hzw⟩
      have heven' : Even S'.card := ih S'.card (by omega) S' rfl hclosed'
      obtain ⟨r, hr⟩ := heven'
      exact ⟨r + 1, by omega⟩

/-- **Barrier completeness.** When every outer vertex has been scanned, no
matching covers the root together with every required vertex covered by `M`. -/
theorem no_cover_of_all_scanned {M : Matching G} {Req : V → Prop} {s : State V}
    (I : StateInv M Req s) (hall : ∀ v, s.used v → s.scanned v) :
    ¬∃ N : Matching G, N.mate s.root ≠ none ∧
      ∀ v, Req v → M.mate v ≠ none → N.mate v ≠ none := by
  classical
  rintro ⟨N, hNr, hNcov⟩
  let Bases : Finset V := Finset.univ.filter fun b => s.used b ∧ s.base b = b
  let Inner : Finset V := Finset.univ.filter fun w => ¬s.used w ∧ s.parent w ≠ none
  let Bl (b : V) : Finset V := Finset.univ.filter fun u => s.base u = b
  have hN_used : ∀ u, s.used u → N.mate u ≠ none := by
    intro u hu
    by_cases hur : u = s.root
    · exact hur ▸ hNr
    · have hreq : Req u := I.scanned_req u (hall u hu) hur
      obtain ⟨m, hm, _⟩ := I.outer_mate_parent hu hur
      exact hNcov u hreq (by simp [hm])
  have hBl_odd : ∀ b ∈ Bases, Odd (Bl b).card := by
    intro b hb
    simp only [Bases, Finset.mem_filter, Finset.mem_univ, true_and] at hb
    have hb_mem : b ∈ Bl b := by simp [Bl, hb.2]
    let S := (Bl b).erase b
    have hS_closed : ∀ x ∈ S, ∃ y ∈ S, M.mate x = some y := by
      intro x hx
      obtain ⟨hxb, hxBl⟩ := Finset.mem_erase.mp hx
      simp only [Bl, Finset.mem_filter, Finset.mem_univ, true_and] at hxBl
      have hxu : s.used x := I.blossom_used x (by rw [hxBl]; exact Ne.symm hxb)
      have hxr : x ≠ s.root := fun e => by
        rw [e, I.root_base] at hxBl
        exact hxb (e.trans hxBl)
      obtain ⟨y, hxy, _⟩ := I.outer_mate_parent hxu hxr
      have hyb : s.base y = b := by
        have := I.blossom_matched x y (by rw [hxBl]; exact hxb) hxy
        rwa [hxBl] at this
      have hyne : y ≠ b := fun e => by
        rw [e] at hxy
        have hbi := I.base_mate_inner b hb.1 hb.2 x (M.symm hxy)
        exact hbi.1 hxu
      exact ⟨y, Finset.mem_erase.mpr ⟨hyne, by simp [Bl, hyb]⟩, hxy⟩
    have heven : Even S.card := even_card_of_matching M S.card S rfl hS_closed
    have hcard : S.card + 1 = (Bl b).card := Finset.card_erase_add_one hb_mem
    obtain ⟨r, hr⟩ := heven
    exact ⟨r, by omega⟩
  have hex_edge : ∀ b ∈ Bases, ∃ u ∈ Bl b, ∃ w ∈ Inner, N.mate u = some w := by
    intro b hb
    have hbb : s.used b ∧ s.base b = b := by simpa [Bases] using hb
    have hleave : ∃ u ∈ Bl b, ∃ w, N.mate u = some w ∧ w ∉ Bl b := by
      by_contra hno
      push Not at hno
      have hclosed : ∀ u ∈ Bl b, ∃ w ∈ Bl b, N.mate u = some w := by
        intro u hu
        have hub : s.base u = b := by simpa [Bl] using hu
        have huu : s.used u := by
          by_cases h : u = b
          · exact h ▸ hbb.1
          · exact I.blossom_used u (by rw [hub]; exact Ne.symm h)
        obtain ⟨w, hw⟩ := Option.ne_none_iff_exists'.mp (hN_used u huu)
        exact ⟨w, hno u hu w hw, hw⟩
      have hev := even_card_of_matching N (Bl b).card (Bl b) rfl hclosed
      exact (Nat.not_even_iff_odd.mpr (hBl_odd b hb)) hev
    obtain ⟨u, huBl, w, huw, hwBl⟩ := hleave
    have hub : s.base u = b := by simpa [Bl] using huBl
    have huu : s.used u := by
      by_cases h : u = b
      · exact h ▸ hbb.1
      · exact I.blossom_used u (by rw [hub]; exact Ne.symm h)
    have hwb : s.base w ≠ b := by simpa [Bl] using hwBl
    have hwInner : w ∈ Inner := by
      simp only [Inner, Finset.mem_filter, Finset.mem_univ, true_and]
      by_cases hM : M.mate u = some w
      · have hub_eq : u = b := by
          by_contra hne
          have := I.blossom_matched u w (by rw [hub]; exact hne) hM
          exact hwb (this.trans hub)
        subst hub_eq
        exact I.base_mate_inner u hbb.1 hbb.2 w hM
      · rcases I.scanned_closed u w (hall u huu) (N.adj huw) hM with hbase | hinner | ⟨hwu, hwnsc⟩
        · exact absurd (hbase.symm.trans hub) hwb
        · exact hinner
        · exact absurd (hall w hwu) hwnsc
    exact ⟨u, huBl, w, hwInner, huw⟩
  have hle : Bases.card ≤ Inner.card := by
    let f : V → V := fun b =>
      if h : b ∈ Bases then (hex_edge b h).choose_spec.2.choose else b
    refine Finset.card_le_card_of_injOn f ?_ ?_
    · intro b hb
      simp only [Finset.mem_coe] at hb ⊢
      simp only [f, hb, ↓reduceDIte]
      exact (hex_edge b hb).choose_spec.2.choose_spec.1
    · intro b1 h1 b2 h2 heq
      simp only [Finset.mem_coe] at h1 h2
      simp only [f, h1, h2, ↓reduceDIte] at heq
      have hN1 := (hex_edge b1 h1).choose_spec.2.choose_spec.2
      have hN2 := (hex_edge b2 h2).choose_spec.2.choose_spec.2
      rw [heq] at hN1
      have hu_eq := N.mate_inj hN1 hN2
      have hb1 : s.base (hex_edge b1 h1).choose = b1 := by
        simpa [Bl] using (hex_edge b1 h1).choose_spec.1
      have hb2 : s.base (hex_edge b2 h2).choose = b2 := by
        simpa [Bl] using (hex_edge b2 h2).choose_spec.1
      rw [← hb1, hu_eq, hb2]
  have hlt : Inner.card < Bases.card := by
    have hrt_mem : s.root ∈ Bases := by simp [Bases, I.root_used, I.root_base]
    have hinner_mate : ∀ w ∈ Inner, ∃ m ∈ Bases.erase s.root, M.mate w = some m := by
      intro w hw
      simp only [Inner, Finset.mem_filter, Finset.mem_univ, true_and] at hw
      obtain ⟨m, hm, hmu⟩ := I.inner_matched w hw.1 hw.2
      have hmb : s.base m = m := I.inner_mate_is_base hw.1 hm
      have hmr : m ≠ s.root := fun e => by
        have := M.symm hm
        rw [e, I.root_free] at this
        cases this
      exact ⟨m, Finset.mem_erase.mpr ⟨hmr, by simp [Bases, hmu, hmb]⟩, hm⟩
    let g : V → V := fun w => if h : w ∈ Inner then (hinner_mate w h).choose else w
    have hle' : Inner.card ≤ (Bases.erase s.root).card := by
      refine Finset.card_le_card_of_injOn g ?_ ?_
      · intro w hw
        simp only [Finset.mem_coe] at hw ⊢
        simp only [g, hw, ↓reduceDIte]
        exact (hinner_mate w hw).choose_spec.1
      · intro w1 h1 w2 h2 heq
        simp only [Finset.mem_coe] at h1 h2
        simp only [g, h1, h2, ↓reduceDIte] at heq
        have hM1 := (hinner_mate w1 h1).choose_spec.2
        have hM2 := (hinner_mate w2 h2).choose_spec.2
        rw [heq] at hM1
        exact M.mate_inj hM1 hM2
    have hcard : (Bases.erase s.root).card + 1 = Bases.card := Finset.card_erase_add_one hrt_mem
    omega
  omega

/-- When all outer vertices are scanned, there is neither an augmenting path
nor a release path from `s.root`. -/
theorem complete_of_all_scanned {M : Matching G} {Req : V → Prop} {s : State V}
    (I : StateInv M Req s) (hall : ∀ v, s.used v → s.scanned v) :
    FindPathComplete M s.root ∧ ¬∃ p z, IsReleasePath M Req s.root p z := by
  have hno := no_cover_of_all_scanned I hall
  rw [← release_iff_cover M Req I.root_free] at hno
  exact not_or.mp hno

end Completeness

/-! ## Blossom tree, `lca`, `markPath`, `contract` -/

/-- One step up the blossom tree from an outer base `b`: follow `M.mate b`
to the inner vertex above it, then `parent`, then its `base`. -/
def treeParent (M : Matching G) (s : State V) (b : V) : Option V :=
  match M.mate b with
  | none => none
  | some m => (s.parent m).map s.base

/-- The sequence of blossom bases from `s.base v` up to `s.root`, with fuel `k`. -/
def ancestors (M : Matching G) (s : State V) : ℕ → V → List V
  | 0, v => [s.base v]
  | k + 1, v =>
    let b := s.base v
    match treeParent M s b with
    | none => [b]
    | some p => b :: ancestors M s k p

/-- `Matcher.lca`: the first base on `w`'s ancestor chain that also appears
on `v`'s ancestor chain. -/
def lca [Fintype V] (M : Matching G) (s : State V) (v w : V) : V :=
  let ancV := ancestors M s (Fintype.card V) v
  ((ancestors M s (Fintype.card V) w).find? (· ∈ ancV)).getD s.root

/-- `Matcher.markPath`: walks from `v` up to base `b` via `parent[match[v]]`,
marking the bases of `v` and `match[v]` in `bl` and redirecting `parent[v]`
toward `child`. -/
def markPathLoop (M : Matching G) (base : V → V) (b : V) :
    ℕ → V → V → (V → Option V) → (V → Prop) → (V → Option V) × (V → Prop)
  | 0, _, _, par, bl => (par, bl)
  | k + 1, v, child, par, bl =>
    if base v = b then (par, bl)
    else
      match M.mate v with
      | none => (par, bl)
      | some mv =>
        let bl' := fun x => bl x ∨ x = base v ∨ x = base mv
        let par' := Function.update par v (some child)
        match par mv with
        | none => (par', bl')
        | some next => markPathLoop M base b k next mv par' bl'

/-- Contracts the odd cycle formed by the outer-outer edge `(v, w)`. -/
noncomputable def contract [Fintype V] (M : Matching G) (s : State V) (v w : V) : State V :=
  open Classical in
  let b := lca M s v w
  let (par1, bl1) := markPathLoop M s.base b (Fintype.card V) v w s.parent (fun _ => False)
  let (par2, bl2) := markPathLoop M s.base b (Fintype.card V) w v par1 bl1
  { s with
    parent := par2
    base := fun i => if bl2 (s.base i) then b else s.base i
    used := fun i => s.used i ∨ bl2 (s.base i) }

/-! ## Properties of `ancestors` and `lca` -/

section BlossomTree

variable {M : Matching G} {Req : V → Prop} {s : State V}

theorem treeParent_eq_none_iff (I : StateInv M Req s) {b : V} (hb : s.used b)
    (hbb : s.base b = b) : treeParent M s b = none ↔ b = s.root := by
  unfold treeParent
  constructor
  · intro h
    cases hm : M.mate b with
    | none => exact I.used_free_eq_root b hb hm
    | some m =>
      rw [hm] at h
      obtain ⟨_, hpm⟩ := I.base_mate_inner b hb hbb m hm
      obtain ⟨p, hp⟩ := Option.ne_none_iff_exists'.mp hpm
      simp [hp] at h
  · rintro rfl
    simp [I.root_free]

theorem treeParent_some (I : StateInv M Req s) {rank : V → ℕ}
    (hrank : ∀ b m p, s.used b → s.base b = b →
      M.mate b = some m → s.parent m = some p → rank (s.base p) < rank b)
    {b p : V} (hb : s.used b) (hbb : s.base b = b) (hp : treeParent M s b = some p) :
    s.used p ∧ s.base p = p ∧ rank p < rank b := by
  unfold treeParent at hp
  cases hm : M.mate b with
  | none => simp [hm] at hp
  | some m =>
    rw [hm] at hp
    dsimp only at hp
    cases hpm : s.parent m with
    | none => simp [hpm] at hp
    | some q =>
      rw [hpm] at hp
      simp only [Option.map_some, Option.some.injEq] at hp
      subst hp
      exact ⟨I.base_used q (I.parent_used m q hpm), I.base_idem q, hrank b m q hb hbb hm hpm⟩

theorem ancestors_self_mem (k : ℕ) (v : V) : s.base v ∈ ancestors M s k v := by
  cases k with
  | zero => simp [ancestors]
  | succ k =>
    unfold ancestors
    dsimp only
    cases treeParent M s (s.base v) <;> simp

theorem ancestors_eq_of_base (k : ℕ) {u v : V} (h : s.base u = s.base v) :
    ancestors M s k u = ancestors M s k v := by
  cases k with
  | zero => simp [ancestors, h]
  | succ k => simp [ancestors, h]

theorem ancestors_mem (I : StateInv M Req s) {rank : V → ℕ}
    (hrank : ∀ b m p, s.used b → s.base b = b →
      M.mate b = some m → s.parent m = some p → rank (s.base p) < rank b) :
    ∀ (k : ℕ) (v : V), s.used v →
      ∀ x ∈ ancestors M s k v, s.used x ∧ s.base x = x ∧ rank x ≤ rank (s.base v)
  | 0, v, hv, x, hx => by
    simp only [ancestors, List.mem_singleton] at hx
    subst hx
    exact ⟨I.base_used v hv, I.base_idem v, le_rfl⟩
  | k + 1, v, hv, x, hx => by
    unfold ancestors at hx
    dsimp only at hx
    cases htp : treeParent M s (s.base v) with
    | none =>
      rw [htp] at hx
      simp only [List.mem_singleton] at hx
      subst hx
      exact ⟨I.base_used v hv, I.base_idem v, le_rfl⟩
    | some p =>
      rw [htp] at hx
      rcases List.mem_cons.mp hx with rfl | hx
      · exact ⟨I.base_used v hv, I.base_idem v, le_rfl⟩
      · obtain ⟨hpu, hpb, hlt⟩ := treeParent_some I hrank (I.base_used v hv) (I.base_idem v) htp
        obtain ⟨h1, h2, h3⟩ := ancestors_mem I hrank k p hpu x hx
        rw [hpb] at h3
        exact ⟨h1, h2, le_trans h3 hlt.le⟩

theorem ancestors_pairwise (I : StateInv M Req s) {rank : V → ℕ}
    (hrank : ∀ b m p, s.used b → s.base b = b →
      M.mate b = some m → s.parent m = some p → rank (s.base p) < rank b) :
    ∀ (k : ℕ) (v : V), s.used v →
      (ancestors M s k v).Pairwise (fun x y => rank y < rank x)
  | 0, v, _ => by simp [ancestors]
  | k + 1, v, hv => by
    unfold ancestors
    dsimp only
    cases htp : treeParent M s (s.base v) with
    | none => simp
    | some p =>
      obtain ⟨hpu, hpb, hlt⟩ := treeParent_some I hrank (I.base_used v hv) (I.base_idem v) htp
      refine List.pairwise_cons.mpr ⟨?_, ancestors_pairwise I hrank k p hpu⟩
      intro y hy
      have h3 := (ancestors_mem I hrank k p hpu y hy).2.2
      rw [hpb] at h3
      exact lt_of_le_of_lt h3 hlt

theorem ancestors_nodup (I : StateInv M Req s) (k : ℕ) {v : V} (hv : s.used v) :
    (ancestors M s k v).Nodup := by
  obtain ⟨rank, hrank⟩ := I.exists_rank
  exact (ancestors_pairwise I hrank k v hv).imp fun h => by
    intro heq; subst heq; exact lt_irrefl _ h

theorem ancestors_length_of_not_root (I : StateInv M Req s) :
    ∀ (k : ℕ) (v : V), s.used v → s.root ∉ ancestors M s k v →
      (ancestors M s k v).length = k + 1
  | 0, _, _, _ => rfl
  | k + 1, v, hv, hnr => by
    unfold ancestors at hnr ⊢
    dsimp only at hnr ⊢
    cases htp : treeParent M s (s.base v) with
    | none =>
      rw [htp] at hnr
      have hrt : s.base v = s.root :=
        (treeParent_eq_none_iff I (I.base_used v hv) (I.base_idem v)).mp htp
      exact absurd (by simp [hrt]) hnr
    | some p =>
      rw [htp] at hnr
      obtain ⟨rank, hrank⟩ := I.exists_rank
      obtain ⟨hpu, _, _⟩ := treeParent_some I hrank (I.base_used v hv) (I.base_idem v) htp
      have hnr' : s.root ∉ ancestors M s k p := fun h => hnr (List.mem_cons_of_mem _ h)
      simp [ancestors_length_of_not_root I k p hpu hnr']

theorem ancestors_root_mem [Fintype V] (I : StateInv M Req s) {v : V} (hv : s.used v) :
    s.root ∈ ancestors M s (Fintype.card V) v := by
  by_contra hnr
  have hlen := ancestors_length_of_not_root I (Fintype.card V) v hv hnr
  have hle := (ancestors_nodup I (Fintype.card V) hv).length_le_card
  omega

theorem ancestors_closed_of_root (I : StateInv M Req s) :
    ∀ (k : ℕ) (v : V), s.used v → s.root ∈ ancestors M s k v →
      ∀ x ∈ ancestors M s k v, ∀ p, treeParent M s x = some p → p ∈ ancestors M s k v
  | 0, v, hv, hrt, x, hx, p, hp => by
    simp only [ancestors, List.mem_singleton] at hrt hx
    rw [← hrt] at hx; subst hx
    have hnone : treeParent M s s.root = none :=
      (treeParent_eq_none_iff I I.root_used I.root_base).mpr rfl
    rw [hnone] at hp; cases hp
  | k + 1, v, hv, hrt, x, hx, p, hp => by
    unfold ancestors at hrt hx ⊢
    dsimp only at hrt hx ⊢
    cases htp : treeParent M s (s.base v) with
    | none =>
      rw [htp] at hx
      simp only [List.mem_singleton] at hx
      rw [hx, htp] at hp; cases hp
    | some q =>
      rw [htp] at hrt hx
      obtain ⟨rank, hrank⟩ := I.exists_rank
      obtain ⟨hqu, hqb, _⟩ := treeParent_some I hrank (I.base_used v hv) (I.base_idem v) htp
      have hrt' : s.root ∈ ancestors M s k q := by
        rcases List.mem_cons.mp hrt with heq | hmem
        · have : treeParent M s s.root = none :=
            (treeParent_eq_none_iff I I.root_used I.root_base).mpr rfl
          rw [← heq, this] at htp; cases htp
        · exact hmem
      rcases List.mem_cons.mp hx with rfl | hx'
      · rw [htp] at hp; cases hp
        refine List.mem_cons_of_mem _ ?_
        have hself := ancestors_self_mem (M := M) (s := s) k p
        rwa [hqb] at hself
      · exact List.mem_cons_of_mem _ (ancestors_closed_of_root I k q hqu hrt' x hx' p hp)

theorem ancestors_closed [Fintype V] (I : StateInv M Req s) {v x p : V} (hv : s.used v)
    (hx : x ∈ ancestors M s (Fintype.card V) v) (hp : treeParent M s x = some p) :
    p ∈ ancestors M s (Fintype.card V) v :=
  ancestors_closed_of_root I (Fintype.card V) v hv (ancestors_root_mem I hv) x hx p hp

/-- If `x` is in `ancestors v`, then every ancestor of `x` is in `ancestors v`. -/
theorem ancestors_subset_of_mem [Fintype V] (I : StateInv M Req s) {v x : V} (hv : s.used v)
    (hx : x ∈ ancestors M s (Fintype.card V) v) :
    ∀ k y, y ∈ ancestors M s k x → y ∈ ancestors M s (Fintype.card V) v := by
  obtain ⟨rank, hrank⟩ := I.exists_rank
  have hxinfo := ancestors_mem I hrank (Fintype.card V) v hv x hx
  intro k
  induction k generalizing x with
  | zero =>
    intro y hy
    simp only [ancestors, List.mem_singleton] at hy
    rw [hy, hxinfo.2.1]; exact hx
  | succ k ih =>
    intro y hy
    unfold ancestors at hy
    dsimp only at hy
    rw [hxinfo.2.1] at hy
    cases htp : treeParent M s x with
    | none =>
      rw [htp] at hy
      simp only [List.mem_singleton] at hy
      rw [hy]; exact hx
    | some p =>
      rw [htp] at hy
      rcases List.mem_cons.mp hy with rfl | hy'
      · exact hx
      · have hp : p ∈ ancestors M s (Fintype.card V) v := ancestors_closed I hv hx htp
        exact ih hp (ancestors_mem I hrank (Fintype.card V) v hv p hp) y hy'

/-- Equality of elements of equal rank in a strictly rank-decreasing list. -/
theorem eq_of_pairwise_rank {rank : V → ℕ} {l : List V}
    (hl : l.Pairwise (fun a c => rank c < rank a)) :
    ∀ a ∈ l, ∀ c ∈ l, rank a = rank c → a = c := by
  induction hl with
  | nil => intro a ha; cases ha
  | @cons hd tl hhd _ ih =>
    intro a ha c hc hrc
    rcases List.mem_cons.mp ha with rfl | ha'
    · rcases List.mem_cons.mp hc with rfl | hc'
      · rfl
      · exact absurd (hhd c hc') (by omega)
    · rcases List.mem_cons.mp hc with rfl | hc'
      · exact absurd (hhd a ha') (by omega)
      · exact ih a ha' c hc' hrc

/-- If `x ∈ ancestors v` has `rank b < rank x` where `b ∈ ancestors v`, and
`treeParent x = some p`, then `p = b ∨ rank b < rank p`. -/
theorem ancestors_step_ge_of_gt [Fintype V] (I : StateInv M Req s) {rank : V → ℕ}
    (hrank : ∀ b m p, s.used b → s.base b = b →
      M.mate b = some m → s.parent m = some p → rank (s.base p) < rank b)
    {v b x p : V} (hv : s.used v)
    (hb : b ∈ ancestors M s (Fintype.card V) v)
    (hx : x ∈ ancestors M s (Fintype.card V) v)
    (hlt : rank b < rank x) (hp : treeParent M s x = some p) :
    p = b ∨ rank b < rank p := by
  have hb_in_x : b ∈ ancestors M s (Fintype.card V) x := by
    suffices ∀ k u, s.used u → b ∈ ancestors M s k u → x ∈ ancestors M s k u →
        rank b < rank x → b ∈ ancestors M s (Fintype.card V) x from
      this (Fintype.card V) v hv hb hx hlt
    intro k
    induction k with
    | zero =>
      intro u _ hbu hxu hlt'
      simp only [ancestors, List.mem_singleton] at hbu hxu
      rw [hbu, ← hxu] at hlt'; exact absurd hlt' (lt_irrefl _)
    | succ k ih =>
      intro u hu hbu hxu hlt'
      unfold ancestors at hbu hxu
      dsimp only at hbu hxu
      cases htp : treeParent M s (s.base u) with
      | none =>
        rw [htp] at hbu hxu
        simp only [List.mem_singleton] at hbu hxu
        rw [hbu, ← hxu] at hlt'; exact absurd hlt' (lt_irrefl _)
      | some q =>
        rw [htp] at hbu hxu
        obtain ⟨hqu, hqb, _⟩ := treeParent_some I hrank (I.base_used u hu) (I.base_idem u) htp
        rcases List.mem_cons.mp hxu with rfl | hx'
        · have hbx : s.base u ∈ ancestors M s (Fintype.card V) (s.base u) := by
            have := ancestors_self_mem (M := M) (s := s) (Fintype.card V) (s.base u)
            rwa [I.base_idem] at this
          exact ancestors_subset_of_mem I (I.base_used u hu) hbx (k + 1) b
            (by unfold ancestors; dsimp only; rw [I.base_idem, htp]; exact hbu)
        · rcases List.mem_cons.mp hbu with rfl | hb'
          · have h3 := (ancestors_mem I hrank k q hqu x hx').2.2
            rw [hqb] at h3
            omega
          · exact ih q hqu hb' hx' hlt'
  have hxb := (ancestors_mem I hrank (Fintype.card V) v hv x hx)
  have hpos : 0 < Fintype.card V := Fintype.card_pos_iff.mpr ⟨x⟩
  obtain ⟨k, hk⟩ := Nat.exists_eq_succ_of_ne_zero hpos.ne'
  rw [hk] at hb_in_x
  simp only [ancestors, hxb.2.1, hp] at hb_in_x
  rcases List.mem_cons.mp hb_in_x with rfl | hbp
  · exact absurd hlt (lt_irrefl _)
  · obtain ⟨hpu, hpb, _⟩ := treeParent_some I hrank hxb.1 hxb.2.1 hp
    have hle := (ancestors_mem I hrank k p hpu b hbp).2.2
    rw [hpb] at hle
    rcases eq_or_lt_of_le hle with heq | hgt
    · left
      have hpw := ancestors_pairwise I hrank (Fintype.card V) v hv
      have hpmem : p ∈ ancestors M s (Fintype.card V) v := ancestors_closed I hv hx hp
      exact eq_of_pairwise_rank hpw p hpmem b hb heq.symm
    · exact Or.inr hgt

/-- Key specification of `lca M s v w`: `b₀ = lca M s v w` lies on both
ancestor chains, and the strict branches `{x ∈ ancV | rank b₀ < rank x}`
and `{x ∈ ancW | rank b₀ < rank x}` are disjoint from each other's full
ancestor chains. -/
theorem lca_spec [Fintype V] (I : StateInv M Req s) {rank : V → ℕ}
    (hrank : ∀ b m p, s.used b → s.base b = b →
      M.mate b = some m → s.parent m = some p → rank (s.base p) < rank b)
    {v w : V} (hv : s.used v) (hw : s.used w) :
    let b₀ := lca M s v w
    let ancV := ancestors M s (Fintype.card V) v
    let ancW := ancestors M s (Fintype.card V) w
    b₀ ∈ ancV ∧ b₀ ∈ ancW ∧ s.used b₀ ∧ s.base b₀ = b₀ ∧
    (∀ x ∈ ancW, rank b₀ < rank x → x ∉ ancV) ∧
    (∀ x ∈ ancV, rank b₀ < rank x → x ∉ ancW) := by
  intro b₀ ancV ancW
  let pred : V → Bool := fun x => decide (x ∈ ancV)
  have hex : ∃ y ∈ ancW, pred y = true :=
    ⟨s.root, ancestors_root_mem I hw, decide_eq_true (ancestors_root_mem I hv)⟩
  obtain ⟨y, hy⟩ : ∃ y, ancW.find? pred = some y := by
    cases hf : ancW.find? pred with
    | none =>
      obtain ⟨z, hzW, hzV⟩ := hex
      exact absurd (List.find?_eq_none.mp hf z hzW) (by simp [hzV])
    | some y => exact ⟨y, rfl⟩
  have hb0_eq : b₀ = y := by simp [b₀, lca, ancV, ancW, pred, hy]
  have hy_in_W : y ∈ ancW := List.mem_of_find?_eq_some hy
  have hy_in_V : y ∈ ancV := of_decide_eq_true (show pred y = true from List.find?_some hy)
  have hy_first : ∀ z, ancW.Pairwise (fun a c => rank c < rank a) →
      z ∈ ancW → rank y < rank z → z ∉ ancV := by
    intro z hpw hzW hlt hzV
    have hspec : ∀ l : List V, l.Pairwise (fun a c => rank c < rank a) →
        l.find? pred = some y → ∀ z ∈ l, rank y < rank z → z ∉ ancV := by
      intro l hl hf
      induction hl with
      | nil => simp at hf
      | @cons hd tl hhd _ ih =>
        intro z hz hlt' hzV'
        simp only [List.find?_cons] at hf
        cases hdec : pred hd with
        | true =>
          rw [hdec] at hf; cases hf
          rcases List.mem_cons.mp hz with rfl | hztl
          · exact lt_irrefl _ hlt'
          · exact absurd (hhd z hztl) (by omega)
        | false =>
          rw [hdec] at hf
          rcases List.mem_cons.mp hz with rfl | hztl
          · exact absurd (decide_eq_true hzV') (by simp [pred] at hdec; simp [hdec])
          · exact ih hf z hztl hlt' hzV'
    exact hspec ancW hpw hy z hzW hlt hzV
  have hpwW := ancestors_pairwise I hrank (Fintype.card V) w hw
  have hinfo := ancestors_mem I hrank (Fintype.card V) v hv y hy_in_V
  rw [hb0_eq]
  refine ⟨hy_in_V, hy_in_W, hinfo.1, hinfo.2.1, ?_, ?_⟩
  · intro x hxW hlt
    exact hy_first x hpwW hxW hlt
  · intro x hxV hlt hxW
    exact hy_first x hpwW hxW hlt hxV

/-! ## Chains stay inside `ancestors` -/

theorem chain_in_ancestors [Fintype V] (I : StateInv M Req s)
    {u m : V} {p : List (V × V)} (hu : s.used u) (hm : M.mate u = some m) (hch : Chain M s m p) :
    (∀ x ∈ verts p, s.used x → s.base x ∈ ancestors M s (Fintype.card V) u) ∧
    (∀ x ∈ verts p, ¬s.used x → ∃ b ∈ ancestors M s (Fintype.card V) u, M.mate b = some x) := by
  induction hch generalizing u with
  | @root m pv hpv hfree =>
    have hstep : s.base pv ∈ ancestors M s (Fintype.card V) u := by
      by_cases hub : u = s.base u
      · have htp : treeParent M s (s.base u) = some (s.base pv) := by
          unfold treeParent; rw [← hub, hm]; dsimp only; rw [hpv]; rfl
        exact ancestors_closed I hu (ancestors_self_mem _ u) htp
      · have hmu := I.blossom_mate_used hu hub hm
        rw [I.blossom_parent_same m pv hmu hpv, I.blossom_matched u m hub hm]
        exact ancestors_self_mem _ u
    constructor
    · intro x hx hxu
      simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at hx
      rcases hx with hx | hx
      · rw [hx]; exact hstep
      · rw [hx] at hxu ⊢
        by_cases hub : u = s.base u
        · exact absurd hxu (I.base_mate_inner u hu hub.symm m hm).1
        · rw [I.blossom_matched u m hub hm]; exact ancestors_self_mem _ u
    · intro x hx hnx
      simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at hx
      rcases hx with hx | hx
      · rw [hx] at hnx; exact absurd (I.parent_used m pv hpv) hnx
      · rw [hx] at hnx ⊢
        have hub : u = s.base u := by
          by_contra hne
          exact hnx (I.blossom_mate_used hu hne hm)
        exact ⟨s.base u, ancestors_self_mem _ u, by rwa [← hub]⟩
  | @step m pv next rest hpv hmpv hrest ih =>
    have hpvu : s.used pv := I.parent_used m pv hpv
    have hstep : s.base pv ∈ ancestors M s (Fintype.card V) u := by
      by_cases hub : u = s.base u
      · have htp : treeParent M s (s.base u) = some (s.base pv) := by
          unfold treeParent; rw [← hub, hm]; dsimp only; rw [hpv]; rfl
        exact ancestors_closed I hu (ancestors_self_mem _ u) htp
      · have hmu := I.blossom_mate_used hu hub hm
        rw [I.blossom_parent_same m pv hmu hpv, I.blossom_matched u m hub hm]
        exact ancestors_self_mem _ u
    obtain ⟨ih1, ih2⟩ := ih hpvu hmpv
    have hsub : ∀ y ∈ ancestors M s (Fintype.card V) pv, y ∈ ancestors M s (Fintype.card V) u := by
      intro y hy
      exact ancestors_subset_of_mem I hu hstep (Fintype.card V) y
        (by rwa [ancestors_eq_of_base _ (I.base_idem pv)])
    constructor
    · intro x hx hxu
      rw [verts_append, List.mem_append] at hx
      rcases hx with hx | hx
      · exact hsub _ (ih1 x hx hxu)
      · simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at hx
        rcases hx with hx | hx
        · rw [hx]; exact hstep
        · rw [hx] at hxu ⊢
          by_cases hub : u = s.base u
          · exact absurd hxu (I.base_mate_inner u hu hub.symm m hm).1
          · rw [I.blossom_matched u m hub hm]; exact ancestors_self_mem _ u
    · intro x hx hnx
      rw [verts_append, List.mem_append] at hx
      rcases hx with hx | hx
      · obtain ⟨b, hb, hbm⟩ := ih2 x hx hnx
        exact ⟨b, hsub b hb, hbm⟩
      · simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at hx
        rcases hx with hx | hx
        · rw [hx] at hnx; exact absurd hpvu hnx
        · rw [hx] at hnx ⊢
          have hub : u = s.base u := by
            by_contra hne
            exact hnx (I.blossom_mate_used hu hne hm)
          exact ⟨s.base u, ancestors_self_mem _ u, by rwa [← hub]⟩

/-! ## Characterization of `markPathLoop` -/

/-- Specification record for the sequence `seq` of `(x_i, y_i)` steps executed
by `markPathLoop M s.base b₀ k v child par bl`. -/
structure MarkSpec [Fintype V] (M : Matching G) (s : State V) (rank : V → ℕ)
    (b₀ v child : V) (par par' : V → Option V) (bl bl' : V → Prop)
    (seq : List (V × V)) : Prop where
  nodup : (verts seq).Nodup
  mem_used : ∀ q ∈ seq, s.used q.1
  mem_mate : ∀ q ∈ seq, M.mate q.1 = some q.2
  mem_base : ∀ q ∈ seq,
    s.base q.1 ∈ ancestors M s (Fintype.card V) v ∧ rank b₀ < rank (s.base q.1)
  mem_snd_base : ∀ q ∈ seq,
    (s.used q.2 → s.base q.2 ∈ ancestors M s (Fintype.card V) v ∧ rank b₀ < rank (s.base q.2)) ∧
    (¬s.used q.2 → q.1 = s.base q.1)
  step_parent : ∀ i (hi : i + 1 < seq.length),
    s.parent (seq[i]'(by omega)).2 = some (seq[i + 1]'hi).1
  head_eq : ∀ hne : seq ≠ [], (seq.head hne).1 = v
  par'_head : ∀ hne : seq ≠ [], par' (seq.head hne).1 = some child
  par'_step : ∀ i (hi : i + 1 < seq.length),
    par' (seq[i + 1]'hi).1 = some (seq[i]'(by omega)).2
  par'_other : ∀ z, z ∉ seq.map Prod.fst → par' z = par z
  seq_empty_iff : seq = [] ↔ s.base v = b₀
  bl'_iff : ∀ z, bl' z ↔ bl z ∨
    (z ∈ ancestors M s (Fintype.card V) v ∧ rank b₀ < rank z) ∨
    ∃ b' ∈ ancestors M s (Fintype.card V) v, rank b₀ < rank b' ∧ M.mate b' = some z
  inner_in_seq : ∀ b' ∈ ancestors M s (Fintype.card V) v, rank b₀ < rank b' →
    ∀ y, M.mate b' = some y → (b', y) ∈ seq

/-- `markPathLoop` terminates cleanly on any outer vertex `v` with chain `p`
whose ancestor chain contains `b₀`, by direct induction on `Chain M s m p`.
Also records `verts seq ⊆ v :: verts p` and `∀ q ∈ p, q.2 ∉ seq.map Prod.fst`. -/
theorem markPathLoop_spec_aux [Fintype V] (I : StateInv M Req s) {rank : V → ℕ}
    (hrank : ∀ b m p, s.used b → s.base b = b →
      M.mate b = some m → s.parent m = some p → rank (s.base p) < rank b)
    {b₀ : V} {m : V} {p : List (V × V)} (hch : Chain M s m p) :
    ∀ (k : ℕ) (v child : V) (par : V → Option V) (bl : V → Prop),
      s.used v → M.mate v = some m → (verts p).Nodup → v ∉ verts p →
      p.length ≤ k →
      b₀ ∈ ancestors M s (Fintype.card V) v →
      (∀ q ∈ p, par q.2 = s.parent q.2) →
      let res := markPathLoop M s.base b₀ k v child par bl
      ∃ seq : List (V × V),
        MarkSpec M s rank b₀ v child par res.1 bl res.2 seq ∧
        (∀ x ∈ verts seq, x = v ∨ x ∈ verts p) ∧
        (∀ q ∈ p, q.2 ∉ seq.map Prod.fst) := by
  induction hch with
  | @root m pv hpv hfree =>
    intro k v child par bl hv hm hnd hvnp hlen hb0 hpar
    have hpos : 0 < k := by simp at hlen; omega
    obtain ⟨k', rfl⟩ := Nat.exists_eq_succ_of_ne_zero hpos.ne'
    by_cases hbase : s.base v = b₀
    · have hres : markPathLoop M s.base b₀ (k' + 1) v child par bl = (par, bl) := by
        simp [markPathLoop, hbase]
      rw [hres]
      refine ⟨[], ⟨by simp, by simp, by simp, by simp, by simp,
        fun i hi => by simp at hi, fun h => absurd rfl h, fun h => absurd rfl h,
        fun i hi => by simp at hi, fun _ _ => rfl, by simp [hbase], ?_, ?_⟩,
        by simp, by simp⟩
      · intro z
        constructor
        · intro h; exact Or.inl h
        · rintro (h | ⟨hz, hlt⟩ | ⟨b', hb', hlt, _⟩)
          · exact h
          · have hle := (ancestors_mem I hrank _ v hv z hz).2.2
            rw [hbase] at hle; omega
          · have hle := (ancestors_mem I hrank _ v hv b' hb').2.2
            rw [hbase] at hle; omega
      · intro b' hb' hlt
        have hle := (ancestors_mem I hrank _ v hv b' hb').2.2
        rw [hbase] at hle; omega
    · have hlt_v : rank b₀ < rank (s.base v) := by
        have hle := (ancestors_mem I hrank _ v hv b₀ hb0).2.2
        rcases eq_or_lt_of_le hle with heq | hlt
        · exact absurd (eq_of_pairwise_rank (ancestors_pairwise I hrank (Fintype.card V) v hv)
            (s.base v) (ancestors_self_mem _ v) b₀ hb0 heq.symm) hbase
        · exact hlt
      have hm_snd : (s.used m → s.base m ∈ ancestors M s (Fintype.card V) v ∧ rank b₀ < rank (s.base m)) ∧
          (¬s.used m → v = s.base v) := by
        constructor
        · intro hmu
          by_cases hub : v = s.base v
          · exact absurd hmu (I.base_mate_inner v hv hub.symm m hm).1
          · rw [I.blossom_matched v m hub hm]; exact ⟨ancestors_self_mem _ v, hlt_v⟩
        · intro hnmu
          by_contra hne; exact hnmu (I.blossom_mate_used hv hne hm)
      have hpar_m : par m = s.parent m := hpar (pv, m) (by simp)
      have hpv_rt : pv = s.root := I.used_free_eq_root pv (I.parent_used m pv hpv) hfree
      have hstep_b : s.base pv = s.root := by rw [hpv_rt, I.root_base]
      have hb0_rt : b₀ = s.root := by
        have hb0_info := ancestors_mem I hrank _ v hv b₀ hb0
        have hrt_in : s.root ∈ ancestors M s (Fintype.card V) b₀ :=
          ancestors_root_mem I hb0_info.1
        have hrt_min : rank s.root ≤ rank b₀ := by
          have h3 := (ancestors_mem I hrank _ b₀ hb0_info.1 s.root hrt_in).2.2
          rwa [hb0_info.2.1] at h3
        by_cases hub : v = s.base v
        · have htp : treeParent M s (s.base v) = some s.root := by
            unfold treeParent; rw [← hub, hm]; dsimp only; rw [hpv, Option.map_some, hstep_b]
          rcases ancestors_step_ge_of_gt I hrank hv hb0 (ancestors_self_mem _ v) hlt_v htp with h | h
          · exact h.symm
          · omega
        · have hmu := I.blossom_mate_used hv hub hm
          have hbm := I.blossom_matched v m hub hm
          have hbp := I.blossom_parent_same m pv hmu hpv
          rw [hstep_b] at hbp
          have hvrt : s.base v = s.root := by rw [← hbm, ← hbp]
          rw [hvrt] at hlt_v; omega
      have hub : v = s.base v := by
        by_contra hne
        have hmu := I.blossom_mate_used hv hne hm
        have hbm := I.blossom_matched v m hne hm
        have hbp := I.blossom_parent_same m pv hmu hpv
        rw [hstep_b] at hbp
        exact hbase (by rw [← hbm, ← hbp, hb0_rt])
      have htp_v : treeParent M s (s.base v) = some s.root := by
        unfold treeParent; rw [← hub, hm]; dsimp only; rw [hpv, Option.map_some, hstep_b]
      have hanc_eq : ∀ z, z ∈ ancestors M s (Fintype.card V) v ∧ rank b₀ < rank z ↔ z = s.base v := by
        intro z
        constructor
        · rintro ⟨hz, hzlt⟩
          have hposV : 0 < Fintype.card V := Fintype.card_pos_iff.mpr ⟨v⟩
          obtain ⟨j, hj⟩ := Nat.exists_eq_succ_of_ne_zero hposV.ne'
          rw [hj] at hz
          simp only [ancestors, htp_v] at hz
          rcases List.mem_cons.mp hz with rfl | hz'
          · rfl
          · have h3 := (ancestors_mem I hrank j s.root I.root_used z hz').2.2
            rw [I.root_base, ← hb0_rt] at h3; omega
        · rintro rfl; exact ⟨ancestors_self_mem _ v, hlt_v⟩
      have hloop : markPathLoop M s.base b₀ (k' + 1) v child par bl =
          (Function.update par v (some child), fun x => bl x ∨ x = s.base v ∨ x = s.base m) := by
        unfold markPathLoop
        rw [ite_eq_right hbase, hm]; dsimp only; rw [hpar_m, hpv]; dsimp only
        cases k' with
        | zero => rfl
        | succ k'' =>
          unfold markPathLoop
          rw [ite_eq_left (hstep_b.trans hb0_rt.symm)]
      rw [hloop]
      have hbm_m : s.base m = m := I.base_of_not_used (I.base_mate_inner v hv hub.symm m hm).1
      refine ⟨[(v, m)], ⟨by simp [M.ne_of_mate hm], by simp [hv], by simp [hm],
        by simp [ancestors_self_mem, hlt_v], fun q hq => by rw [List.mem_singleton] at hq; subst hq; exact hm_snd,
        fun i hi => by simp at hi, by simp, by simp, fun i hi => by simp at hi,
        fun z hz => by
          simp only [List.map_cons, List.map_nil, List.mem_singleton] at hz
          exact Function.update_of_ne hz _ par,
        by simp [hbase], ?_, ?_⟩, ?_, ?_⟩
      · intro z
        rw [hbm_m]
        constructor
        · rintro (h | rfl | rfl)
          · exact Or.inl h
          · exact Or.inr (Or.inl ⟨ancestors_self_mem _ v, hlt_v⟩)
          · exact Or.inr (Or.inr ⟨s.base v, ancestors_self_mem _ v, hlt_v, by rwa [← hub]⟩)
        · rintro (h | hz | ⟨b', hb', hlt', hbm'⟩)
          · exact Or.inl h
          · exact Or.inr (Or.inl ((hanc_eq z).mp hz))
          · have hb'eq : b' = s.base v := (hanc_eq b').mp ⟨hb', hlt'⟩
            rw [hb'eq, ← hub, hm] at hbm'; cases hbm'
            exact Or.inr (Or.inr rfl)
      · intro b' hb' hlt' y hy
        have hb'eq : b' = s.base v := (hanc_eq b').mp ⟨hb', hlt'⟩
        rw [hb'eq, ← hub] at hy ⊢
        rw [hm] at hy; cases hy
        simp
      · intro x hx
        simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at hx
        rcases hx with rfl | rfl
        · exact Or.inl rfl
        · exact Or.inr (by simp)
      · intro q hq
        rw [List.mem_singleton] at hq; subst hq
        simp [M.ne_of_mate hm |>.symm]
  | @step m pv next p' hpv hmpv hp' ih =>
    intro k v child par bl hv hm hnd hvnp hlen hb0 hpar
    have hpos : 0 < k := by simp at hlen; omega
    obtain ⟨k', rfl⟩ := Nat.exists_eq_succ_of_ne_zero hpos.ne'
    by_cases hbase : s.base v = b₀
    · have hres : markPathLoop M s.base b₀ (k' + 1) v child par bl = (par, bl) := by
        simp [markPathLoop, hbase]
      rw [hres]
      refine ⟨[], ⟨by simp, by simp, by simp, by simp, by simp,
        fun i hi => by simp at hi, fun h => absurd rfl h, fun h => absurd rfl h,
        fun i hi => by simp at hi, fun _ _ => rfl, by simp [hbase], ?_, ?_⟩,
        by simp, by simp⟩
      · intro z
        constructor
        · intro h; exact Or.inl h
        · rintro (h | ⟨hz, hlt⟩ | ⟨b', hb', hlt, _⟩)
          · exact h
          · have hle := (ancestors_mem I hrank _ v hv z hz).2.2
            rw [hbase] at hle; omega
          · have hle := (ancestors_mem I hrank _ v hv b' hb').2.2
            rw [hbase] at hle; omega
      · intro b' hb' hlt
        have hle := (ancestors_mem I hrank _ v hv b' hb').2.2
        rw [hbase] at hle; omega
    · have hlt_v : rank b₀ < rank (s.base v) := by
        have hle := (ancestors_mem I hrank _ v hv b₀ hb0).2.2
        rcases eq_or_lt_of_le hle with heq | hlt
        · exact absurd (eq_of_pairwise_rank (ancestors_pairwise I hrank (Fintype.card V) v hv)
            (s.base v) (ancestors_self_mem _ v) b₀ hb0 heq.symm) hbase
        · exact hlt
      have hm_snd : (s.used m → s.base m ∈ ancestors M s (Fintype.card V) v ∧ rank b₀ < rank (s.base m)) ∧
          (¬s.used m → v = s.base v) := by
        constructor
        · intro hmu
          by_cases hub : v = s.base v
          · exact absurd hmu (I.base_mate_inner v hv hub.symm m hm).1
          · rw [I.blossom_matched v m hub hm]; exact ⟨ancestors_self_mem _ v, hlt_v⟩
        · intro hnmu
          by_contra hne; exact hnmu (I.blossom_mate_used hv hne hm)
      have hpar_m : par m = s.parent m := hpar (pv, m) (by simp)
      have hpvu : s.used pv := I.parent_used m pv hpv
      have hlen' : p'.length ≤ k' := by simp at hlen; omega
      rw [verts_append] at hnd hvnp
      obtain ⟨hnd', _, hdisj⟩ := List.nodup_append.mp hnd
      have hpvnp : pv ∉ verts p' := fun h => hdisj pv h pv (by simp) rfl
      have hvm : v ≠ m := M.ne_of_mate hm
      have hv_ne_pv : v ≠ pv := fun e => hvnp (by simp [e])
      have hv_notin_p' : v ∉ verts p' := fun h => hvnp (List.mem_append_left _ h)
      have hm_notin_p' : m ∉ verts p' := fun h => hdisj m h m (by simp) rfl
      have hstep_base : s.base pv = s.base v ∨ treeParent M s (s.base v) = some (s.base pv) := by
        by_cases hub : v = s.base v
        · right; unfold treeParent; rw [← hub, hm]; dsimp only; rw [hpv]; rfl
        · left
          have hmu := I.blossom_mate_used hv hub hm
          rw [I.blossom_parent_same m pv hmu hpv, I.blossom_matched v m hub hm]
      have hb0_pv : b₀ ∈ ancestors M s (Fintype.card V) pv := by
        rcases hstep_base with hsame | htp
        · rwa [ancestors_eq_of_base _ hsame]
        · have hge := ancestors_step_ge_of_gt I hrank hv hb0 (ancestors_self_mem _ v) hlt_v htp
          rcases hge with heq | hgt
          · rw [← heq]; exact ancestors_self_mem _ pv
          · have hposV : 0 < Fintype.card V := Fintype.card_pos_iff.mpr ⟨v⟩
            obtain ⟨j, hj⟩ := Nat.exists_eq_succ_of_ne_zero hposV.ne'
            have hb0' := hb0
            rw [hj] at hb0'
            simp only [ancestors, htp] at hb0'
            rcases List.mem_cons.mp hb0' with rfl | hb0_tl
            · exact absurd hlt_v (lt_irrefl _)
            · exact ancestors_subset_of_mem I hpvu (ancestors_self_mem (M := M) (s := s) _ pv) j b₀ hb0_tl
      have hanc_sub : ∀ x ∈ ancestors M s (Fintype.card V) pv, x ∈ ancestors M s (Fintype.card V) v := by
        intro x hx
        have hmem_pv : s.base pv ∈ ancestors M s (Fintype.card V) v := by
          rcases hstep_base with hsame | htp
          · rw [hsame]; exact ancestors_self_mem _ v
          · exact ancestors_closed I hv (ancestors_self_mem _ v) htp
        exact ancestors_subset_of_mem I hv hmem_pv (Fintype.card V) x
          (by rwa [ancestors_eq_of_base _ (I.base_idem pv)])
      have hanc_split : ∀ x, (x ∈ ancestors M s (Fintype.card V) v ∧ rank b₀ < rank x) ↔
          (x ∈ ancestors M s (Fintype.card V) pv ∧ rank b₀ < rank x) ∨
          (v = s.base v ∧ x = s.base v) := by
        intro x
        constructor
        · rintro ⟨hx, hlt⟩
          rcases hstep_base with hsame | htp
          · exact Or.inl ⟨by rwa [ancestors_eq_of_base _ hsame], hlt⟩
          · by_cases hxv : x = s.base v
            · by_cases hub : v = s.base v
              · exact Or.inr ⟨hub, hxv⟩
              · have hmu := I.blossom_mate_used hv hub hm
                have hsame : s.base pv = s.base v := by
                  rw [I.blossom_parent_same m pv hmu hpv, I.blossom_matched v m hub hm]
                exact Or.inl ⟨by rwa [ancestors_eq_of_base _ hsame], hlt⟩
            · left
              refine ⟨?_, hlt⟩
              have hposV : 0 < Fintype.card V := Fintype.card_pos_iff.mpr ⟨v⟩
              obtain ⟨j, hj⟩ := Nat.exists_eq_succ_of_ne_zero hposV.ne'
              rw [hj] at hx
              simp only [ancestors, htp] at hx
              rcases List.mem_cons.mp hx with rfl | hx_tl
              · exact absurd rfl hxv
              · exact ancestors_subset_of_mem I hpvu (ancestors_self_mem (M := M) (s := s) _ pv) j x hx_tl
        · rintro (⟨hx, hlt⟩ | ⟨_, rfl⟩)
          · exact ⟨hanc_sub x hx, hlt⟩
          · exact ⟨ancestors_self_mem _ v, hlt_v⟩
      let par1 := Function.update par v (some child)
      let bl1 : V → Prop := fun x => bl x ∨ x = s.base v ∨ x = s.base m
      have hpar1 : ∀ q' ∈ p', par1 q'.2 = s.parent q'.2 := by
        intro q' hq'
        have hne : q'.2 ≠ v := fun e => hv_notin_p' (e ▸ snd_mem_verts hq')
        simp only [par1, Function.update_of_ne hne]
        exact hpar q' (List.mem_append_left _ hq')
      have hstep_loop : markPathLoop M s.base b₀ (k' + 1) v child par bl =
          markPathLoop M s.base b₀ k' pv m par1 bl1 := by
        conv_lhs => unfold markPathLoop
        rw [ite_eq_right hbase, hm]; dsimp only; rw [hpar_m, hpv]
      rw [hstep_loop]
      obtain ⟨seq', sp', hsub', hnotfst'⟩ :=
        ih k' pv m par1 bl1 hpvu hmpv hnd' hpvnp hlen' hb0_pv hpar1
      have hv_not_seq' : v ∉ verts seq' := fun h => by
        rcases hsub' v h with e | e
        · exact hv_ne_pv e
        · exact hv_notin_p' e
      have hm_not_seq' : m ∉ verts seq' := fun h => by
        rcases hsub' m h with e | e
        · exact (I.parent_adj m pv hpv).1.ne e
        · exact hm_notin_p' e
      have hv_not_fst : v ∉ seq'.map Prod.fst := fun h => by
        obtain ⟨q', hq', rfl⟩ := List.mem_map.mp h
        exact hv_not_seq' (mem_verts_iff.mpr ⟨q', hq', Or.inl rfl⟩)
      have hm_not_fst : m ∉ seq'.map Prod.fst := fun h => by
        obtain ⟨q', hq', rfl⟩ := List.mem_map.mp h
        exact hm_not_seq' (mem_verts_iff.mpr ⟨q', hq', Or.inl rfl⟩)
      refine ⟨(v, m) :: seq', ⟨?_, ?_, ?_, ?_, ?_, ?_, by simp, ?_, ?_, ?_, by simp [hbase], ?_, ?_⟩, ?_, ?_⟩
      · rw [verts_cons]
        exact List.nodup_cons.mpr ⟨fun h => by
          rcases List.mem_cons.mp h with e | e
          · exact hvm e
          · exact hv_not_seq' e, List.nodup_cons.mpr ⟨hm_not_seq', sp'.nodup⟩⟩
      · intro q' hq'
        rcases List.mem_cons.mp hq' with rfl | hq'
        · exact hv
        · exact sp'.mem_used q' hq'
      · intro q' hq'
        rcases List.mem_cons.mp hq' with rfl | hq'
        · exact hm
        · exact sp'.mem_mate q' hq'
      · intro q' hq'
        rcases List.mem_cons.mp hq' with rfl | hq'
        · exact ⟨ancestors_self_mem _ v, hlt_v⟩
        · exact ⟨hanc_sub _ (sp'.mem_base q' hq').1, (sp'.mem_base q' hq').2⟩
      · intro q' hq'
        rcases List.mem_cons.mp hq' with rfl | hq'
        · exact hm_snd
        · exact ⟨fun h => ⟨hanc_sub _ ((sp'.mem_snd_base q' hq').1 h).1, ((sp'.mem_snd_base q' hq').1 h).2⟩,
            (sp'.mem_snd_base q' hq').2⟩
      · intro i hi
        cases i with
        | zero =>
          simp only [List.getElem_cons_zero, List.getElem_cons_succ]
          have hne' : seq' ≠ [] := by
            intro he; subst he; simp at hi
          have h0 : (seq'[0]'(by simp at hi; omega)).1 = pv := by
            rw [← List.head_eq_getElem_zero hne']; exact sp'.head_eq hne'
          rw [h0]; exact hpv
        | succ j =>
          simp only [List.getElem_cons_succ]
          exact sp'.step_parent j (by simp at hi; omega)
      · intro _
        simp only [List.head_cons]
        rw [sp'.par'_other v hv_not_fst]
        simp [par1]
      · intro i hi
        cases i with
        | zero =>
          simp only [List.getElem_cons_zero, List.getElem_cons_succ]
          have hne' : seq' ≠ [] := by
            intro he; subst he; simp at hi
          have h0 : (seq'[0]'(by simp at hi; omega)).1 = (seq'.head hne').1 :=
            (List.head_eq_getElem_zero hne').symm ▸ rfl
          rw [h0]; exact sp'.par'_head hne'
        | succ j =>
          simp only [List.getElem_cons_succ]
          exact sp'.par'_step j (by simp at hi; omega)
      · intro z hz
        simp only [List.map_cons, List.mem_cons, not_or] at hz
        rw [sp'.par'_other z hz.2]
        exact Function.update_of_ne hz.1 _ par
      · intro z
        rw [sp'.bl'_iff z]
        simp only [bl1]
        constructor
        · rintro ((h | rfl | rfl) | ⟨hz, hlt⟩ | ⟨b', hb', hlt', hbm'⟩)
          · exact Or.inl h
          · exact Or.inr (Or.inl ⟨ancestors_self_mem _ v, hlt_v⟩)
          · by_cases hub : v = s.base v
            · have hbm_m : s.base m = m := I.base_of_not_used (I.base_mate_inner v hv hub.symm m hm).1
              rw [hbm_m]
              exact Or.inr (Or.inr ⟨s.base v, ancestors_self_mem _ v, hlt_v, by rwa [← hub]⟩)
            · rw [I.blossom_matched v m hub hm]
              exact Or.inr (Or.inl ⟨ancestors_self_mem _ v, hlt_v⟩)
          · exact Or.inr (Or.inl ⟨hanc_sub z hz, hlt⟩)
          · exact Or.inr (Or.inr ⟨b', hanc_sub b' hb', hlt', hbm'⟩)
        · rintro (h | hz | ⟨b', hb', hlt', hbm'⟩)
          · exact Or.inl (Or.inl h)
          · rcases (hanc_split z).mp hz with hz' | ⟨_, rfl⟩
            · exact Or.inr (Or.inl hz')
            · exact Or.inl (Or.inr (Or.inl rfl))
          · rcases (hanc_split b').mp ⟨hb', hlt'⟩ with hb'' | ⟨hub, rfl⟩
            · exact Or.inr (Or.inr ⟨b', hb''.1, hb''.2, hbm'⟩)
            · rw [← hub, hm] at hbm'; cases hbm'
              have hbm_m : s.base m = m := I.base_of_not_used (I.base_mate_inner v hv hub.symm m hm).1
              exact Or.inl (Or.inr (Or.inr hbm_m.symm))
      · intro b' hb' hlt' y hy
        rcases (hanc_split b').mp ⟨hb', hlt'⟩ with hb'' | ⟨hub, rfl⟩
        · exact List.mem_cons_of_mem _ (sp'.inner_in_seq b' hb''.1 hb''.2 y hy)
        · rw [← hub] at hy ⊢
          rw [hm] at hy; cases hy
          exact List.mem_cons_self
      · intro x hx
        rw [verts_cons] at hx
        rcases List.mem_cons.mp hx with rfl | hx
        · exact Or.inl rfl
        · rcases List.mem_cons.mp hx with rfl | hx
          · exact Or.inr (by rw [verts_append]; simp)
          · rcases hsub' x hx with rfl | hx'
            · exact Or.inr (by rw [verts_append]; simp)
            · exact Or.inr (by rw [verts_append]; exact List.mem_append_left _ hx')
      · intro q' hq'
        simp only [List.map_cons, List.mem_cons, not_or]
        rcases List.mem_append.mp hq' with hq' | hq'
        · exact ⟨fun e => hv_notin_p' (e ▸ snd_mem_verts hq'), hnotfst' q' hq'⟩
        · rw [List.mem_singleton] at hq'; subst hq'
          exact ⟨hvm.symm, hm_not_fst⟩

/-- Wrapper around `markPathLoop_spec_aux` that also handles `v = s.root`. -/
theorem markPath_spec [Fintype V] (I : StateInv M Req s) {rank : V → ℕ}
    (hrank : ∀ b m p, s.used b → s.base b = b →
      M.mate b = some m → s.parent m = some p → rank (s.base p) < rank b)
    {b₀ v child : V} {par : V → Option V} {bl : V → Prop}
    (hv : s.used v) (hb0 : b₀ ∈ ancestors M s (Fintype.card V) v)
    (hpar : ∀ x, s.used x → s.base x ∈ ancestors M s (Fintype.card V) v → par x = s.parent x)
    (hpar_in : ∀ x, ¬s.used x →
      (∃ b' ∈ ancestors M s (Fintype.card V) v, M.mate b' = some x) → par x = s.parent x) :
    let res := markPathLoop M s.base b₀ (Fintype.card V) v child par bl
    ∃ seq : List (V × V),
      MarkSpec M s rank b₀ v child par res.1 bl res.2 seq ∧
      (∀ m p, M.mate v = some m → Chain M s m p → ∀ q ∈ p, q.2 ∉ seq.map Prod.fst) := by
  by_cases hvr : v = s.root
  · subst hvr
    have hanc : ancestors M s (Fintype.card V) s.root = [s.root] := by
      have htp : treeParent M s s.root = none :=
        (treeParent_eq_none_iff I I.root_used I.root_base).mpr rfl
      cases hcard : Fintype.card V with
      | zero => simp [ancestors, I.root_base]
      | succ k => simp [ancestors, I.root_base, htp]
    rw [hanc, List.mem_singleton] at hb0
    subst hb0
    have hpos : 0 < Fintype.card V := Fintype.card_pos_iff.mpr ⟨s.root⟩
    obtain ⟨k, hk⟩ := Nat.exists_eq_succ_of_ne_zero hpos.ne'
    have hres : markPathLoop M s.base s.root (Fintype.card V) s.root child par bl = (par, bl) := by
      rw [hk]; simp [markPathLoop, I.root_base]
    rw [hres]
    refine ⟨[], ⟨by simp, by simp, by simp, by simp, by simp,
      fun i hi => by simp at hi, fun h => absurd rfl h, fun h => absurd rfl h,
      fun i hi => by simp at hi, fun _ _ => rfl, by simp [I.root_base], ?_, ?_⟩, by simp⟩
    · intro z
      rw [hanc]
      constructor
      · intro h; exact Or.inl h
      · rintro (h | ⟨hz, hlt⟩ | ⟨b', hb', hlt, _⟩)
        · exact h
        · rw [List.mem_singleton] at hz; subst hz; exact absurd hlt (lt_irrefl _)
        · rw [List.mem_singleton] at hb'; subst hb'; exact absurd hlt (lt_irrefl _)
    · intro b' hb' hlt
      rw [hanc, List.mem_singleton] at hb'
      subst hb'; exact absurd hlt (lt_irrefl _)
  · obtain ⟨m, p, hm, hch, hnd, hvnp⟩ := I.even_chain v hv hvr
    have hlen : p.length ≤ Fintype.card V := by
      have h1 := hnd.length_le_card
      rw [verts_length] at h1; omega
    have hpar_p : ∀ q ∈ p, par q.2 = s.parent q.2 := by
      intro q hq
      have hcin := chain_in_ancestors I hv hm hch
      have hq2 : q.2 ∈ verts p := snd_mem_verts hq
      by_cases hu : s.used q.2
      · exact hpar q.2 hu (hcin.1 q.2 hq2 hu)
      · exact hpar_in q.2 hu (hcin.2 q.2 hq2 hu)
    obtain ⟨seq, sp, _, hnotfst⟩ :=
      markPathLoop_spec_aux I hrank hch (Fintype.card V) v child par bl hv hm hnd hvnp hlen hb0 hpar_p
    refine ⟨seq, sp, fun m' p' hm' hch' => ?_⟩
    rw [hm] at hm'; cases hm'
    rw [hch'.det hch]
    exact hnotfst

/-! ## Reverse chain along a `MarkSpec` and splicing -/

/-- Index uniqueness for a `Nodup` vertex list of pairs. -/
theorem nodup_pairs_idx {l : List (V × V)} (hl : (verts l).Nodup) :
    ∀ (j k : ℕ) (hj : j < l.length) (hk : k < l.length),
      ((l[j]'hj).1 = (l[k]'hk).1 → j = k) ∧
      ((l[j]'hj).2 = (l[k]'hk).2 → j = k) ∧
      ((l[j]'hj).1 ≠ (l[k]'hk).2) := by
  induction l with
  | nil => intro j _ hj; cases hj
  | cons a tl ih =>
    rw [verts_cons] at hl
    obtain ⟨h1, hl'⟩ := List.nodup_cons.mp hl
    obtain ⟨h2, htl⟩ := List.nodup_cons.mp hl'
    have ha12 : a.1 ≠ a.2 := fun e => h1 (by simp [e])
    have ha1tl : a.1 ∉ verts tl := fun h => h1 (List.mem_cons_of_mem _ h)
    intro j k hj hk
    cases j with
    | zero =>
      cases k with
      | zero => exact ⟨fun _ => rfl, fun _ => rfl, ha12⟩
      | succ k' =>
        simp only [List.getElem_cons_zero, List.getElem_cons_succ]
        have hm1 : (tl[k']'(by simp at hk; omega)).1 ∈ verts tl :=
          mem_verts_iff.mpr ⟨_, List.getElem_mem _, Or.inl rfl⟩
        have hm2 : (tl[k']'(by simp at hk; omega)).2 ∈ verts tl :=
          mem_verts_iff.mpr ⟨_, List.getElem_mem _, Or.inr rfl⟩
        exact ⟨fun e => absurd (e ▸ hm1) ha1tl, fun e => absurd (e ▸ hm2) h2,
          fun e => ha1tl (e ▸ hm2)⟩
    | succ j' =>
      cases k with
      | zero =>
        simp only [List.getElem_cons_zero, List.getElem_cons_succ]
        have hm1 : (tl[j']'(by simp at hj; omega)).1 ∈ verts tl :=
          mem_verts_iff.mpr ⟨_, List.getElem_mem _, Or.inl rfl⟩
        have hm2 : (tl[j']'(by simp at hj; omega)).2 ∈ verts tl :=
          mem_verts_iff.mpr ⟨_, List.getElem_mem _, Or.inr rfl⟩
        exact ⟨fun e => absurd (e.symm ▸ hm1) ha1tl, fun e => absurd (e.symm ▸ hm2) h2,
          fun e => h2 (e ▸ hm1)⟩
      | succ k' =>
        simp only [List.getElem_cons_succ]
        obtain ⟨c1, c2, c3⟩ := ih htl j' k' (by simp at hj; omega) (by simp at hk; omega)
        exact ⟨fun e => congrArg Nat.succ (c1 e), fun e => congrArg Nat.succ (c2 e), c3⟩

/-- Builds the reversed chain `[(child, x₀), (y₀, x₁), ..., (y_{i-1}, x_i)]`
for index `i < seq.length`. -/
def revPrefix (child : V) (seq : List (V × V)) : ℕ → List (V × V)
  | 0 => match seq[0]? with
         | none => []
         | some q => [(child, q.1)]
  | i + 1 => match seq[i]?, seq[i + 1]? with
             | some qi, some qn => revPrefix child seq i ++ [(qi.2, qn.1)]
             | _, _ => revPrefix child seq i

theorem revPrefix_spec [Fintype V] {rank : V → ℕ} {b₀ v child : V}
    {par par' : V → Option V} {bl bl' : V → Prop} {seq : List (V × V)} {s' : State V}
    (sp : MarkSpec M s rank b₀ v child par par' bl bl' seq)
    (hpar' : ∀ x ∈ seq.map Prod.fst, s'.parent x = par' x)
    (p_child : List (V × V))
    (hpchild : (child = s.root ∧ p_child = [] ∧ M.mate child = none) ∨
               (∃ mc, M.mate child = some mc ∧ Chain M s' mc p_child ∧
                 (verts p_child).Nodup ∧ child ∉ verts p_child))
    (hdisj_child : child ∉ verts seq)
    (hdisj_p : ∀ x ∈ verts p_child, x ∉ verts seq) :
    ∀ i (hi : i < seq.length),
      let q := revPrefix child seq i
      Chain M s' (seq[i]'hi).1 (p_child ++ q) ∧
      (verts (p_child ++ q)).Nodup ∧
      (seq[i]'hi).2 ∉ verts (p_child ++ q) ∧
      (∀ z ∈ verts q, z = child ∨
        ∃ j, ∃ (_ : j ≤ i), z = (seq[j]'(by omega)).1 ∨ (j < i ∧ z = (seq[j]'(by omega)).2)) := by
  have hget_mem : ∀ j (hj : j < seq.length),
      (seq[j]'hj).1 ∈ verts seq ∧ (seq[j]'hj).2 ∈ verts seq := fun j hj =>
    ⟨mem_verts_iff.mpr ⟨seq[j]'hj, List.getElem_mem hj, Or.inl rfl⟩,
     mem_verts_iff.mpr ⟨seq[j]'hj, List.getElem_mem hj, Or.inr rfl⟩⟩
  have hnodup_idx := nodup_pairs_idx sp.nodup
  intro i
  induction i with
  | zero =>
    intro hi
    have hne : seq ≠ [] := by intro h; subst h; simp at hi
    have hq : revPrefix child seq 0 = [(child, (seq[0]'hi).1)] := by
      simp [revPrefix, List.getElem?_eq_getElem hi]
    have hpar_x0 : s'.parent (seq[0]'hi).1 = some child := by
      have hmem : (seq[0]'hi).1 ∈ seq.map Prod.fst :=
        List.mem_map.mpr ⟨seq[0]'hi, List.getElem_mem hi, rfl⟩
      rw [hpar' _ hmem]
      have hhd : (seq[0]'hi).1 = (seq.head hne).1 := by
        rw [List.head_eq_getElem_zero hne]
      rw [hhd]; exact sp.par'_head hne
    have hcx0 : child ≠ (seq[0]'hi).1 := fun e => hdisj_child (e ▸ (hget_mem 0 hi).1)
    have hcy0 : child ≠ (seq[0]'hi).2 := fun e => hdisj_child (e ▸ (hget_mem 0 hi).2)
    have hx0y0 : (seq[0]'hi).1 ≠ (seq[0]'hi).2 := (hnodup_idx 0 0 hi hi).2.2
    rw [hq]
    refine ⟨?_, ?_, ?_, ?_⟩
    · rcases hpchild with ⟨_, rfl, hfree⟩ | ⟨mc, hmc, hchc, _, _⟩
      · simp only [List.nil_append]; exact Chain.root hpar_x0 hfree
      · exact Chain.step hpar_x0 hmc hchc
    · rcases hpchild with ⟨_, rfl, _⟩ | ⟨_, _, _, hndp, hcn⟩
      · simp [hcx0]
      · rw [verts_append]
        refine List.nodup_append.mpr ⟨hndp, by simp [hcx0], ?_⟩
        intro a ha b hb
        simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at hb
        rcases hb with rfl | rfl
        · exact fun e => hcn (e ▸ ha)
        · exact fun e => hdisj_p a ha (e ▸ (hget_mem 0 hi).1)
    · rw [verts_append, List.mem_append]
      rintro (h | h)
      · exact hdisj_p _ h (hget_mem 0 hi).2
      · simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at h
        rcases h with h | h
        · exact hcy0 h.symm
        · exact hx0y0 h.symm
    · intro z hz
      simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at hz
      rcases hz with rfl | rfl
      · exact Or.inl rfl
      · exact Or.inr ⟨0, le_rfl, Or.inl rfl⟩
  | succ i ih =>
    intro hi
    have hi' : i < seq.length := by omega
    obtain ⟨hch_i, hnd_i, hyi_nin, hverts_i⟩ := ih hi'
    have hq : revPrefix child seq (i + 1) =
        revPrefix child seq i ++ [((seq[i]'hi').2, (seq[i + 1]'hi).1)] := by
      simp [revPrefix, List.getElem?_eq_getElem hi', List.getElem?_eq_getElem hi]
    have hpar_next : s'.parent (seq[i + 1]'hi).1 = some (seq[i]'hi').2 := by
      have hmem : (seq[i + 1]'hi).1 ∈ seq.map Prod.fst :=
        List.mem_map.mpr ⟨seq[i + 1]'hi, List.getElem_mem hi, rfl⟩
      rw [hpar' _ hmem]
      exact sp.par'_step i hi
    have hmate_yi : M.mate (seq[i]'hi').2 = some (seq[i]'hi').1 :=
      M.symm (sp.mem_mate _ (List.getElem_mem hi'))
    have hxn_nin : (seq[i + 1]'hi).1 ∉ verts (p_child ++ revPrefix child seq i) := by
      rw [verts_append, List.mem_append]
      rintro (h | h)
      · exact hdisj_p _ h (hget_mem (i + 1) hi).1
      · rcases hverts_i _ h with hc | ⟨j, hj, h1 | ⟨_, h2⟩⟩
        · exact hdisj_child (hc ▸ (hget_mem (i + 1) hi).1)
        · have := (hnodup_idx (i + 1) j hi (by omega)).1 h1; omega
        · exact (hnodup_idx (i + 1) j hi (by omega)).2.2 h2
    have hyn_nin : (seq[i + 1]'hi).2 ∉ verts (p_child ++ revPrefix child seq i) := by
      rw [verts_append, List.mem_append]
      rintro (h | h)
      · exact hdisj_p _ h (hget_mem (i + 1) hi).2
      · rcases hverts_i _ h with hc | ⟨j, hj, h1 | ⟨_, h2⟩⟩
        · exact hdisj_child (hc ▸ (hget_mem (i + 1) hi).2)
        · exact (hnodup_idx j (i + 1) (by omega) hi).2.2 h1.symm
        · have := (hnodup_idx (i + 1) j hi (by omega)).2.1 h2; omega
    have hyi_ne_xn : (seq[i]'hi').2 ≠ (seq[i + 1]'hi).1 :=
      fun e => (hnodup_idx (i + 1) i hi hi').2.2 e.symm
    have hyi_ne_yn : (seq[i]'hi').2 ≠ (seq[i + 1]'hi).2 := fun e => by
      have := (hnodup_idx i (i + 1) hi' hi).2.1 e; omega
    have hxn_ne_yn : (seq[i + 1]'hi).1 ≠ (seq[i + 1]'hi).2 :=
      (hnodup_idx (i + 1) (i + 1) hi hi).2.2
    rw [hq]; dsimp only; rw [← List.append_assoc]
    refine ⟨Chain.step hpar_next hmate_yi hch_i, ?_, ?_, ?_⟩
    · rw [verts_append]
      refine List.nodup_append.mpr ⟨hnd_i, by simp [hyi_ne_xn], ?_⟩
      intro a ha b hb
      simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at hb
      rcases hb with rfl | rfl
      · exact fun e => hyi_nin (e ▸ ha)
      · exact fun e => hxn_nin (e ▸ ha)
    · rw [verts_append, List.mem_append]
      rintro (h | h)
      · exact hyn_nin h
      · simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at h
        rcases h with h | h
        · exact hyi_ne_yn h.symm
        · exact hxn_ne_yn h.symm
    · intro z hz
      rw [verts_append, List.mem_append] at hz
      rcases hz with hz | hz
      · rcases hverts_i z hz with rfl | ⟨j, hj, h1 | ⟨hj', h2⟩⟩
        · exact Or.inl rfl
        · exact Or.inr ⟨j, by omega, Or.inl h1⟩
        · exact Or.inr ⟨j, by omega, Or.inr ⟨by omega, h2⟩⟩
      · simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at hz
        rcases hz with rfl | rfl
        · exact Or.inr ⟨i, by omega, Or.inr ⟨by omega, rfl⟩⟩
        · exact Or.inr ⟨i + 1, le_rfl, Or.inl rfl⟩

/-- Disjointness lemma for splicing: if a simple suffix `suf` of a `Chain`
in `s` ends at `u` (`M.mate u = some m`), starts from `seq[i].2`, and never
has any `.2` in `seq.map Prod.fst`, then neither `u` nor any vertex of `suf`
equals `seq[j].1` (`j ≤ i`) or `seq[j].2` (`j < i`). -/
theorem suffix_disjoint_of_markSpec [Fintype V] {rank : V → ℕ} {b₀ v child : V}
    {par par' : V → Option V} {bl bl' : V → Prop} {seq : List (V × V)}
    (sp : MarkSpec M s rank b₀ v child par par' bl bl' seq)
    {i : ℕ} (hi : i < seq.length)
    (suf : List (V × V)) (u m : V)
    (hm : M.mate u = some m)
    (hnd : (verts suf).Nodup)
    (hnotfst : ∀ q ∈ suf, q.2 ∉ seq.map Prod.fst)
    (hpar : ∀ q ∈ suf, s.parent q.2 = some q.1)
    (hlink : ∀ k (hk : k + 1 < suf.length), M.mate (suf[k]'(by omega)).2 = some (suf[k + 1]'hk).1)
    (hends : ∀ hne : suf ≠ [], (suf.head hne).1 = (seq[i]'hi).2 ∧ (suf.getLast hne).2 = m)
    (hemt : suf = [] → u = (seq[i]'hi).2) :
    (∀ j, (_ : j ≤ i) → u ≠ (seq[j]'(by omega)).1 ∧ (j < i → u ≠ (seq[j]'(by omega)).2)) ∧
    (∀ z ∈ verts suf, ∀ j, (_ : j ≤ i) →
      z ≠ (seq[j]'(by omega)).1 ∧ (j < i → z ≠ (seq[j]'(by omega)).2)) := by
  have hnodup_idx := nodup_pairs_idx sp.nodup
  have hsuf_idx := nodup_pairs_idx hnd
  have hno_fst_at : ∀ (k : ℕ) (hk : k < suf.length) (j : ℕ) (hj : j ≤ i),
      (suf[k]'hk).1 ≠ (seq[j]'(by omega)).1 := by
    intro k
    induction k with
    | zero =>
      intro hk j hj heq
      have hne : suf ≠ [] := by intro h; subst h; simp at hk
      have hhd : (suf[0]'hk).1 = (seq[i]'hi).2 := by
        rw [← List.head_eq_getElem_zero hne]; exact (hends hne).1
      rw [hhd] at heq
      exact (hnodup_idx j i (by omega) hi).2.2 heq.symm
    | succ k ih =>
      intro hk j hj heq
      have hk' : k < suf.length := by omega
      have hmate_k : M.mate (suf[k]'hk').2 = some (suf[k + 1]'hk).1 := hlink k hk
      rw [heq] at hmate_k
      have hsufk2 : (suf[k]'hk').2 = (seq[j]'(by omega)).2 :=
        M.mate_inj hmate_k (M.symm (sp.mem_mate _ (List.getElem_mem (by omega))))
      rcases eq_or_lt_of_le hj with rfl | hjlt
      · have hne : suf ≠ [] := by intro h; subst h; simp at hk
        have hhd : (suf[0]'(by omega)).1 = (seq[j]'hi).2 := by
          rw [← List.head_eq_getElem_zero hne]; exact (hends hne).1
        exact (hsuf_idx 0 k (by omega) hk').2.2 (hhd.trans hsufk2.symm)
      · have hpk := hpar _ (List.getElem_mem hk')
        rw [hsufk2, sp.step_parent j (by omega)] at hpk
        exact ih hk' (j + 1) (by omega) (Option.some.inj hpk).symm
  have hno_snd_fst : ∀ (k : ℕ) (hk : k < suf.length) (j : ℕ) (hj : j ≤ i),
      (suf[k]'hk).2 ≠ (seq[j]'(by omega)).1 := fun k hk j hj heq =>
    hnotfst _ (List.getElem_mem hk) (heq ▸ List.mem_map.mpr ⟨_, List.getElem_mem (by omega), rfl⟩)
  have hno_snd_snd : ∀ (k : ℕ) (hk : k < suf.length) (j : ℕ) (hj : j < i),
      (suf[k]'hk).2 ≠ (seq[j]'(by omega)).2 := by
    intro k hk j hj heq
    have hpk := hpar _ (List.getElem_mem hk)
    rw [heq, sp.step_parent j (by omega)] at hpk
    exact hno_fst_at k hk (j + 1) (by omega) (Option.some.inj hpk).symm
  have hno_fst_snd : ∀ (k : ℕ) (hk : k < suf.length) (j : ℕ) (hj : j < i),
      (suf[k]'hk).1 ≠ (seq[j]'(by omega)).2 := by
    intro k hk j hj heq
    cases k with
    | zero =>
      have hne : suf ≠ [] := by intro h; subst h; simp at hk
      have hhd : (suf[0]'hk).1 = (seq[i]'hi).2 := by
        rw [← List.head_eq_getElem_zero hne]; exact (hends hne).1
      rw [hhd] at heq
      have := (hnodup_idx i j hi (by omega)).2.1 heq; omega
    | succ k' =>
      have hmate := hlink k' hk
      rw [heq] at hmate
      have heq2 : (suf[k']'(by omega)).2 = (seq[j]'(by omega)).1 :=
        M.mate_inj hmate (sp.mem_mate _ (List.getElem_mem (by omega)))
      exact hno_snd_fst k' (by omega) j (by omega) heq2
  constructor
  · intro j hj
    constructor
    · intro heq
      by_cases hne : suf = []
      · rw [hemt hne] at heq
        exact (hnodup_idx j i (by omega) hi).2.2 heq.symm
      · have hpos : 0 < suf.length := List.length_pos_of_ne_nil hne
        have hlast_idx : suf.length - 1 < suf.length := by omega
        have hlast : (suf[suf.length - 1]'hlast_idx).2 = m := by
          rw [← List.getLast_eq_getElem hne]; exact (hends hne).2
        have hm' : M.mate m = some (seq[j]'(by omega)).1 := heq ▸ M.symm hm
        have hm_eq : m = (seq[j]'(by omega)).2 :=
          M.mate_inj hm' (M.symm (sp.mem_mate _ (List.getElem_mem (by omega))))
        rcases eq_or_lt_of_le hj with rfl | hjlt
        · have hhd : (suf[0]'hpos).1 = (seq[j]'hi).2 := by
            rw [← List.head_eq_getElem_zero hne]; exact (hends hne).1
          exact (hsuf_idx 0 (suf.length - 1) hpos hlast_idx).2.2 (hhd.trans (hm_eq.symm.trans hlast.symm))
        · exact hno_snd_snd (suf.length - 1) hlast_idx j hjlt (hlast.trans hm_eq)
    · intro hjlt heq
      by_cases hne : suf = []
      · rw [hemt hne] at heq
        have := (hnodup_idx i j hi (by omega)).2.1 heq; omega
      · have hpos : 0 < suf.length := List.length_pos_of_ne_nil hne
        have hlast_idx : suf.length - 1 < suf.length := by omega
        have hlast : (suf[suf.length - 1]'hlast_idx).2 = m := by
          rw [← List.getLast_eq_getElem hne]; exact (hends hne).2
        have hm' : M.mate m = some (seq[j]'(by omega)).2 := heq ▸ M.symm hm
        have hm_eq : m = (seq[j]'(by omega)).1 :=
          M.mate_inj hm' (sp.mem_mate _ (List.getElem_mem (by omega)))
        exact hno_snd_fst (suf.length - 1) hlast_idx j hj (hlast.trans hm_eq)
  · intro z hz j hj
    obtain ⟨q, hq, hzq⟩ := mem_verts_iff.mp hz
    obtain ⟨k, hk, rfl⟩ := List.getElem_of_mem hq
    rcases hzq with rfl | rfl
    · exact ⟨hno_fst_at k hk j hj, fun hjlt => hno_fst_snd k hk j hjlt⟩
    · exact ⟨hno_snd_fst k hk j hj, fun hjlt => hno_snd_snd k hk j hjlt⟩

/-- Splits a `Chain M s m p` at the last pair `q₀` whose `.2` satisfies `X`
(if any exists), recording the suffix `suf` and its ancestor/append properties. -/
theorem split_chain_at_hit [Fintype V] (I : StateInv M Req s) (X : V → Prop)
    {m : V} {p : List (V × V)} (hch : Chain M s m p) :
    ∀ (u : V), s.used u → M.mate u = some m → (verts p).Nodup → u ∉ verts p →
      (∀ q ∈ p, ¬X q.2) ∨
      ∃ (q₀ : V × V) (suf : List (V × V)),
        X q₀.2 ∧
        (∀ q ∈ suf, ¬X q.2) ∧
        (∀ z ∈ verts suf, z ∈ verts p) ∧
        (verts suf).Nodup ∧
        u ∉ verts suf ∧
        (∀ q ∈ suf, s.parent q.2 = some q.1) ∧
        (∀ k (hk : k + 1 < suf.length), M.mate (suf[k]'(by omega)).2 = some (suf[k + 1]'hk).1) ∧
        (∀ hne : suf ≠ [], (∃ y, M.mate q₀.2 = some y ∧ (suf.head hne).1 = y) ∧ (suf.getLast hne).2 = m) ∧
        (suf = [] → q₀.2 = m) ∧
        (s.used q₀.2 → s.base q₀.2 ∈ ancestors M s (Fintype.card V) u) ∧
        (s.used q₀.2 → ∀ z ∈ verts suf,
          (s.used z → s.base q₀.2 ∈ ancestors M s (Fintype.card V) z) ∧
          (¬s.used z → ∃ b', M.mate b' = some z ∧ s.base q₀.2 ∈ ancestors M s (Fintype.card V) b')) ∧
        (∀ (s' : State V) (p_new : List (V × V)),
          (∀ q ∈ suf, s'.parent q.2 = s.parent q.2) →
          Chain M s' q₀.2 p_new → Chain M s' m (p_new ++ suf)) := by
  classical
  induction hch with
  | @root m pv hpv hfree =>
    intro u hu hm hnd hunp
    by_cases hXm : X m
    · right
      refine ⟨(pv, m), [], hXm, by simp, by simp, by simp, by simp, by simp,
        fun k hk => by simp at hk, fun h => absurd rfl h, fun _ => rfl, ?_, by simp, ?_⟩
      · intro hmu
        exact (chain_in_ancestors I hu hm (Chain.root hpv hfree)).1 m (by simp) hmu
      · intro s' p_new _ hch'; simpa using hch'
    · left
      intro q hq; rw [List.mem_singleton] at hq; subst hq; exact hXm
  | @step m pv next p' hpv hmpv hp' ih =>
    intro u hu hm hnd hunp
    by_cases hXm : X m
    · right
      refine ⟨(pv, m), [], hXm, by simp, by simp, by simp, by simp, by simp,
        fun k hk => by simp at hk, fun h => absurd rfl h, fun _ => rfl, ?_, by simp, ?_⟩
      · intro hmu
        exact (chain_in_ancestors I hu hm (Chain.step hpv hmpv hp')).1 m
          (by rw [verts_append]; simp) hmu
      · intro s' p_new _ hch'; simpa using hch'
    · have hpvu : s.used pv := I.parent_used m pv hpv
      rw [verts_append] at hnd hunp
      obtain ⟨hnd', hnd2, hdisj⟩ := List.nodup_append.mp hnd
      have hpvnp : pv ∉ verts p' := fun h => hdisj pv h pv (by simp) rfl
      have hmnp : m ∉ verts p' := fun h => hdisj m h m (by simp) rfl
      have humn : u ∉ verts p' := fun h => hunp (List.mem_append_left _ h)
      have hupv : u ≠ pv := fun e => hunp (by simp [e])
      have hum : u ≠ m := M.ne_of_mate hm
      have hpvm : pv ≠ m := (I.parent_adj m pv hpv).1.ne'
      rcases ih pv hpvu hmpv hnd' hpvnp with hnone |
        ⟨q₀, suf', hXq0, hnsuf', hsub', hndsuf', hpv_nin, hparsuf', hlinksuf', hends', hemt',
         hanc_pv, hanc_suf', happ'⟩
      · left
        intro q hq
        rcases List.mem_append.mp hq with hq | hq
        · exact hnone q hq
        · rw [List.mem_singleton] at hq; subst hq; exact hXm
      · right
        have hstep_base : s.base pv ∈ ancestors M s (Fintype.card V) u := by
          by_cases hub : u = s.base u
          · have htp : treeParent M s (s.base u) = some (s.base pv) := by
              unfold treeParent; rw [← hub, hm]; dsimp only; rw [hpv]; rfl
            exact ancestors_closed I hu (ancestors_self_mem _ u) htp
          · have hmu := I.blossom_mate_used hu hub hm
            rw [I.blossom_parent_same m pv hmu hpv, I.blossom_matched u m hub hm]
            exact ancestors_self_mem _ u
        have hanc_u : s.used q₀.2 → s.base q₀.2 ∈ ancestors M s (Fintype.card V) u := fun hqu =>
          ancestors_subset_of_mem I hu hstep_base (Fintype.card V) (s.base q₀.2)
            (by rw [ancestors_eq_of_base _ (I.base_idem pv)]; exact hanc_pv hqu)
        refine ⟨q₀, suf' ++ [(pv, m)], hXq0, ?_, ?_, ?_, ?_, ?_, ?_, ?_,
          fun h => by simp at h, hanc_u, ?_, ?_⟩
        · intro q hq
          rcases List.mem_append.mp hq with hq | hq
          · exact hnsuf' q hq
          · rw [List.mem_singleton] at hq; subst hq; exact hXm
        · intro z hz
          rw [verts_append] at hz ⊢
          rcases List.mem_append.mp hz with hz | hz
          · exact List.mem_append_left _ (hsub' z hz)
          · exact List.mem_append_right _ hz
        · rw [verts_append]
          refine List.nodup_append.mpr ⟨hndsuf', by simp [hpvm], ?_⟩
          intro a ha b hb
          simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at hb
          rcases hb with rfl | rfl
          · exact fun e => hpv_nin (e ▸ ha)
          · exact fun e => hmnp (hsub' a ha |> fun h => e ▸ h)
        · rw [verts_append, List.mem_append]
          rintro (h | h)
          · exact humn (hsub' u h)
          · simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at h
            rcases h with h | h
            · exact hupv h
            · exact hum h
        · intro q hq
          rcases List.mem_append.mp hq with hq | hq
          · exact hparsuf' q hq
          · rw [List.mem_singleton] at hq; subst hq; exact hpv
        · intro k hk
          have hklen : (suf' ++ [(pv, m)]).length = suf'.length + 1 := by simp
          by_cases hlt : k + 1 < suf'.length
          · rw [List.getElem_append_left (by omega), List.getElem_append_left hlt]
            exact hlinksuf' k hlt
          · have hkeq : k + 1 = suf'.length := by omega
            have hne' : suf' ≠ [] := by intro h; subst h; simp at hkeq
            rw [List.getElem_append_left (by omega), List.getElem_append_right (by omega)]
            have hlast : (suf'[k]'(by omega)).2 = next := by
              have : k = suf'.length - 1 := by omega
              subst this
              rw [← List.getLast_eq_getElem hne']
              exact (hends' hne').2
            simp only [hkeq, Nat.sub_self, List.getElem_cons_zero]
            rw [hlast]
            exact M.symm hmpv
        · intro hne
          constructor
          · by_cases hne' : suf' = []
            · subst hne'
              refine ⟨pv, by rw [hemt' rfl]; exact M.symm hmpv, rfl⟩
            · obtain ⟨⟨y, hmy, hhd⟩, _⟩ := hends' hne'
              refine ⟨y, hmy, ?_⟩
              rw [List.head_append_of_ne_nil hne']
              exact hhd
          · simp
        · intro hqu z hz
          rw [verts_append, List.mem_append] at hz
          rcases hz with hz | hz
          · exact hanc_suf' hqu z hz
          · simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at hz
            rcases hz with rfl | rfl
            · exact ⟨fun _ => hanc_pv hqu, fun h => absurd hpvu h⟩
            · constructor
              · intro hmu
                by_cases hub : u = s.base u
                · exact absurd hmu (I.base_mate_inner u hu hub.symm _ hm).1
                · rw [ancestors_eq_of_base _ (I.blossom_matched u _ hub hm)]
                  exact hanc_u hqu
              · intro hnmu
                exact ⟨u, hm, hanc_u hqu⟩
        · intro s' p_new hp_eq hch'
          rw [← List.append_assoc]
          have hch1 : Chain M s' next (p_new ++ suf') :=
            happ' s' p_new (fun q hq => hp_eq q (List.mem_append_left _ hq)) hch'
          have hpm' : s'.parent m = some pv := (hp_eq (pv, m) (by simp)).trans hpv
          exact Chain.step hpm' hmpv hch1

/-- **Preservation of `StateInv` under blossom contraction (`contract`).** -/
theorem contract_inv [Fintype V] (I : StateInv M Req s) {v w : V}
    (hv : s.used v) (hw : s.used w) (hvw : G.Adj v w) (hneq : s.base v ≠ s.base w) :
    StateInv M Req (contract M s v w) := by
  classical
  obtain ⟨rank, hrank⟩ := I.exists_rank
  have hmvw : M.mate v ≠ some w := by
    intro hm
    by_cases hvb : v = s.base v
    · exact (I.base_mate_inner v hv hvb.symm w hm).1 hw
    · exact hneq (I.blossom_matched v w hvb hm).symm
  have hmwv : M.mate w ≠ some v := fun h => hmvw (M.symm h)
  set b₀ := lca M s v w
  set ancV := ancestors M s (Fintype.card V) v
  set ancW := ancestors M s (Fintype.card V) w
  obtain ⟨hb0V, hb0W, hb0_used, hb0_base, hW_disj, hV_disj⟩ := lca_spec I hrank hv hw
  set res1 := markPathLoop M s.base b₀ (Fintype.card V) v w s.parent (fun _ => False)
  set res2 := markPathLoop M s.base b₀ (Fintype.card V) w v res1.1 res1.2
  obtain ⟨seq1, sp1, hnotfst1⟩ := markPath_spec I hrank (b₀ := b₀) (v := v) (child := w)
    (par := s.parent) (bl := fun _ => False) hv hb0V (fun _ _ _ => rfl) (fun _ _ _ => rfl)
  -- `res1.1` agrees with `s.parent` on all vertices associated with `ancW`.
  have hres1_on_W : ∀ x, s.used x → s.base x ∈ ancW → res1.1 x = s.parent x := by
    intro x _ hbx
    apply sp1.par'_other
    intro hmem
    obtain ⟨q, hq, rfl⟩ := List.mem_map.mp hmem
    exact hV_disj _ (sp1.mem_base q hq).1 (sp1.mem_base q hq).2 hbx
  have hres1_on_Win : ∀ x, ¬s.used x →
      (∃ b' ∈ ancW, M.mate b' = some x) → res1.1 x = s.parent x := by
    intro x hnx _
    apply sp1.par'_other
    intro hmem
    obtain ⟨q, hq, rfl⟩ := List.mem_map.mp hmem
    exact hnx (sp1.mem_used q hq)
  obtain ⟨seq2, sp2, hnotfst2⟩ := markPath_spec I hrank (b₀ := b₀) (v := w) (child := v)
    (par := res1.1) (bl := res1.2) hw hb0W hres1_on_W hres1_on_Win
  -- `seq1.map Prod.fst` and `seq2.map Prod.fst` are disjoint, so `res2.1` agrees with `res1.1` on `seq1.map Prod.fst`.
  have hdisj_fst : ∀ x ∈ seq1.map Prod.fst, x ∉ seq2.map Prod.fst := by
    intro x hx1 hx2
    obtain ⟨q1, hq1, rfl⟩ := List.mem_map.mp hx1
    obtain ⟨q2, hq2, hqeq⟩ := List.mem_map.mp hx2
    have h2 := (sp2.mem_base q2 hq2).1
    rw [hqeq] at h2
    exact hV_disj _ (sp1.mem_base q1 hq1).1 (sp1.mem_base q1 hq1).2 h2
  have hres2_on_seq1 : ∀ x ∈ seq1.map Prod.fst, res2.1 x = res1.1 x :=
    fun x hx => sp2.par'_other x (hdisj_fst x hx)
  -- Define `B z`: bases strictly above `b₀` on either branch.
  let B : V → Prop := fun z =>
    (z ∈ ancV ∧ rank b₀ < rank z) ∨ (z ∈ ancW ∧ rank b₀ < rank z)
  have hB_info : ∀ z, B z → s.used z ∧ s.base z = z ∧ rank b₀ < rank z := by
    rintro z (⟨hz, hlt⟩ | ⟨hz, hlt⟩)
    · have h := ancestors_mem I hrank _ v hv z hz; exact ⟨h.1, h.2.1, hlt⟩
    · have h := ancestors_mem I hrank _ w hw z hz; exact ⟨h.1, h.2.1, hlt⟩
  have hbl2_iff : ∀ z, res2.2 z ↔ B z ∨ ∃ b', B b' ∧ M.mate b' = some z := by
    intro z
    rw [sp2.bl'_iff z, sp1.bl'_iff z]
    simp only [B, false_or]
    constructor
    · rintro ((h | ⟨b', h1, h2, h3⟩) | h | ⟨b', h1, h2, h3⟩)
      · exact Or.inl (Or.inl h)
      · exact Or.inr ⟨b', Or.inl ⟨h1, h2⟩, h3⟩
      · exact Or.inl (Or.inr h)
      · exact Or.inr ⟨b', Or.inr ⟨h1, h2⟩, h3⟩
    · rintro ((h | h) | ⟨b', (h | h), hm'⟩)
      · exact Or.inl (Or.inl h)
      · exact Or.inr (Or.inl h)
      · exact Or.inl (Or.inr ⟨b', h.1, h.2, hm'⟩)
      · exact Or.inr (Or.inr ⟨b', h.1, h.2, hm'⟩)
  have hnot_bl2_b0 : ¬res2.2 b₀ := by
    rw [hbl2_iff]
    rintro (hB | ⟨b', hB, hmb⟩)
    · exact lt_irrefl _ (hB_info b₀ hB).2.2
    · exact (I.base_mate_inner b' (hB_info b' hB).1 (hB_info b' hB).2.1 b₀ hmb).1 hb0_used
  have hrank_rt : rank s.root ≤ rank b₀ := by
    have hrt_in : s.root ∈ ancestors M s (Fintype.card V) b₀ := ancestors_root_mem I hb0_used
    have h := (ancestors_mem I hrank _ b₀ hb0_used s.root hrt_in).2.2
    rwa [hb0_base] at h
  have hnot_bl2_rt : ¬res2.2 s.root := by
    rw [hbl2_iff]
    rintro (hB | ⟨b', hB, hmb⟩)
    · have := (hB_info s.root hB).2.2; omega
    · exact (I.base_mate_inner b' (hB_info b' hB).1 (hB_info b' hB).2.1 s.root hmb).1 I.root_used
  have hrt_not_fst1 : s.root ∉ seq1.map Prod.fst := by
    intro h; obtain ⟨q, hq, heq⟩ := List.mem_map.mp h
    have := (sp1.mem_base q hq).2; rw [heq, I.root_base] at this; omega
  have hrt_not_fst2 : s.root ∉ seq2.map Prod.fst := by
    intro h; obtain ⟨q, hq, heq⟩ := List.mem_map.mp h
    have := (sp2.mem_base q hq).2; rw [heq, I.root_base] at this; omega
  -- Helper: `s'.base v = b₀` and `s'.base w = b₀`.
  set s' := contract M s v w
  have hs'_par : s'.parent = res2.1 := rfl
  have hs'_base : ∀ i, s'.base i = if res2.2 (s.base i) then b₀ else s.base i := fun _ => rfl
  have hs'_used : ∀ i, s'.used i ↔ s.used i ∨ res2.2 (s.base i) := fun _ => Iff.rfl
  have hs'_base_v : s'.base v = b₀ := by
    rw [hs'_base]
    by_cases hvb : s.base v = b₀
    · split_ifs <;> [rfl; exact hvb]
    · have hlt : rank b₀ < rank (s.base v) := by
        have hle := (ancestors_mem I hrank _ v hv b₀ hb0V).2.2
        rcases eq_or_lt_of_le hle with heq | hlt
        · exact absurd (eq_of_pairwise_rank (ancestors_pairwise I hrank _ v hv)
            (s.base v) (ancestors_self_mem _ v) b₀ hb0V heq.symm) hvb
        · exact hlt
      rw [ite_eq_left ((hbl2_iff _).mpr (Or.inl (Or.inl ⟨ancestors_self_mem _ v, hlt⟩)))]
  have hs'_base_w : s'.base w = b₀ := by
    rw [hs'_base]
    by_cases hwb : s.base w = b₀
    · split_ifs <;> [rfl; exact hwb]
    · have hlt : rank b₀ < rank (s.base w) := by
        have hle := (ancestors_mem I hrank _ w hw b₀ hb0W).2.2
        rcases eq_or_lt_of_le hle with heq | hlt
        · exact absurd (eq_of_pairwise_rank (ancestors_pairwise I hrank _ w hw)
            (s.base w) (ancestors_self_mem _ w) b₀ hb0W heq.symm) hwb
        · exact hlt
      rw [ite_eq_left ((hbl2_iff _).mpr (Or.inl (Or.inr ⟨ancestors_self_mem _ w, hlt⟩)))]
  -- Helper: for any `x ∈ seq1.map Prod.fst` (resp. `seq2`), characterize `res2.1 x`.
  have hpar_seq1 : ∀ x ∈ seq1.map Prod.fst,
      ∃ p, res2.1 x = some p ∧ G.Adj x p ∧ M.mate x ≠ some p ∧ s'.used p ∧ s'.base p = b₀ ∧ s'.base x = b₀ := by
    intro x hx
    obtain ⟨q, hq, rfl⟩ := List.mem_map.mp hx
    obtain ⟨i, hi, hqi⟩ := List.getElem_of_mem hq
    have hxb0 : s'.base q.1 = b₀ := by
      rw [hs'_base, ite_eq_left ((hbl2_iff _).mpr (Or.inl (Or.inl (sp1.mem_base q hq))))]
    rw [hres2_on_seq1 q.1 hx]
    cases i with
    | zero =>
      have hne : seq1 ≠ [] := by intro h; subst h; simp at hi
      have hq1 : q.1 = (seq1.head hne).1 := by rw [← hqi, List.head_eq_getElem_zero hne]
      have hqv : q.1 = v := hq1.trans (sp1.head_eq hne)
      refine ⟨w, hq1 ▸ sp1.par'_head hne, hqv ▸ hvw, hqv ▸ hmvw, (hs'_used w).mpr (Or.inl hw), hs'_base_w, hxb0⟩
    | succ j =>
      have hstep := sp1.step_parent j hi
      have hpstep := sp1.par'_step j hi
      rw [hqi] at hstep hpstep
      set p := (seq1[j]'(by omega)).2
      have hmemj : seq1[j]'(by omega) ∈ seq1 := List.getElem_mem (by omega)
      have hadj := I.parent_adj p q.1 hstep
      have hpb : s'.base p = b₀ ∧ s'.used p := by
        by_cases hpu : s.used p
        · have hbp := (sp1.mem_snd_base _ hmemj).1 hpu
          exact ⟨by rw [hs'_base, ite_eq_left ((hbl2_iff _).mpr (Or.inl (Or.inl hbp)))], (hs'_used p).mpr (Or.inl hpu)⟩
        · have hq1b := (sp1.mem_snd_base _ hmemj).2 hpu
          have hblp : res2.2 (s.base p) := by
            rw [I.base_of_not_used hpu, hbl2_iff]
            exact Or.inr ⟨(seq1[j]'(by omega)).1,
              Or.inl (hq1b.symm ▸ sp1.mem_base _ hmemj), sp1.mem_mate _ hmemj⟩
          exact ⟨by rw [hs'_base, ite_eq_left hblp], (hs'_used p).mpr (Or.inr hblp)⟩
      exact ⟨p, hpstep, hadj.1.symm, fun h => hadj.2 (M.symm h), hpb.2, hpb.1, hxb0⟩
  have hpar_seq2 : ∀ x ∈ seq2.map Prod.fst,
      ∃ p, res2.1 x = some p ∧ G.Adj x p ∧ M.mate x ≠ some p ∧ s'.used p ∧ s'.base p = b₀ ∧ s'.base x = b₀ := by
    intro x hx
    obtain ⟨q, hq, rfl⟩ := List.mem_map.mp hx
    obtain ⟨i, hi, hqi⟩ := List.getElem_of_mem hq
    have hxb0 : s'.base q.1 = b₀ := by
      rw [hs'_base, ite_eq_left ((hbl2_iff _).mpr (Or.inl (Or.inr (sp2.mem_base q hq))))]
    cases i with
    | zero =>
      have hne : seq2 ≠ [] := by intro h; subst h; simp at hi
      have hq1 : q.1 = (seq2.head hne).1 := by rw [← hqi, List.head_eq_getElem_zero hne]
      have hqw : q.1 = w := hq1.trans (sp2.head_eq hne)
      refine ⟨v, hq1 ▸ sp2.par'_head hne, hqw ▸ hvw.symm, hqw ▸ hmwv, (hs'_used v).mpr (Or.inl hv), hs'_base_v, hxb0⟩
    | succ j =>
      have hstep := sp2.step_parent j hi
      have hpstep := sp2.par'_step j hi
      rw [hqi] at hstep hpstep
      set p := (seq2[j]'(by omega)).2
      have hmemj : seq2[j]'(by omega) ∈ seq2 := List.getElem_mem (by omega)
      have hadj := I.parent_adj p q.1 hstep
      have hpb : s'.base p = b₀ ∧ s'.used p := by
        by_cases hpu : s.used p
        · have hbp := (sp2.mem_snd_base _ hmemj).1 hpu
          exact ⟨by rw [hs'_base, ite_eq_left ((hbl2_iff _).mpr (Or.inl (Or.inr hbp)))], (hs'_used p).mpr (Or.inl hpu)⟩
        · have hq1b := (sp2.mem_snd_base _ hmemj).2 hpu
          have hblp : res2.2 (s.base p) := by
            rw [I.base_of_not_used hpu, hbl2_iff]
            exact Or.inr ⟨(seq2[j]'(by omega)).1,
              Or.inr (hq1b.symm ▸ sp2.mem_base _ hmemj), sp2.mem_mate _ hmemj⟩
          exact ⟨by rw [hs'_base, ite_eq_left hblp], (hs'_used p).mpr (Or.inr hblp)⟩
      exact ⟨p, hpstep, hadj.1.symm, fun h => hadj.2 (M.symm h), hpb.2, hpb.1, hxb0⟩
  -- Helper: `p_v` and `p_w` are unchanged in `s'`.
  have hchain_v : (v = s.root ∧ M.mate v = none) ∨
      ∃ mv p_v, M.mate v = some mv ∧ Chain M s' mv p_v ∧ (verts p_v).Nodup ∧ v ∉ verts p_v ∧
        (∀ x ∈ verts p_v, x ∉ verts seq2) := by
    by_cases hvr : v = s.root
    · exact Or.inl ⟨hvr, hvr ▸ I.root_free⟩
    · obtain ⟨mv, p_v, hmv, hchv, hndv, hvnp⟩ := I.even_chain v hv hvr
      have hcongr : ∀ q ∈ p_v, s'.parent q.2 = s.parent q.2 := by
        intro q hq
        rw [hs'_par]
        have hnot2 : q.2 ∉ seq2.map Prod.fst := by
          intro hmem
          obtain ⟨q2, hq2, heq⟩ := List.mem_map.mp hmem
          have hcin := chain_in_ancestors I hv hmv hchv
          have hq2u : s.used q.2 := heq ▸ sp2.mem_used q2 hq2
          have hbaseV : s.base q.2 ∈ ancV := hcin.1 q.2 (snd_mem_verts hq) hq2u
          rw [← heq] at hbaseV
          exact hW_disj _ (sp2.mem_base q2 hq2).1 (sp2.mem_base q2 hq2).2 hbaseV
        rw [sp2.par'_other q.2 hnot2]
        exact sp1.par'_other q.2 (hnotfst1 mv p_v hmv hchv q hq)
      have hdisj2 : ∀ x ∈ verts p_v, x ∉ verts seq2 := by
        intro x hx hxs2
        obtain ⟨q2, hq2, hxq⟩ := mem_verts_iff.mp hxs2
        have hcin := chain_in_ancestors I hv hmv hchv
        rcases hxq with rfl | rfl
        · have h1 := sp2.mem_used q2 hq2
          exact hW_disj _ (sp2.mem_base q2 hq2).1 (sp2.mem_base q2 hq2).2 (hcin.1 _ hx h1)
        · by_cases hu2 : s.used q2.2
          · exact hW_disj _ ((sp2.mem_snd_base q2 hq2).1 hu2).1 ((sp2.mem_snd_base q2 hq2).1 hu2).2
              (hcin.1 _ hx hu2)
          · obtain ⟨b', hb', hmb'⟩ := hcin.2 _ hx hu2
            have heq : b' = q2.1 := M.mate_inj hmb' (sp2.mem_mate q2 hq2)
            rw [heq, (sp2.mem_snd_base q2 hq2).2 hu2] at hb'
            exact hW_disj _ (sp2.mem_base q2 hq2).1 (sp2.mem_base q2 hq2).2 hb'
      exact Or.inr ⟨mv, p_v, hmv, hchv.congr hcongr, hndv, hvnp, hdisj2⟩
  have hchain_w : (w = s.root ∧ M.mate w = none) ∨
      ∃ mw p_w, M.mate w = some mw ∧ Chain M s' mw p_w ∧ (verts p_w).Nodup ∧ w ∉ verts p_w ∧
        (∀ x ∈ verts p_w, x ∉ verts seq1) := by
    by_cases hwr : w = s.root
    · exact Or.inl ⟨hwr, hwr ▸ I.root_free⟩
    · obtain ⟨mw, p_w, hmw, hchw, hndw, hwnp⟩ := I.even_chain w hw hwr
      have hcongr : ∀ q ∈ p_w, s'.parent q.2 = s.parent q.2 := by
        intro q hq
        rw [hs'_par, sp2.par'_other q.2 (hnotfst2 mw p_w hmw hchw q hq)]
        have hcin := chain_in_ancestors I hw hmw hchw
        by_cases hqu : s.used q.2
        · exact hres1_on_W q.2 hqu (hcin.1 q.2 (snd_mem_verts hq) hqu)
        · exact hres1_on_Win q.2 hqu (hcin.2 q.2 (snd_mem_verts hq) hqu)
      have hdisj1 : ∀ x ∈ verts p_w, x ∉ verts seq1 := by
        intro x hx hxs1
        obtain ⟨q1, hq1, hxq⟩ := mem_verts_iff.mp hxs1
        have hcin := chain_in_ancestors I hw hmw hchw
        rcases hxq with rfl | rfl
        · have h1 := sp1.mem_used q1 hq1
          exact hV_disj _ (sp1.mem_base q1 hq1).1 (sp1.mem_base q1 hq1).2 (hcin.1 _ hx h1)
        · by_cases hu1 : s.used q1.2
          · exact hV_disj _ ((sp1.mem_snd_base q1 hq1).1 hu1).1 ((sp1.mem_snd_base q1 hq1).1 hu1).2
              (hcin.1 _ hx hu1)
          · obtain ⟨b', hb', hmb'⟩ := hcin.2 _ hx hu1
            have heq : b' = q1.1 := M.mate_inj hmb' (sp1.mem_mate q1 hq1)
            rw [heq, (sp1.mem_snd_base q1 hq1).2 hu1] at hb'
            exact hV_disj _ (sp1.mem_base q1 hq1).1 (sp1.mem_base q1 hq1).2 hb'
      exact Or.inr ⟨mw, p_w, hmw, hchw.congr hcongr, hndw, hwnp, hdisj1⟩
  have hw_not_seq1 : w ∉ verts seq1 := by
    intro hmem
    obtain ⟨q1, hq1, hxq⟩ := mem_verts_iff.mp hmem
    rcases hxq with rfl | rfl
    · exact hV_disj _ (sp1.mem_base q1 hq1).1 (sp1.mem_base q1 hq1).2 (ancestors_self_mem _ _)
    · exact hV_disj _ ((sp1.mem_snd_base q1 hq1).1 hw).1 ((sp1.mem_snd_base q1 hq1).1 hw).2 (ancestors_self_mem _ _)
  have hv_not_seq2 : v ∉ verts seq2 := by
    intro hmem
    obtain ⟨q2, hq2, hxq⟩ := mem_verts_iff.mp hmem
    rcases hxq with rfl | rfl
    · exact hW_disj _ (sp2.mem_base q2 hq2).1 (sp2.mem_base q2 hq2).2 (ancestors_self_mem _ _)
    · exact hW_disj _ ((sp2.mem_snd_base q2 hq2).1 hv).1 ((sp2.mem_snd_base q2 hq2).1 hv).2 (ancestors_self_mem _ _)
  -- Pack `p_w` and `p_v` for `revPrefix_spec`.
  have hrev1 : ∀ i (hi : i < seq1.length),
      ∃ p_w, Chain M s' (seq1[i]'hi).1 (p_w ++ revPrefix w seq1 i) ∧
        (verts (p_w ++ revPrefix w seq1 i)).Nodup ∧
        (seq1[i]'hi).2 ∉ verts (p_w ++ revPrefix w seq1 i) ∧
        (∀ z ∈ verts p_w, (s.used z → s.base z ∈ ancW) ∧ (¬s.used z → ∃ b' ∈ ancW, M.mate b' = some z)) ∧
        (∀ z ∈ verts (revPrefix w seq1 i), z = w ∨
          ∃ j, ∃ (_ : j ≤ i), z = (seq1[j]'(by omega)).1 ∨ (j < i ∧ z = (seq1[j]'(by omega)).2)) := by
    intro i hi
    rcases hchain_w with ⟨hwr, hmwr⟩ | ⟨mw, p_w, hmw, hchw, hndw, hwnp, hdisj1⟩
    · obtain ⟨h1, h2, h3, h4⟩ := revPrefix_spec (s' := s') sp1 hres2_on_seq1 []
        (Or.inl ⟨hwr, rfl, hmwr⟩) hw_not_seq1 (by simp) i hi
      exact ⟨[], h1, h2, h3, by simp, h4⟩
    · obtain ⟨h1, h2, h3, h4⟩ := revPrefix_spec (s' := s') sp1 hres2_on_seq1 p_w
        (Or.inr ⟨mw, hmw, hchw, hndw, hwnp⟩) hw_not_seq1 hdisj1 i hi
      have hchw_s : Chain M s mw p_w := by
        have hwr : w ≠ s.root := fun e => by rw [e, I.root_free] at hmw; cases hmw
        obtain ⟨mw', p_w', hmw', hchw', _, _⟩ := I.even_chain w hw hwr
        rw [hmw] at hmw'; cases hmw'
        have hcongr' : ∀ q ∈ p_w', s'.parent q.2 = s.parent q.2 := by
          intro q hq
          rw [hs'_par, sp2.par'_other q.2 (hnotfst2 mw p_w' hmw hchw' q hq)]
          have hc' := chain_in_ancestors I hw hmw hchw'
          by_cases hqu : s.used q.2
          · exact hres1_on_W q.2 hqu (hc'.1 q.2 (snd_mem_verts hq) hqu)
          · exact hres1_on_Win q.2 hqu (hc'.2 q.2 (snd_mem_verts hq) hqu)
        rw [hchw.det (hchw'.congr hcongr')]; exact hchw'
      have hcin := chain_in_ancestors I hw hmw hchw_s
      exact ⟨p_w, h1, h2, h3, fun z hz => ⟨hcin.1 z hz, hcin.2 z hz⟩, h4⟩
  have hrev2 : ∀ i (hi : i < seq2.length),
      ∃ p_v, Chain M s' (seq2[i]'hi).1 (p_v ++ revPrefix v seq2 i) ∧
        (verts (p_v ++ revPrefix v seq2 i)).Nodup ∧
        (seq2[i]'hi).2 ∉ verts (p_v ++ revPrefix v seq2 i) ∧
        (∀ z ∈ verts p_v, (s.used z → s.base z ∈ ancV) ∧ (¬s.used z → ∃ b' ∈ ancV, M.mate b' = some z)) ∧
        (∀ z ∈ verts (revPrefix v seq2 i), z = v ∨
          ∃ j, ∃ (_ : j ≤ i), z = (seq2[j]'(by omega)).1 ∨ (j < i ∧ z = (seq2[j]'(by omega)).2)) := by
    intro i hi
    rcases hchain_v with ⟨hvr, hmvr⟩ | ⟨mv, p_v, hmv, hchv, hndv, hvnp, hdisj2⟩
    · obtain ⟨h1, h2, h3, h4⟩ := revPrefix_spec (s' := s') sp2 (fun _ _ => rfl) []
        (Or.inl ⟨hvr, rfl, hmvr⟩) hv_not_seq2 (by simp) i hi
      exact ⟨[], h1, h2, h3, by simp, h4⟩
    · obtain ⟨h1, h2, h3, h4⟩ := revPrefix_spec (s' := s') sp2 (fun _ _ => rfl) p_v
        (Or.inr ⟨mv, hmv, hchv, hndv, hvnp⟩) hv_not_seq2 hdisj2 i hi
      have hchv_s : Chain M s mv p_v := by
        have hvr : v ≠ s.root := fun e => by rw [e, I.root_free] at hmv; cases hmv
        obtain ⟨mv', p_v', hmv', hchv', _, _⟩ := I.even_chain v hv hvr
        rw [hmv] at hmv'; cases hmv'
        have hcongr' : ∀ q ∈ p_v', s'.parent q.2 = s.parent q.2 := by
          intro q hq
          rw [hs'_par]
          have hnot2 : q.2 ∉ seq2.map Prod.fst := by
            intro hmem
            obtain ⟨q2, hq2, heq⟩ := List.mem_map.mp hmem
            have hc' := chain_in_ancestors I hv hmv hchv'
            have hq2u : s.used q.2 := heq ▸ sp2.mem_used q2 hq2
            have hbaseV : s.base q.2 ∈ ancV := hc'.1 q.2 (snd_mem_verts hq) hq2u
            rw [← heq] at hbaseV
            exact hW_disj _ (sp2.mem_base q2 hq2).1 (sp2.mem_base q2 hq2).2 hbaseV
          rw [sp2.par'_other q.2 hnot2]
          exact sp1.par'_other q.2 (hnotfst1 mv p_v' hmv hchv' q hq)
        rw [hchv.det (hchv'.congr hcongr')]; exact hchv'
      have hcin := chain_in_ancestors I hv hmv hchv_s
      exact ⟨p_v, h1, h2, h3, fun z hz => ⟨hcin.1 z hz, hcin.2 z hz⟩, h4⟩
  have hs'_rt : s'.root = s.root := rfl
  -- Assemble all 20 fields of `StateInv M Req s'`.
  refine
    { root_free := I.root_free
      root_used := Or.inl I.root_used
      root_base := by rw [hs'_rt, hs'_base, I.root_base, ite_eq_right hnot_bl2_rt]
      root_parent := by
        rw [hs'_rt, hs'_par, sp2.par'_other s.root hrt_not_fst2, sp1.par'_other s.root hrt_not_fst1]
        exact I.root_parent
      used_iff := by
        intro u
        rw [hs'_used]
        constructor
        · rintro (hu | hbl)
          · by_cases hur : u = s.root
            · exact Or.inl hur
            · obtain ⟨m, hm, hpm⟩ := I.outer_mate_parent hu hur
              refine Or.inr ⟨m, hm, ?_⟩
              by_cases hm2 : m ∈ seq2.map Prod.fst
              · obtain ⟨p, hp, _⟩ := hpar_seq2 m hm2; simp [hs'_par, hp]
              · by_cases hm1 : m ∈ seq1.map Prod.fst
                · obtain ⟨p, hp, _⟩ := hpar_seq1 m hm1; simp [hs'_par, hp]
                · rw [hs'_par, sp2.par'_other m hm2, sp1.par'_other m hm1]; exact hpm
          · by_cases hu : s.used u
            · by_cases hur : u = s.root
              · exact Or.inl hur
              · obtain ⟨m, hm, hpm⟩ := I.outer_mate_parent hu hur
                refine Or.inr ⟨m, hm, ?_⟩
                by_cases hm2 : m ∈ seq2.map Prod.fst
                · obtain ⟨p, hp, _⟩ := hpar_seq2 m hm2; simp [hs'_par, hp]
                · by_cases hm1 : m ∈ seq1.map Prod.fst
                  · obtain ⟨p, hp, _⟩ := hpar_seq1 m hm1; simp [hs'_par, hp]
                  · rw [hs'_par, sp2.par'_other m hm2, sp1.par'_other m hm1]; exact hpm
            · rw [I.base_of_not_used hu, hbl2_iff] at hbl
              rcases hbl with hB | ⟨b', hB, hmb'⟩
              · exact absurd (hB_info u hB).1 hu
              · refine Or.inr ⟨b', M.symm hmb', ?_⟩
                rcases hB with ⟨hb', hlt'⟩ | ⟨hb', hlt'⟩
                · have hmem : b' ∈ seq1.map Prod.fst :=
                    List.mem_map.mpr ⟨(b', u), sp1.inner_in_seq b' hb' hlt' u hmb', rfl⟩
                  obtain ⟨p, hp, _⟩ := hpar_seq1 b' hmem; simp [hs'_par, hp]
                · have hmem : b' ∈ seq2.map Prod.fst :=
                    List.mem_map.mpr ⟨(b', u), sp2.inner_in_seq b' hb' hlt' u hmb', rfl⟩
                  obtain ⟨p, hp, _⟩ := hpar_seq2 b' hmem; simp [hs'_par, hp]
        · rintro (rfl | ⟨m, hm, hpm⟩)
          · exact Or.inl I.root_used
          · by_cases hm2 : m ∈ seq2.map Prod.fst
            · obtain ⟨q2, hq2, hq2eq⟩ := List.mem_map.mp hm2
              have huq : u = q2.2 := by
                have := sp2.mem_mate q2 hq2; rw [hq2eq, M.symm hm] at this; exact Option.some.inj this
              by_cases hu : s.used u
              · exact Or.inl hu
              · right; rw [I.base_of_not_used hu, hbl2_iff]
                have hq1b := (sp2.mem_snd_base q2 hq2).2 (huq ▸ hu)
                exact Or.inr ⟨q2.1, Or.inr (hq1b ▸ sp2.mem_base q2 hq2), huq ▸ sp2.mem_mate q2 hq2⟩
            · by_cases hm1 : m ∈ seq1.map Prod.fst
              · obtain ⟨q1, hq1, hq1eq⟩ := List.mem_map.mp hm1
                have huq : u = q1.2 := by
                  have := sp1.mem_mate q1 hq1; rw [hq1eq, M.symm hm] at this; exact Option.some.inj this
                by_cases hu : s.used u
                · exact Or.inl hu
                · right; rw [I.base_of_not_used hu, hbl2_iff]
                  have hq1b := (sp1.mem_snd_base q1 hq1).2 (huq ▸ hu)
                  exact Or.inr ⟨q1.1, Or.inl (hq1b ▸ sp1.mem_base q1 hq1), huq ▸ sp1.mem_mate q1 hq1⟩
              · rw [hs'_par, sp2.par'_other m hm2, sp1.par'_other m hm1] at hpm
                exact Or.inl ((I.used_iff u).mpr (Or.inr ⟨m, hm, hpm⟩))
      used_free_eq_root := by
        intro u hu hm
        rcases (hs'_used u).mp hu with hu' | hbl
        · exact I.used_free_eq_root u hu' hm
        · by_cases hu' : s.used u
          · exact I.used_free_eq_root u hu' hm
          · rw [I.base_of_not_used hu', hbl2_iff] at hbl
            rcases hbl with hB | ⟨b', _, hmb⟩
            · exact absurd (hB_info u hB).1 hu'
            · have := M.symm hmb; rw [hm] at this; cases this
      parent_adj := by
        intro x p hp
        by_cases hx2 : x ∈ seq2.map Prod.fst
        · obtain ⟨p', hp', h1, h2, _⟩ := hpar_seq2 x hx2
          rw [hs'_par, hp'] at hp; cases hp; exact ⟨h1, h2⟩
        · by_cases hx1 : x ∈ seq1.map Prod.fst
          · obtain ⟨p', hp', h1, h2, _⟩ := hpar_seq1 x hx1
            rw [hs'_par, hp'] at hp; cases hp; exact ⟨h1, h2⟩
          · rw [hs'_par, sp2.par'_other x hx2, sp1.par'_other x hx1] at hp
            exact I.parent_adj x p hp
      parent_used := by
        intro x p hp
        by_cases hx2 : x ∈ seq2.map Prod.fst
        · obtain ⟨p', hp', _, _, hpu, _⟩ := hpar_seq2 x hx2
          rw [hs'_par, hp'] at hp; cases hp; exact hpu
        · by_cases hx1 : x ∈ seq1.map Prod.fst
          · obtain ⟨p', hp', _, _, hpu, _⟩ := hpar_seq1 x hx1
            rw [hs'_par, hp'] at hp; cases hp; exact hpu
          · rw [hs'_par, sp2.par'_other x hx2, sp1.par'_other x hx1] at hp
            exact (hs'_used p).mpr (Or.inl (I.parent_used x p hp))
      inner_matched := by
        intro x hnx hpx
        have hnx' : ¬s.used x := fun h => hnx ((hs'_used x).mpr (Or.inl h))
        have hx2 : x ∉ seq2.map Prod.fst := fun h => by
          obtain ⟨q, hq, rfl⟩ := List.mem_map.mp h; exact hnx' (sp2.mem_used q hq)
        have hx1 : x ∉ seq1.map Prod.fst := fun h => by
          obtain ⟨q, hq, rfl⟩ := List.mem_map.mp h; exact hnx' (sp1.mem_used q hq)
        rw [hs'_par, sp2.par'_other x hx2, sp1.par'_other x hx1] at hpx
        obtain ⟨m, hm, hmu⟩ := I.inner_matched x hnx' hpx
        exact ⟨m, hm, (hs'_used m).mpr (Or.inl hmu)⟩
      base_mate_inner := by
        intro b hbu hbb m hm
        have hnotbl : ¬res2.2 (s.base b) := by
          intro hbl
          rw [hs'_base, ite_eq_left hbl] at hbb
          rw [← hbb, hb0_base] at hbl
          exact hnot_bl2_b0 hbl
        have hsbb : s.base b = b := by rwa [hs'_base, ite_eq_right hnotbl] at hbb
        have hbu' : s.used b := by
          rcases (hs'_used b).mp hbu with h | h
          · exact h
          · exact absurd h hnotbl
        obtain ⟨hnm, hpm⟩ := I.base_mate_inner b hbu' hsbb m hm
        have hnotbl_m : ¬res2.2 (s.base m) := by
          rw [I.base_of_not_used hnm, hbl2_iff]
          rintro (hB | ⟨b', hB, hmb'⟩)
          · exact hnm (hB_info m hB).1
          · have : b' = b := M.mate_inj hmb' hm
            subst this
            exact hnotbl (by rw [hsbb, hbl2_iff]; exact Or.inl hB)
        have hm2 : m ∉ seq2.map Prod.fst := fun h => by
          obtain ⟨q, hq, rfl⟩ := List.mem_map.mp h; exact hnm (sp2.mem_used q hq)
        have hm1 : m ∉ seq1.map Prod.fst := fun h => by
          obtain ⟨q, hq, rfl⟩ := List.mem_map.mp h; exact hnm (sp1.mem_used q hq)
        exact ⟨fun h => (hs'_used m).mp h |>.elim hnm hnotbl_m,
          by rw [hs'_par, sp2.par'_other m hm2, sp1.par'_other m hm1]; exact hpm⟩
      base_idem := by
        intro x
        by_cases h : res2.2 (s.base x)
        · rw [hs'_base x, ite_eq_left h, hs'_base b₀, hb0_base, ite_eq_right hnot_bl2_b0]
        · rw [hs'_base x, ite_eq_right h, hs'_base (s.base x), I.base_idem, ite_eq_right h]
      base_used := by
        intro x hx
        rw [hs'_base]
        split_ifs with h
        · exact (hs'_used b₀).mpr (Or.inl hb0_used)
        · rcases (hs'_used x).mp hx with h' | h'
          · exact (hs'_used _).mpr (Or.inl (I.base_used x h'))
          · exact absurd h' h
      blossom_used := by
        intro x hne
        rw [hs'_base] at hne
        by_cases h : res2.2 (s.base x)
        · exact (hs'_used x).mpr (Or.inr h)
        · rw [ite_eq_right h] at hne
          exact (hs'_used x).mpr (Or.inl (I.blossom_used x hne))
      blossom_matched := by
        intro x m hne hm
        rw [hs'_base x] at hne
        rw [hs'_base m, hs'_base x]
        by_cases hxbl : res2.2 (s.base x)
        · rw [ite_eq_left hxbl]
          have hmbl : res2.2 (s.base m) := by
            by_cases hxu : s.used x
            · by_cases hxb : x = s.base x
              · rw [← hxb] at hxbl
                rw [hbl2_iff] at hxbl
                rcases hxbl with hB | ⟨b', hB, hmb'⟩
                · have hnm := (I.base_mate_inner x hxu hxb.symm m hm).1
                  rw [I.base_of_not_used hnm, hbl2_iff]
                  exact Or.inr ⟨x, hB, hm⟩
                · exact absurd hxu (I.base_mate_inner b' (hB_info b' hB).1 (hB_info b' hB).2.1 x hmb').1
              · rwa [I.blossom_matched x m hxb hm]
            · rw [I.base_of_not_used hxu, hbl2_iff] at hxbl
              rcases hxbl with hB | ⟨b', hB, hmb'⟩
              · exact absurd (hB_info x hB).1 hxu
              · have hmb : m = b' := by
                  have := M.symm hmb'; rw [hm] at this; exact Option.some.inj this
                rw [hmb, (hB_info b' hB).2.1, hbl2_iff]
                exact Or.inl hB
          rw [ite_eq_left hmbl]
        · rw [ite_eq_right hxbl] at hne ⊢
          have hbm := I.blossom_matched x m hne hm
          rw [hbm, ite_eq_right hxbl]
      blossom_parent_same := by
        intro x p hxu hp
        by_cases hx2 : x ∈ seq2.map Prod.fst
        · obtain ⟨p', hp', _, _, _, hpb, hxb⟩ := hpar_seq2 x hx2
          rw [hs'_par, hp'] at hp; cases hp; rw [hpb, hxb]
        · by_cases hx1 : x ∈ seq1.map Prod.fst
          · obtain ⟨p', hp', _, _, _, hpb, hxb⟩ := hpar_seq1 x hx1
            rw [hs'_par, hp'] at hp; cases hp; rw [hpb, hxb]
          · rw [hs'_par, sp2.par'_other x hx2, sp1.par'_other x hx1] at hp
            by_cases hxu' : s.used x
            · have hbp := I.blossom_parent_same x p hxu' hp
              rw [hs'_base, hs'_base, hbp]
            · have hxbl : res2.2 (s.base x) := by
                rcases (hs'_used x).mp hxu with h | h
                · exact absurd h hxu'
                · exact h
              rw [I.base_of_not_used hxu', hbl2_iff] at hxbl
              rcases hxbl with hB | ⟨b', hB, hmb'⟩
              · exact absurd (hB_info x hB).1 hxu'
              · have htp : treeParent M s b' = some (s.base p) := by
                  unfold treeParent; rw [hmb']; dsimp only; rw [hp]; rfl
                have hxb0 : s'.base x = b₀ := by
                  rw [hs'_base, I.base_of_not_used hxu', ite_eq_left ((hbl2_iff x).mpr (Or.inr ⟨b', hB, hmb'⟩))]
                rw [hxb0, hs'_base]
                rcases hB with ⟨hb', hlt'⟩ | ⟨hb', hlt'⟩
                · rcases ancestors_step_ge_of_gt I hrank hv hb0V hb' hlt' htp with heq | hgt
                  · split_ifs <;> [rfl; exact heq]
                  · rw [ite_eq_left ((hbl2_iff _).mpr (Or.inl (Or.inl ⟨ancestors_closed I hv hb' htp, hgt⟩)))]
                · rcases ancestors_step_ge_of_gt I hrank hw hb0W hb' hlt' htp with heq | hgt
                  · split_ifs <;> [rfl; exact heq]
                  · rw [ite_eq_left ((hbl2_iff _).mpr (Or.inl (Or.inr ⟨ancestors_closed I hw hb' htp, hgt⟩)))]
      exists_rank := by
        refine ⟨rank, ?_⟩
        intro b m p hbu hbb hm hp
        have hnotbl : ¬res2.2 (s.base b) := by
          intro hbl
          rw [hs'_base, ite_eq_left hbl] at hbb
          rw [← hbb, hb0_base] at hbl
          exact hnot_bl2_b0 hbl
        have hsbb : s.base b = b := by rwa [hs'_base, ite_eq_right hnotbl] at hbb
        have hbu' : s.used b := by
          rcases (hs'_used b).mp hbu with h | h
          · exact h
          · exact absurd h hnotbl
        have hnm := (I.base_mate_inner b hbu' hsbb m hm).1
        have hm2 : m ∉ seq2.map Prod.fst := fun h => by
          obtain ⟨q, hq, rfl⟩ := List.mem_map.mp h; exact hnm (sp2.mem_used q hq)
        have hm1 : m ∉ seq1.map Prod.fst := fun h => by
          obtain ⟨q, hq, rfl⟩ := List.mem_map.mp h; exact hnm (sp1.mem_used q hq)
        rw [hs'_par, sp2.par'_other m hm2, sp1.par'_other m hm1] at hp
        have hlt := hrank b m p hbu' hsbb hm hp
        rw [hs'_base]
        split_ifs with hpbl
        · rw [hbl2_iff] at hpbl
          rcases hpbl with hB | ⟨b', hB, hmb'⟩
          · exact lt_trans (hB_info _ hB).2.2 hlt
          · exact absurd (I.base_used p (I.parent_used m p hp))
              (I.base_mate_inner b' (hB_info b' hB).1 (hB_info b' hB).2.1 _ hmb').1
        · exact hlt
      even_chain := by
        intro u hu hur
        by_cases hu' : s.used u
        · obtain ⟨m, p_u, hm, hchu, hndu, hunp⟩ := I.even_chain u hu' hur
          let X : V → Prop := fun z => z ∈ seq1.map Prod.fst ∨ z ∈ seq2.map Prod.fst
          rcases split_chain_at_hit I X hchu u hu' hm hndu hunp with hnone |
            ⟨q₀, suf, hXq0, hnsuf, hsub, hndsuf, huninsuf, hparsuf, hlinksuf, hends, hemt,
             hanc_u, hanc_suf, happ⟩
          · refine ⟨m, p_u, hm, hchu.congr ?_, hndu, hunp⟩
            intro q hq
            have hnq := hnone q hq
            simp only [X, not_or] at hnq
            rw [hs'_par, sp2.par'_other q.2 hnq.2, sp1.par'_other q.2 hnq.1]
          · have hpar_suf : ∀ q ∈ suf, s'.parent q.2 = s.parent q.2 := by
              intro q hq
              have hnq := hnsuf q hq
              simp only [X, not_or] at hnq
              rw [hs'_par, sp2.par'_other q.2 hnq.2, sp1.par'_other q.2 hnq.1]
            rcases hXq0 with hq1 | hq2
            · -- Hit `seq1`: splice into `p_w ++ revPrefix w seq1 i`!
              obtain ⟨q1, hq1_mem, hq1_eq⟩ := List.mem_map.mp hq1
              obtain ⟨i, hi, hqi⟩ := List.getElem_of_mem hq1_mem
              have hq0_eq : q₀.2 = (seq1[i]'hi).1 := by rw [← hq1_eq, hqi]
              obtain ⟨p_w, hch_rev, hnd_rev, hyi_nin, hpw_anc, hrev_verts⟩ := hrev1 i hi
              have hq0_u : s.used q₀.2 := hq0_eq ▸ sp1.mem_used _ (List.getElem_mem hi)
              have hq0_base : s.base q₀.2 ∈ ancV ∧ rank b₀ < rank (s.base q₀.2) :=
                hq0_eq ▸ sp1.mem_base _ (List.getElem_mem hi)
              have hch_final : Chain M s' m ((p_w ++ revPrefix w seq1 i) ++ suf) :=
                happ s' (p_w ++ revPrefix w seq1 i) hpar_suf (hq0_eq.symm ▸ hch_rev)
              have hdisj_suf := suffix_disjoint_of_markSpec sp1 hi suf u m hm hndsuf
                (fun q hq h => hnsuf q hq (Or.inl h)) hparsuf hlinksuf
                (fun hne => by
                  obtain ⟨⟨y, hmy, hhd⟩, hlast⟩ := hends hne
                  rw [hq0_eq, sp1.mem_mate _ (List.getElem_mem hi)] at hmy
                  cases hmy; exact ⟨hhd, hlast⟩)
                (fun he => by
                  have h1 := hemt he
                  rw [hq0_eq] at h1
                  have hmate := sp1.mem_mate _ (List.getElem_mem hi)
                  rw [h1, M.symm hm] at hmate
                  exact Option.some.inj hmate)
              -- No vertex in `verts suf ∪ {u}` is `w` or in `verts p_w` (since `s.base q₀.2 ∈ branchV` is in its ancestors!).
              have hnot_ancW : ∀ z, (s.used z → s.base q₀.2 ∈ ancestors M s (Fintype.card V) z) →
                  (¬s.used z → ∃ b', M.mate b' = some z ∧ s.base q₀.2 ∈ ancestors M s (Fintype.card V) b') →
                  z ≠ w ∧ z ∉ verts p_w := by
                intro z hz1 hz2
                constructor
                · rintro rfl
                  exact hV_disj _ hq0_base.1 hq0_base.2 (hz1 hw)
                · intro hzp
                  obtain ⟨h1, h2⟩ := hpw_anc z hzp
                  by_cases hzu : s.used z
                  · have hsubW := ancestors_subset_of_mem I hw (h1 hzu) (Fintype.card V) (s.base q₀.2)
                      (by rw [ancestors_eq_of_base _ (I.base_idem z)]; exact hz1 hzu)
                    exact hV_disj _ hq0_base.1 hq0_base.2 hsubW
                  · obtain ⟨b', hmb', hb'anc⟩ := hz2 hzu
                    obtain ⟨b'', hb''W, hmb''⟩ := h2 hzu
                    have : b' = b'' := M.mate_inj hmb' hmb''
                    subst this
                    have hsubW := ancestors_subset_of_mem I hw hb''W (Fintype.card V) (s.base q₀.2) hb'anc
                    exact hV_disj _ hq0_base.1 hq0_base.2 hsubW
              have hu_nw := hnot_ancW u (fun _ => hanc_u hq0_u) (fun h => absurd hu' h)
              refine ⟨m, (p_w ++ revPrefix w seq1 i) ++ suf, hm, hch_final, ?_, ?_⟩
              · rw [verts_append]
                refine List.nodup_append.mpr ⟨hnd_rev, hndsuf, ?_⟩
                intro a ha b hb heq; subst heq
                rw [verts_append, List.mem_append] at ha
                rcases ha with ha | ha
                · exact (hnot_ancW a (hanc_suf hq0_u a hb).1 (hanc_suf hq0_u a hb).2).2 ha
                · rcases hrev_verts a ha with rfl | ⟨j, hj, rfl | ⟨hjlt, rfl⟩⟩
                  · exact (hnot_ancW a (hanc_suf hq0_u a hb).1 (hanc_suf hq0_u a hb).2).1 rfl
                  · exact (hdisj_suf.2 _ hb j hj).1 rfl
                  · exact (hdisj_suf.2 _ hb j hj).2 hjlt rfl
              · rw [verts_append, List.mem_append]
                rintro (h | h)
                · rw [verts_append, List.mem_append] at h
                  rcases h with h | h
                  · exact hu_nw.2 h
                  · rcases hrev_verts u h with rfl | ⟨j, hj, heq | ⟨hjlt, heq⟩⟩
                    · exact hu_nw.1 rfl
                    · exact (hdisj_suf.1 j hj).1 heq
                    · exact (hdisj_suf.1 j hj).2 hjlt heq
                · exact huninsuf h
            · -- Hit `seq2`: symmetric splice into `p_v ++ revPrefix v seq2 i`!
              obtain ⟨q2, hq2_mem, hq2_eq⟩ := List.mem_map.mp hq2
              obtain ⟨i, hi, hqi⟩ := List.getElem_of_mem hq2_mem
              have hq0_eq : q₀.2 = (seq2[i]'hi).1 := by rw [← hq2_eq, hqi]
              obtain ⟨p_v, hch_rev, hnd_rev, hyi_nin, hpv_anc, hrev_verts⟩ := hrev2 i hi
              have hq0_u : s.used q₀.2 := hq0_eq ▸ sp2.mem_used _ (List.getElem_mem hi)
              have hq0_base : s.base q₀.2 ∈ ancW ∧ rank b₀ < rank (s.base q₀.2) :=
                hq0_eq ▸ sp2.mem_base _ (List.getElem_mem hi)
              have hch_final : Chain M s' m ((p_v ++ revPrefix v seq2 i) ++ suf) :=
                happ s' (p_v ++ revPrefix v seq2 i) hpar_suf (hq0_eq.symm ▸ hch_rev)
              have hdisj_suf := suffix_disjoint_of_markSpec sp2 hi suf u m hm hndsuf
                (fun q hq h => hnsuf q hq (Or.inr h)) hparsuf hlinksuf
                (fun hne => by
                  obtain ⟨⟨y, hmy, hhd⟩, hlast⟩ := hends hne
                  rw [hq0_eq, sp2.mem_mate _ (List.getElem_mem hi)] at hmy
                  cases hmy; exact ⟨hhd, hlast⟩)
                (fun he => by
                  have h1 := hemt he
                  rw [hq0_eq] at h1
                  have hmate := sp2.mem_mate _ (List.getElem_mem hi)
                  rw [h1, M.symm hm] at hmate
                  exact Option.some.inj hmate)
              have hnot_ancV : ∀ z, (s.used z → s.base q₀.2 ∈ ancestors M s (Fintype.card V) z) →
                  (¬s.used z → ∃ b', M.mate b' = some z ∧ s.base q₀.2 ∈ ancestors M s (Fintype.card V) b') →
                  z ≠ v ∧ z ∉ verts p_v := by
                intro z hz1 hz2
                constructor
                · rintro rfl
                  exact hW_disj _ hq0_base.1 hq0_base.2 (hz1 hv)
                · intro hzp
                  obtain ⟨h1, h2⟩ := hpv_anc z hzp
                  by_cases hzu : s.used z
                  · have hsubV := ancestors_subset_of_mem I hv (h1 hzu) (Fintype.card V) (s.base q₀.2)
                      (by rw [ancestors_eq_of_base _ (I.base_idem z)]; exact hz1 hzu)
                    exact hW_disj _ hq0_base.1 hq0_base.2 hsubV
                  · obtain ⟨b', hmb', hb'anc⟩ := hz2 hzu
                    obtain ⟨b'', hb''V, hmb''⟩ := h2 hzu
                    have : b' = b'' := M.mate_inj hmb' hmb''
                    subst this
                    have hsubV := ancestors_subset_of_mem I hv hb''V (Fintype.card V) (s.base q₀.2) hb'anc
                    exact hW_disj _ hq0_base.1 hq0_base.2 hsubV
              have hu_nv := hnot_ancV u (fun _ => hanc_u hq0_u) (fun h => absurd hu' h)
              refine ⟨m, (p_v ++ revPrefix v seq2 i) ++ suf, hm, hch_final, ?_, ?_⟩
              · rw [verts_append]
                refine List.nodup_append.mpr ⟨hnd_rev, hndsuf, ?_⟩
                intro a ha b hb heq; subst heq
                rw [verts_append, List.mem_append] at ha
                rcases ha with ha | ha
                · exact (hnot_ancV a (hanc_suf hq0_u a hb).1 (hanc_suf hq0_u a hb).2).2 ha
                · rcases hrev_verts a ha with rfl | ⟨j, hj, rfl | ⟨hjlt, rfl⟩⟩
                  · exact (hnot_ancV a (hanc_suf hq0_u a hb).1 (hanc_suf hq0_u a hb).2).1 rfl
                  · exact (hdisj_suf.2 _ hb j hj).1 rfl
                  · exact (hdisj_suf.2 _ hb j hj).2 hjlt rfl
              · rw [verts_append, List.mem_append]
                rintro (h | h)
                · rw [verts_append, List.mem_append] at h
                  rcases h with h | h
                  · exact hu_nv.2 h
                  · rcases hrev_verts u h with rfl | ⟨j, hj, heq | ⟨hjlt, heq⟩⟩
                    · exact hu_nv.1 rfl
                    · exact (hdisj_suf.1 j hj).1 heq
                    · exact (hdisj_suf.1 j hj).2 hjlt heq
                · exact huninsuf h
        · -- `u` was an inner vertex absorbed into `b₀`!
          have hubl : res2.2 (s.base u) := by
            rcases (hs'_used u).mp hu with h | h
            · exact absurd h hu'
            · exact h
          rw [I.base_of_not_used hu', hbl2_iff] at hubl
          rcases hubl with hB | ⟨b', hB, hmb'⟩
          · exact absurd (hB_info u hB).1 hu'
          · rcases hB with ⟨hb', hlt'⟩ | ⟨hb', hlt'⟩
            · have hmem := sp1.inner_in_seq b' hb' hlt' u hmb'
              obtain ⟨i, hi, hqi⟩ := List.getElem_of_mem hmem
              obtain ⟨p_w, hch_rev, hnd_rev, hyi_nin, _, _⟩ := hrev1 i hi
              have h1 : (seq1[i]'hi).1 = b' := by rw [hqi]
              have h2 : (seq1[i]'hi).2 = u := by rw [hqi]
              rw [h1] at hch_rev; rw [h2] at hyi_nin
              exact ⟨b', p_w ++ revPrefix w seq1 i, M.symm hmb', hch_rev, hnd_rev, hyi_nin⟩
            · have hmem := sp2.inner_in_seq b' hb' hlt' u hmb'
              obtain ⟨i, hi, hqi⟩ := List.getElem_of_mem hmem
              obtain ⟨p_v, hch_rev, hnd_rev, hyi_nin, _, _⟩ := hrev2 i hi
              have h1 : (seq2[i]'hi).1 = b' := by rw [hqi]
              have h2 : (seq2[i]'hi).2 = u := by rw [hqi]
              rw [h1] at hch_rev; rw [h2] at hyi_nin
              exact ⟨b', p_v ++ revPrefix v seq2 i, M.symm hmb', hch_rev, hnd_rev, hyi_nin⟩
      scanned_used := fun x hx => (hs'_used x).mpr (Or.inl (I.scanned_used x hx))
      scanned_req := I.scanned_req
      scanned_closed := by
        intro x y hsc hadj hm
        rcases I.scanned_closed x y hsc hadj hm with hbase | ⟨hny, hpy⟩ | ⟨hyu, hynsc⟩
        · left; rw [hs'_base, hs'_base, hbase]
        · by_cases hybl : res2.2 (s.base y)
          · right; right
            exact ⟨(hs'_used y).mpr (Or.inr hybl), fun h => hny (I.scanned_used y h)⟩
          · right; left
            have hy2 : y ∉ seq2.map Prod.fst := fun h => by
              obtain ⟨q, hq, rfl⟩ := List.mem_map.mp h; exact hny (sp2.mem_used q hq)
            have hy1 : y ∉ seq1.map Prod.fst := fun h => by
              obtain ⟨q, hq, rfl⟩ := List.mem_map.mp h; exact hny (sp1.mem_used q hq)
            exact ⟨fun h => (hs'_used y).mp h |>.elim hny hybl,
              by rw [hs'_par, sp2.par'_other y hy2, sp1.par'_other y hy1]; exact hpy⟩
        · right; right
          exact ⟨(hs'_used y).mpr (Or.inl hyu), hynsc⟩ }

/-- Convenience lemma: contracting `(v, w)` makes `base v = base w`. -/
theorem contract_base_eq [Fintype V] (I : StateInv M Req s) {v w : V}
    (hv : s.used v) (hw : s.used w) :
    (contract M s v w).base v = (contract M s v w).base w := by
  classical
  obtain ⟨rank, hrank⟩ := I.exists_rank
  set b₀ := lca M s v w
  obtain ⟨hb0V, hb0W, _, _, hW_disj, hV_disj⟩ := lca_spec I hrank hv hw
  set res1 := markPathLoop M s.base b₀ (Fintype.card V) v w s.parent (fun _ => False)
  set res2 := markPathLoop M s.base b₀ (Fintype.card V) w v res1.1 res1.2
  obtain ⟨seq1, sp1, _⟩ := markPath_spec I hrank (b₀ := b₀) (v := v) (child := w)
    (par := s.parent) (bl := fun _ => False) hv hb0V (fun _ _ _ => rfl) (fun _ _ _ => rfl)
  have hres1_on_W : ∀ x, s.used x → s.base x ∈ ancestors M s (Fintype.card V) w → res1.1 x = s.parent x := by
    intro x _ hbx; apply sp1.par'_other; intro hmem
    obtain ⟨q, hq, rfl⟩ := List.mem_map.mp hmem
    exact hV_disj _ (sp1.mem_base q hq).1 (sp1.mem_base q hq).2 hbx
  have hres1_on_Win : ∀ x, ¬s.used x →
      (∃ b' ∈ ancestors M s (Fintype.card V) w, M.mate b' = some x) → res1.1 x = s.parent x := by
    intro x hnx _; apply sp1.par'_other; intro hmem
    obtain ⟨q, hq, rfl⟩ := List.mem_map.mp hmem
    exact hnx (sp1.mem_used q hq)
  obtain ⟨seq2, sp2, _⟩ := markPath_spec I hrank (b₀ := b₀) (v := w) (child := v)
    (par := res1.1) (bl := res1.2) hw hb0W hres1_on_W hres1_on_Win
  have hbv : (contract M s v w).base v = b₀ := by
    change (if res2.2 (s.base v) then b₀ else s.base v) = b₀
    by_cases h : s.base v = b₀
    · split_ifs <;> [rfl; exact h]
    · have hlt : rank b₀ < rank (s.base v) := by
        have hle := (ancestors_mem I hrank _ v hv b₀ hb0V).2.2
        rcases eq_or_lt_of_le hle with heq | hlt
        · exact absurd (eq_of_pairwise_rank (ancestors_pairwise I hrank _ v hv)
            (s.base v) (ancestors_self_mem _ v) b₀ hb0V heq.symm) h
        · exact hlt
      have hbl : res2.2 (s.base v) := by
        rw [sp2.bl'_iff, sp1.bl'_iff]
        exact Or.inl (Or.inr (Or.inl ⟨ancestors_self_mem _ v, hlt⟩))
      rw [ite_eq_left hbl]
  have hbw : (contract M s v w).base w = b₀ := by
    change (if res2.2 (s.base w) then b₀ else s.base w) = b₀
    by_cases h : s.base w = b₀
    · split_ifs <;> [rfl; exact h]
    · have hlt : rank b₀ < rank (s.base w) := by
        have hle := (ancestors_mem I hrank _ w hw b₀ hb0W).2.2
        rcases eq_or_lt_of_le hle with heq | hlt
        · exact absurd (eq_of_pairwise_rank (ancestors_pairwise I hrank _ w hw)
            (s.base w) (ancestors_self_mem _ w) b₀ hb0W heq.symm) h
        · exact hlt
      have hbl : res2.2 (s.base w) := by
        rw [sp2.bl'_iff]
        exact Or.inr (Or.inl ⟨ancestors_self_mem _ w, hlt⟩)
      rw [ite_eq_left hbl]
  rw [hbv, hbw]

end BlossomTree

/-! ## The blossom search `findPath`, soundness, completeness and `blossomSearch` -/

section SearchAlgorithm

variable [Fintype V]

/-- Outcome of `findPath`: an augmenting path ending at a free vertex `v`,
a release path freeing an optional outer vertex `v ≠ root`, or `none`
when the search exhausts all reachable outer vertices. -/
inductive PathResult (V : Type*) where
  | none
  | aug (s : State V) (v : V)
  | release (s : State V) (v : V)

/-- Initial state of `findPath` at `root`. -/
def initState (root : V) : State V where
  root := root
  parent := fun _ => none
  base := id
  used := fun v => v = root
  scanned := fun _ => False

theorem initState_inv {M : Matching G} {Req : V → Prop} {root : V} (hr : M.mate root = none) :
    StateInv M Req (initState root) where
  root_free := hr
  root_used := rfl
  root_base := rfl
  root_parent := rfl
  used_iff := fun v => by
    simp [initState, Outer]
  used_free_eq_root := fun v hv _ => hv
  parent_adj := fun _ _ h => by cases h
  parent_used := fun _ _ h => by cases h
  inner_matched := fun _ _ h => absurd rfl h
  base_mate_inner := fun b hb _ w hm => by
    change b = root at hb; subst hb; rw [hr] at hm; cases hm
  base_idem := fun _ => rfl
  base_used := fun _ h => h
  blossom_used := fun _ h => absurd rfl h
  blossom_matched := fun _ _ h => absurd rfl h
  blossom_parent_same := fun _ _ _ h => by cases h
  exists_rank := ⟨fun _ => 0, fun b _ _ hb _ hm _ => by
    change b = root at hb; subst hb; rw [hr] at hm; cases hm⟩
  even_chain := fun u hu hne => absurd hu hne
  scanned_used := fun _ h => False.elim h
  scanned_req := fun _ h => False.elim h
  scanned_closed := fun _ _ h => False.elim h

/-- One iteration of the inner neighbor loop of `Matcher.findPath`. -/
noncomputable def scanEdge (M : Matching G) (s : State V) (v w : V) :
    State V ⊕ (State V × V) :=
  open Classical in
  if s.base v = s.base w ∨ M.mate v = some w then
    Sum.inl s
  else if Outer M s w then
    Sum.inl (contract M s v w)
  else if s.parent w = none then
    let s1 : State V := { s with parent := Function.update s.parent w (some v) }
    match M.mate w with
    | none => Sum.inr (s1, w)
    | some m => Sum.inl { s1 with used := fun x => s1.used x ∨ x = m }
  else
    Sum.inl s

/-- Processing all neighbors of `v` in `nbrs`. -/
noncomputable def scanNeighbors (M : Matching G) (v : V) :
    List V → State V → State V ⊕ (State V × V)
  | [], s => Sum.inl s
  | w :: rest, s =>
    match scanEdge M s v w with
    | Sum.inr res => Sum.inr res
    | Sum.inl s' => scanNeighbors M v rest s'

/-- Main loop of `Matcher.findPath` with fuel `k`. -/
noncomputable def findPathLoop (M : Matching G) (Req : V → Prop)
    (verts_list : List V) (adj : V → List V) :
    ℕ → State V → PathResult V
  | 0, _ => PathResult.none
  | k + 1, s =>
    open Classical in
    match verts_list.find? (fun v => decide (s.used v ∧ ¬s.scanned v)) with
    | none => PathResult.none
    | some v =>
      if ¬Req v ∧ v ≠ s.root then
        PathResult.release s v
      else
        match scanNeighbors M v (adj v) s with
        | Sum.inr (s', w) => PathResult.aug s' w
        | Sum.inl s' =>
          findPathLoop M Req verts_list adj k
            { s' with scanned := fun x => s'.scanned x ∨ x = v }

/-- `Matcher.findPath` parameterized by any vertex ordering `verts_list`
and adjacency list representation `adj` of `G`. -/
noncomputable def findPath (M : Matching G) (Req : V → Prop)
    (verts_list : List V) (adj : V → List V) (root : V) : PathResult V :=
  findPathLoop M Req verts_list adj (Fintype.card V + 1) (initState root)

/-- Soundness and invariant preservation for a single `scanEdge` step. -/
theorem scanEdge_spec {M : Matching G} {Req : V → Prop} {s : State V} {v w : V}
    (I : StateInv M Req s) (hv : s.used v) (hvw : G.Adj v w) :
    match scanEdge M s v w with
    | Sum.inr (s', t) => s'.root = s.root ∧ FindPathSound M s' t
    | Sum.inl s' =>
      StateInv M Req s' ∧
      s'.root = s.root ∧
      s'.scanned = s.scanned ∧
      (∀ x, s.used x → s'.used x) ∧
      (∀ x y, s.base x = s.base y → s'.base x = s'.base y) ∧
      (∀ y, ¬s.used y → s.parent y ≠ none →
        s'.base v = s'.base y ∨ (¬s'.used y ∧ s'.parent y ≠ none) ∨ (s'.used y ∧ ¬s'.scanned y)) ∧
      (M.mate v ≠ some w →
        s'.base v = s'.base w ∨ (¬s'.used w ∧ s'.parent w ≠ none) ∨ (s'.used w ∧ ¬s'.scanned w)) := by
  classical
  unfold scanEdge
  by_cases hskip : s.base v = s.base w ∨ M.mate v = some w
  · rw [ite_eq_left hskip]
    refine ⟨I, rfl, rfl, fun _ h => h, fun _ _ h => h, ?_, ?_⟩
    · intro y hny hpy; exact Or.inr (Or.inl ⟨hny, hpy⟩)
    · intro hne; rcases hskip with h | h; exacts [Or.inl h, absurd h hne]
  · rw [ite_eq_right hskip]
    push Not at hskip
    obtain ⟨hbneq, hmneq⟩ := hskip
    by_cases hout : Outer M s w
    · rw [ite_eq_left hout]
      have hw : s.used w := (I.used_iff w).mpr hout
      have hinv := contract_inv I hv hw hvw hbneq
      have hbeq := contract_base_eq I hv hw
      refine ⟨hinv, rfl, rfl, fun _ h => Or.inl h, ?_, ?_, fun _ => Or.inl hbeq⟩
      · intro x y hxy
        change (if _ then _ else s.base x) = (if _ then _ else s.base y)
        rw [hxy]
      · intro y hny hpy
        by_cases hyu' : (contract M s v w).used y
        · exact Or.inr (Or.inr ⟨hyu', fun h => hny (I.scanned_used y h)⟩)
        · right; left
          refine ⟨hyu', ?_⟩
          -- `y` was not `used` in `s`, so `markPathLoop` never modified `parent y`!
          have hpar_eq : (contract M s v w).parent y = s.parent y := by
            obtain ⟨rank, hrank⟩ := I.exists_rank
            obtain ⟨hb0V, hb0W, _, _, _, hV_disj⟩ := lca_spec I hrank hv hw
            set b₀ := lca M s v w
            set res1 := markPathLoop M s.base b₀ (Fintype.card V) v w s.parent (fun _ => False)
            obtain ⟨seq1, sp1, _⟩ := markPath_spec I hrank (b₀ := b₀) (v := v) (child := w)
              (par := s.parent) (bl := fun _ => False) hv hb0V (fun _ _ _ => rfl) (fun _ _ _ => rfl)
            have hres1_on_W : ∀ x, s.used x → s.base x ∈ ancestors M s (Fintype.card V) w → res1.1 x = s.parent x := by
              intro x _ hbx; apply sp1.par'_other; intro hmem
              obtain ⟨q, hq, rfl⟩ := List.mem_map.mp hmem
              exact hV_disj _ (sp1.mem_base q hq).1 (sp1.mem_base q hq).2 hbx
            have hres1_on_Win : ∀ x, ¬s.used x →
                (∃ b' ∈ ancestors M s (Fintype.card V) w, M.mate b' = some x) → res1.1 x = s.parent x := by
              intro x hnx _; apply sp1.par'_other; intro hmem
              obtain ⟨q, hq, rfl⟩ := List.mem_map.mp hmem
              exact hnx (sp1.mem_used q hq)
            obtain ⟨seq2, sp2, _⟩ := markPath_spec I hrank (b₀ := b₀) (v := w) (child := v)
              (par := res1.1) (bl := res1.2) hw hb0W hres1_on_W hres1_on_Win
            have hy2 : y ∉ seq2.map Prod.fst := fun h => by
              obtain ⟨q, hq, rfl⟩ := List.mem_map.mp h; exact hny (sp2.mem_used q hq)
            have hy1 : y ∉ seq1.map Prod.fst := fun h => by
              obtain ⟨q, hq, rfl⟩ := List.mem_map.mp h; exact hny (sp1.mem_used q hq)
            change (markPathLoop M s.base b₀ (Fintype.card V) w v res1.1 res1.2).1 y = s.parent y
            rw [sp2.par'_other y hy2, sp1.par'_other y hy1]
          rw [hpar_eq]; exact hpy
    · rw [ite_eq_right hout]
      have hnw : ¬s.used w := fun h => hout ((I.used_iff w).mp h)
      by_cases hpw : s.parent w = none
      · rw [ite_eq_left hpw]
        cases hmw : M.mate w with
        | none =>
          -- Augmenting path found!
          dsimp only
          set s1 : State V := { s with parent := Function.update s.parent w (some v) }
          have hs1_par_w : s1.parent w = some v := by simp [s1]
          refine ⟨rfl, ?_⟩
          by_cases hvr : v = s.root
          · subst hvr
            refine ⟨[(s.root, w)], Chain.root hs1_par_w I.root_free,
              I.root_free, AltTail.last hvw hmw, by simp [hvw.ne]⟩
          · obtain ⟨mv, p_v, hmv, hchv, hndv, hvnp⟩ := I.even_chain v hv hvr
            have hwnp : w ∉ verts p_v := fun hmem => by
              rcases hchv.mem_verts_used_or_parent I.parent_used w hmem with hu | hp
              · exact hnw hu
              · exact hp hpw
            have hchv1 : Chain M s1 mv p_v := hchv.congr fun q hq => by
              have hne : q.2 ≠ w := fun e => hwnp (e ▸ snd_mem_verts hq)
              simp [s1, Function.update_of_ne hne]
            have hch_aug : Chain M s1 w (p_v ++ [(v, w)]) := Chain.step hs1_par_w hmv hchv1
            have halt_v : AltTail M s.root p_v (some v) := by
              have := hchv.toAltTail (fun a b h => (I.parent_adj a b h).1)
                (fun a b h hfr => I.used_free_eq_root b (I.parent_used a b h) hfr)
              rwa [M.symm hmv] at this
            have hnd_aug : (verts (p_v ++ [(v, w)])).Nodup := by
              rw [verts_append]
              refine List.nodup_append.mpr ⟨hndv, by simp [hvw.ne], ?_⟩
              intro a ha b hb
              simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at hb
              rcases hb with rfl | rfl
              · exact fun e => hvnp (e ▸ ha)
              · exact fun e => hwnp (e ▸ ha)
            exact ⟨p_v ++ [(v, w)], hch_aug, I.root_free, altTail_snoc_none halt_v hvw hmw, hnd_aug⟩
        | some m =>
          -- Tree extension: `parent[w] := v`, `used[m] := true`.
          dsimp only
          set s' : State V :=
            { s with
              parent := Function.update s.parent w (some v)
              used := fun x => s.used x ∨ x = m }
          have hnm : ¬s.used m := by
            intro hmu
            have hmr : m ≠ s.root := fun e => by
              have := M.symm hmw; rw [e, I.root_free] at this; cases this
            obtain ⟨w', hw', hpw'⟩ := I.outer_mate_parent hmu hmr
            have : w' = w := by rw [M.symm hmw] at hw'; exact Option.some.inj hw'.symm
            exact hpw' (this ▸ hpw)
          have hmnw : m ≠ w := (M.ne_of_mate hmw).symm
          have hm_base : s.base m = m := I.base_of_not_used hnm
          have hw_base : s.base w = w := I.base_of_not_used hnw
          have hmr : m ≠ s.root := fun e => hnm (e ▸ I.root_used)
          have hwr : w ≠ s.root := fun e => hnw (e ▸ I.root_used)
          have hpm : s.parent m = none := by
            by_contra hne
            obtain ⟨w', hw', hw'u⟩ := I.inner_matched m hnm hne
            have : w' = w := by rw [M.symm hmw] at hw'; exact Option.some.inj hw'.symm
            exact hnw (this ▸ hw'u)
          have hinv' : StateInv M Req s' := by
            obtain ⟨rank, hrank⟩ := I.exists_rank
            refine
              { root_free := I.root_free
                root_used := Or.inl I.root_used
                root_base := I.root_base
                root_parent := by simp [s', Function.update_of_ne hwr.symm, I.root_parent]
                used_iff := by
                  intro u
                  simp only [s', Outer]
                  constructor
                  · rintro (hu | rfl)
                    · rcases (I.used_iff u).mp hu with rfl | ⟨mu, hmu, hpmu⟩
                      · exact Or.inl rfl
                      · refine Or.inr ⟨mu, hmu, ?_⟩
                        by_cases hmw' : mu = w
                        · subst hmw'; simp
                        · simp [Function.update_of_ne hmw', hpmu]
                    · exact Or.inr ⟨w, M.symm hmw, by simp⟩
                  · rintro (rfl | ⟨mu, hmu, hpmu⟩)
                    · exact Or.inl I.root_used
                    · by_cases hmw' : mu = w
                      · subst hmw'
                        have : u = m := Option.some.inj ((M.symm hmu).symm.trans hmw)
                        exact Or.inr this
                      · simp only [Function.update_of_ne hmw'] at hpmu
                        exact Or.inl ((I.used_iff u).mpr (Or.inr ⟨mu, hmu, hpmu⟩))
                used_free_eq_root := by
                  intro u hu hmu
                  rcases hu with hu | rfl
                  · exact I.used_free_eq_root u hu hmu
                  · have := M.symm hmw; rw [hmu] at this; cases this
                parent_adj := by
                  intro x p hp
                  by_cases hxw : x = w
                  · subst hxw; simp [s'] at hp; subst hp
                    exact ⟨hvw.symm, fun h => hmneq (M.symm h)⟩
                  · simp only [s', Function.update_of_ne hxw] at hp
                    exact I.parent_adj x p hp
                parent_used := by
                  intro x p hp
                  by_cases hxw : x = w
                  · subst hxw; simp [s'] at hp; subst hp; exact Or.inl hv
                  · simp only [s', Function.update_of_ne hxw] at hp
                    exact Or.inl (I.parent_used x p hp)
                inner_matched := by
                  intro x hnx hpx
                  simp only [s', not_or] at hnx
                  by_cases hxw : x = w
                  · subst hxw; exact ⟨m, hmw, Or.inr rfl⟩
                  · simp only [s', Function.update_of_ne hxw] at hpx
                    obtain ⟨mx, hmx, hmxu⟩ := I.inner_matched x hnx.1 hpx
                    exact ⟨mx, hmx, Or.inl hmxu⟩
                base_mate_inner := by
                  intro b hbu hbb x hbx
                  rcases hbu with hbu | rfl
                  · obtain ⟨hnx, hpx⟩ := I.base_mate_inner b hbu hbb x hbx
                    have hxm : x ≠ m := fun e => by
                      subst e
                      have : b = w := M.mate_inj hbx hmw
                      exact hnw (this ▸ hbu)
                    have hpx' : s'.parent x ≠ none := by
                      by_cases hxw : x = w
                      · subst hxw; simp [s']
                      · simp [s', Function.update_of_ne hxw, hpx]
                    exact ⟨fun h => h.elim hnx hxm, hpx'⟩
                  · have : x = w := by rw [M.symm hmw] at hbx; exact Option.some.inj hbx.symm
                    subst this
                    exact ⟨fun h => h.elim hnw hmnw.symm, by simp [s']⟩
                base_idem := I.base_idem
                base_used := by
                  intro x hx
                  rcases hx with hx | rfl
                  · exact Or.inl (I.base_used x hx)
                  · rw [hm_base]; exact Or.inr rfl
                blossom_used := fun x h => Or.inl (I.blossom_used x h)
                blossom_matched := I.blossom_matched
                blossom_parent_same := by
                  intro x p hxu hp
                  rcases hxu with hxu | rfl
                  · have hxw : x ≠ w := fun e => hnw (e ▸ hxu)
                    simp only [s', Function.update_of_ne hxw] at hp
                    exact I.blossom_parent_same x p hxu hp
                  · simp only [s', Function.update_of_ne hmnw, hpm] at hp; cases hp
                exists_rank := by
                  refine ⟨Function.update rank m (rank (s.base v) + 1), ?_⟩
                  intro b mb p hbu hbb hmb hpb
                  rcases hbu with hbu | hbm
                  · have hbm : b ≠ m := fun e => hnm (e ▸ hbu)
                    have hmbw : mb ≠ w := fun e => by
                      subst e; exact hbm (M.mate_inj hmb (M.symm hmw))
                    simp only [s', Function.update_of_ne hmbw] at hpb
                    have hbp_ne_m : s.base p ≠ m := fun e =>
                      hnm (e ▸ I.base_used p (I.parent_used mb p hpb))
                    change Function.update rank m (rank (s.base v) + 1) (s.base p) <
                      Function.update rank m (rank (s.base v) + 1) b
                    simp only [Function.update_of_ne hbp_ne_m, Function.update_of_ne hbm]
                    exact hrank b mb p hbu hbb hmb hpb
                  · subst b
                    have hmb_eq : mb = w := by rw [M.symm hmw] at hmb; exact Option.some.inj hmb.symm
                    subst hmb_eq
                    simp only [s', Function.update_self, Option.some.injEq] at hpb
                    subst hpb
                    have hbv_ne_m : s.base v ≠ m := fun e => hnm (e ▸ I.base_used v hv)
                    change Function.update rank m (rank (s.base v) + 1) (s.base v) <
                      Function.update rank m (rank (s.base v) + 1) m
                    simp only [Function.update_of_ne hbv_ne_m, Function.update_self]
                    omega
                even_chain := by
                  intro u hu hur
                  rcases hu with hu | hum
                  · obtain ⟨mu, pu, hmu, hchu, hndu, hunp⟩ := I.even_chain u hu hur
                    have hwnp : w ∉ verts pu := fun hmem => by
                      rcases hchu.mem_verts_used_or_parent I.parent_used w hmem with h1 | h2
                      · exact hnw h1
                      · exact h2 hpw
                    refine ⟨mu, pu, hmu, hchu.congr ?_, hndu, hunp⟩
                    intro q hq
                    have hne : q.2 ≠ w := fun e => hwnp (e ▸ snd_mem_verts hq)
                    simp [s', Function.update_of_ne hne]
                  · subst u
                    -- `u = m`, mate is `w`, `parent[w] = some v`!
                    have hs'pw : s'.parent w = some v := by simp [s']
                    by_cases hvr : v = s.root
                    · subst hvr
                      refine ⟨w, [(s.root, w)], M.symm hmw, Chain.root hs'pw I.root_free,
                        by simp [hvw.ne], by simp [hmr, hmnw]⟩
                    · obtain ⟨mv, pv, hmv, hchv, hndv, hvnp⟩ := I.even_chain v hv hvr
                      have hwnp : w ∉ verts pv := fun hmem => by
                        rcases hchv.mem_verts_used_or_parent I.parent_used w hmem with h1 | h2
                        · exact hnw h1
                        · exact h2 hpw
                      have hmnp : m ∉ verts pv := fun hmem => by
                        rcases hchv.mem_verts_used_or_parent I.parent_used m hmem with h1 | h2
                        · exact hnm h1
                        · exact h2 hpm
                      have hchv' : Chain M s' mv pv := hchv.congr fun q hq => by
                        have hne : q.2 ≠ w := fun e => hwnp (e ▸ snd_mem_verts hq)
                        simp [s', Function.update_of_ne hne]
                      have hmv_ne : v ≠ m := fun e => hnm (e ▸ hv)
                      refine ⟨w, pv ++ [(v, w)], M.symm hmw, Chain.step hs'pw hmv hchv', ?_, ?_⟩
                      · rw [verts_append]
                        refine List.nodup_append.mpr ⟨hndv, by simp [hvw.ne], ?_⟩
                        intro a ha b hb
                        simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at hb
                        rcases hb with rfl | rfl
                        · exact fun e => hvnp (e ▸ ha)
                        · exact fun e => hwnp (e ▸ ha)
                      · rw [verts_append, List.mem_append]
                        rintro (h | h)
                        · exact hmnp h
                        · simp only [verts_cons, verts_nil, List.mem_cons, List.not_mem_nil, or_false] at h
                          rcases h with h | h
                          · exact hmv_ne h.symm
                          · exact hmnw h
                scanned_used := fun x hx => Or.inl (I.scanned_used x hx)
                scanned_req := I.scanned_req
                scanned_closed := by
                  intro x y hsc hadj hxm
                  rcases I.scanned_closed x y hsc hadj hxm with hbase | ⟨hny, hpy⟩ | ⟨hyu, hynsc⟩
                  · exact Or.inl hbase
                  · by_cases hym : y = m
                    · subst hym; exact Or.inr (Or.inr ⟨Or.inr rfl, fun h => hny (I.scanned_used y h)⟩)
                    · right; left
                      refine ⟨fun h => h.elim hny hym, ?_⟩
                      by_cases hyw : y = w
                      · subst hyw; simp [s']
                      · simp [s', Function.update_of_ne hyw, hpy]
                  · exact Or.inr (Or.inr ⟨Or.inl hyu, hynsc⟩) }
          refine ⟨hinv', rfl, rfl, fun _ h => Or.inl h, fun _ _ h => h, ?_, ?_⟩
          · intro y hny hpy
            by_cases hym : y = m
            · subst hym; exact Or.inr (Or.inr ⟨Or.inr rfl, fun h => hny (I.scanned_used y h)⟩)
            · right; left
              refine ⟨fun h => h.elim hny hym, ?_⟩
              by_cases hyw : y = w
              · subst hyw; simp
              · simp [Function.update_of_ne hyw, hpy]
          · intro _
            right; left
            exact ⟨fun h => h.elim hnw hmnw.symm, by simp⟩
      · rw [ite_eq_right hpw]
        refine ⟨I, rfl, rfl, fun _ h => h, fun _ _ h => h, ?_, ?_⟩
        · intro y hny hpy; exact Or.inr (Or.inl ⟨hny, hpy⟩)
        · intro _; exact Or.inr (Or.inl ⟨hnw, hpw⟩)

/-- Specification of `scanNeighbors`: either finds an augmenting path or
preserves `StateInv` and satisfies the closedness condition for every
neighbor in `nbrs`. -/
theorem scanNeighbors_spec {M : Matching G} {Req : V → Prop} {v : V} :
    ∀ (nbrs : List V) (s : State V),
      StateInv M Req s → s.used v → (∀ w ∈ nbrs, G.Adj v w) →
      match scanNeighbors M v nbrs s with
      | Sum.inr (s', t) => s'.root = s.root ∧ FindPathSound M s' t
      | Sum.inl s' =>
        StateInv M Req s' ∧
        s'.root = s.root ∧
        s'.scanned = s.scanned ∧
        (∀ x, s.used x → s'.used x) ∧
        (∀ x y, s.base x = s.base y → s'.base x = s'.base y) ∧
        (∀ y, ¬s.used y → s.parent y ≠ none →
          s'.base v = s'.base y ∨ (¬s'.used y ∧ s'.parent y ≠ none) ∨ (s'.used y ∧ ¬s'.scanned y)) ∧
        (∀ w ∈ nbrs, M.mate v ≠ some w →
          s'.base v = s'.base w ∨ (¬s'.used w ∧ s'.parent w ≠ none) ∨ (s'.used w ∧ ¬s'.scanned w))
  | [], s, I, _, _ =>
    ⟨I, rfl, rfl, fun _ h => h, fun _ _ h => h, fun _ h1 h2 => Or.inr (Or.inl ⟨h1, h2⟩), by simp⟩
  | w :: rest, s, I, hv, hadj => by
    unfold scanNeighbors
    have hedge := scanEdge_spec I hv (hadj w (by simp))
    cases hres : scanEdge M s v w with
    | inr res =>
      rw [hres] at hedge
      exact hedge
    | inl s1 =>
      dsimp only
      rw [hres] at hedge
      obtain ⟨I1, hrt1, hsc1, hused1, hbase1, hinner1, hw1⟩ := hedge
      have hrest := scanNeighbors_spec rest s1 I1 (hused1 v hv)
        (fun u hu => hadj u (List.mem_cons_of_mem _ hu))
      cases hres2 : scanNeighbors M v rest s1 with
      | inr res =>
        dsimp only
        rw [hres2] at hrest
        exact ⟨hrest.1.trans hrt1, hrest.2⟩
      | inl s2 =>
        dsimp only
        rw [hres2] at hrest
        obtain ⟨I2, hrt2, hsc2, hused2, hbase2, hinner2, hnbrs2⟩ := hrest
        refine ⟨I2, hrt2.trans hrt1, hsc2.trans hsc1, fun x hx => hused2 x (hused1 x hx),
          fun x y h => hbase2 x y (hbase1 x y h), ?_, ?_⟩
        · intro y hny hpy
          rcases hinner1 y hny hpy with h1 | ⟨hny1, hpy1⟩ | ⟨hyu1, hynsc1⟩
          · exact Or.inl (hbase2 v y h1)
          · exact hinner2 y hny1 hpy1
          · exact Or.inr (Or.inr ⟨hused2 y hyu1, by rwa [hsc2]⟩)
        · intro u hu hmu
          rcases List.mem_cons.mp hu with rfl | hu'
          · rcases hw1 hmu with h1 | ⟨hny1, hpy1⟩ | ⟨hyu1, hynsc1⟩
            · exact Or.inl (hbase2 v u h1)
            · exact hinner2 u hny1 hpy1
            · exact Or.inr (Or.inr ⟨hused2 u hyu1, by rwa [hsc2]⟩)
          · exact hnbrs2 u hu' hmu

/-- Marking `v` as scanned after `scanNeighbors` preserves `StateInv`. -/
theorem markScanned_inv {M : Matching G} {Req : V → Prop} {s : State V} {v : V}
    (I : StateInv M Req s) (hv : s.used v) (hreq : v ≠ s.root → Req v)
    (hclosed : ∀ w, G.Adj v w → M.mate v ≠ some w →
      s.base v = s.base w ∨ (¬s.used w ∧ s.parent w ≠ none) ∨ (s.used w ∧ ¬s.scanned w)) :
    StateInv M Req { s with scanned := fun x => s.scanned x ∨ x = v } where
  root_free := I.root_free
  root_used := I.root_used
  root_base := I.root_base
  root_parent := I.root_parent
  used_iff := I.used_iff
  used_free_eq_root := I.used_free_eq_root
  parent_adj := I.parent_adj
  parent_used := I.parent_used
  inner_matched := I.inner_matched
  base_mate_inner := I.base_mate_inner
  base_idem := I.base_idem
  base_used := I.base_used
  blossom_used := I.blossom_used
  blossom_matched := I.blossom_matched
  blossom_parent_same := I.blossom_parent_same
  exists_rank := I.exists_rank
  even_chain := fun u hu hur =>
    let ⟨m, p, hm, hch, hnd, hnin⟩ := I.even_chain u hu hur
    ⟨m, p, hm, hch.congr fun _ _ => rfl, hnd, hnin⟩
  scanned_used := fun x hx => hx.elim (I.scanned_used x) (fun e => e ▸ hv)
  scanned_req := fun x hx hne => hx.elim (fun h => I.scanned_req x h hne) (fun e => e.symm ▸ hreq (e ▸ hne))
  scanned_closed := by
    intro x y hsc hadj hm
    rcases hsc with hsc | rfl
    · by_cases hyv : y = v
      · subst hyv
        -- `y = v` was just scanned, and `x` was already `used` and `scanned`,
        -- so `hclosed x` forces `s.base v = s.base x`!
        rcases hclosed x hadj.symm (fun h => hm (M.symm h)) with hbase | ⟨hnx, _⟩ | ⟨_, hxnsc⟩
        · exact Or.inl hbase.symm
        · exact absurd (I.scanned_used x hsc) hnx
        · exact absurd hsc hxnsc
      · rcases I.scanned_closed x y hsc hadj hm with h1 | h2 | ⟨h3, h4⟩
        · exact Or.inl h1
        · exact Or.inr (Or.inl h2)
        · exact Or.inr (Or.inr ⟨h3, fun h => h.elim h4 hyv⟩)
    · rcases hclosed y hadj hm with h1 | h2 | ⟨h3, h4⟩
      · exact Or.inl h1
      · exact Or.inr (Or.inl h2)
      · by_cases hyv : y = x
        · subst hyv; exact Or.inl rfl
        · exact Or.inr (Or.inr ⟨h3, fun h => h.elim h4 hyv⟩)

/-- Combined correctness of `findPathLoop`: soundness on `.aug` and `.release`,
and completeness on `.none`. -/
theorem findPathLoop_spec {M : Matching G} {Req : V → Prop}
    {verts_list : List V} (hverts : ∀ v, v ∈ verts_list)
    {adj : V → List V} (hadj : ∀ v w, w ∈ adj v ↔ G.Adj v w) :
    ∀ (k : ℕ) (s : State V),
      StateInv M Req s →
      (open Classical in (Finset.univ.filter s.scanned).card + k ≥ Fintype.card V + 1) →
      match findPathLoop M Req verts_list adj k s with
      | PathResult.aug s' t => s'.root = s.root ∧ FindPathSound M s' t
      | PathResult.release s' v =>
        s'.root = s.root ∧
        ∃ m p, M.mate v = some m ∧ Chain M s' m p ∧ IsReleasePath M Req s.root p v
      | PathResult.none =>
        FindPathComplete M s.root ∧ ¬∃ p z, IsReleasePath M Req s.root p z := by
  classical
  intro k
  induction k with
  | zero =>
    intro s _ hcard
    have hle : (Finset.univ.filter s.scanned).card ≤ Fintype.card V :=
      (Finset.card_le_univ _).trans (by simp)
    omega
  | succ k ih =>
    intro s I hcard
    unfold findPathLoop
    cases hf : verts_list.find? (fun v => decide (s.used v ∧ ¬s.scanned v)) with
    | none =>
      dsimp only
      have hall : ∀ v, s.used v → s.scanned v := by
        intro v hv
        by_contra hnsc
        have hnone := List.find?_eq_none.mp hf v (hverts v)
        exact hnone (decide_eq_true ⟨hv, hnsc⟩)
      exact complete_of_all_scanned I hall
    | some v =>
      dsimp only
      have hv_spec : s.used v ∧ ¬s.scanned v :=
        of_decide_eq_true (List.find?_some (p := fun x => decide (s.used x ∧ ¬s.scanned x)) hf)
      by_cases hrel : ¬Req v ∧ v ≠ s.root
      · rw [ite_eq_left hrel]
        obtain ⟨m, p, hm, hch, hnd, hvnp⟩ := I.even_chain v hv_spec.1 hrel.2
        have halt : AltTail M s.root p (some v) := by
          have := hch.toAltTail (fun a b h => (I.parent_adj a b h).1)
            (fun a b h hfr => I.used_free_eq_root b (I.parent_used a b h) hfr)
          rwa [M.symm hm] at this
        exact ⟨rfl, m, p, hm, hch, I.root_free, halt, hnd, hvnp, hrel.1⟩
      · rw [ite_eq_right hrel]
        have hreq_v : v ≠ s.root → Req v := fun hne => by
          by_contra hnr; exact hrel ⟨hnr, hne⟩
        have hscan := scanNeighbors_spec (adj v) s I hv_spec.1 (fun w hw => (hadj v w).mp hw)
        cases hsn : scanNeighbors M v (adj v) s with
        | inr res =>
          rw [hsn] at hscan
          exact hscan
        | inl s1 =>
          rw [hsn] at hscan
          obtain ⟨I1, hrt1, hsc1, hused1, _, _, hnbrs1⟩ := hscan
          let s2 : State V := { s1 with scanned := fun x => s1.scanned x ∨ x = v }
          have I2 : StateInv M Req s2 := markScanned_inv I1 (hused1 v hv_spec.1)
            (fun hne => hreq_v (hrt1 ▸ hne))
            (fun w hvw hm => hnbrs1 w ((hadj v w).mpr hvw) hm)
          have hcard2 : (Finset.univ.filter s2.scanned).card + k ≥ Fintype.card V + 1 := by
            have hvnsc1 : ¬s1.scanned v := by rw [hsc1]; exact hv_spec.2
            have heq : Finset.univ.filter s2.scanned = insert v (Finset.univ.filter s.scanned) := by
              ext x; simp [s2, hsc1, or_comm]
            rw [heq, Finset.card_insert_of_notMem (by simp [hv_spec.2])]
            omega
          have hih := ih s2 I2 (by convert hcard2)
          change (match findPathLoop M Req verts_list adj k s2 with
            | PathResult.aug s' t => s'.root = s.root ∧ FindPathSound M s' t
            | PathResult.release s' v =>
              s'.root = s.root ∧
              ∃ m p, M.mate v = some m ∧ Chain M s' m p ∧ IsReleasePath M Req s.root p v
            | PathResult.none =>
              FindPathComplete M s.root ∧ ¬∃ p z, IsReleasePath M Req s.root p z)
          have hs2_rt : s2.root = s.root := hrt1
          cases hfin : findPathLoop M Req verts_list adj k s2 with
          | aug s' t =>
            rw [hfin] at hih; exact ⟨hih.1.trans hs2_rt, hih.2⟩
          | release s' u =>
            rw [hfin] at hih; rw [hs2_rt] at hih; exact hih
          | none =>
            rw [hfin] at hih; rw [hs2_rt] at hih; exact hih

/-- **Soundness of `findPath` on an augmenting path.** -/
theorem findPath_sound_aug {M : Matching G} {Req : V → Prop}
    {verts_list : List V} (hverts : ∀ v, v ∈ verts_list)
    {adj : V → List V} (hadj : ∀ v w, w ∈ adj v ↔ G.Adj v w)
    {root : V} (hfree : M.mate root = none)
    {s : State V} {v : V} (h : findPath M Req verts_list adj root = PathResult.aug s v) :
    s.root = root ∧ FindPathSound M s v := by
  have hspec := findPathLoop_spec hverts hadj (Fintype.card V + 1) (initState root)
    (initState_inv (Req := Req) hfree) (by simp)
  unfold findPath at h
  rw [h] at hspec
  exact hspec

/-- **Soundness of `findPath` on a release path (`release_optional`).** -/
theorem findPath_sound_release {M : Matching G} {Req : V → Prop}
    {verts_list : List V} (hverts : ∀ v, v ∈ verts_list)
    {adj : V → List V} (hadj : ∀ v w, w ∈ adj v ↔ G.Adj v w)
    {root : V} (hfree : M.mate root = none)
    {s : State V} {v : V} (h : findPath M Req verts_list adj root = PathResult.release s v) :
    s.root = root ∧ ∃ m p, M.mate v = some m ∧ Chain M s m p ∧ IsReleasePath M Req root p v := by
  have hspec := findPathLoop_spec hverts hadj (Fintype.card V + 1) (initState root)
    (initState_inv (Req := Req) hfree) (by simp)
  unfold findPath at h
  rw [h] at hspec
  exact hspec

/-- **Completeness of `findPath`.** When `findPath` returns `.none` from a
free root, there is neither an augmenting path (`FindPathComplete`) nor a
release path from `root`. -/
theorem findPath_complete {M : Matching G} {Req : V → Prop}
    {verts_list : List V} (hverts : ∀ v, v ∈ verts_list)
    {adj : V → List V} (hadj : ∀ v w, w ∈ adj v ↔ G.Adj v w)
    {root : V} (hfree : M.mate root = none)
    (h : findPath M Req verts_list adj root = PathResult.none) :
    FindPathComplete M root ∧ ¬∃ p z, IsReleasePath M Req root p z := by
  have hspec := findPathLoop_spec hverts hadj (Fintype.card V + 1) (initState root)
    (initState_inv (Req := Req) hfree) (by simp)
  unfold findPath at h
  rw [h] at hspec
  exact hspec

/-- `Matcher.augment` as a `Search G` (for `Kekule.lean` and `Berge.lean`),
using `findPath` followed by flipping along the found chain. -/
noncomputable def blossomSearch (Req : V → Prop) : Search G := fun M r =>
  open Classical in
  if hfree : M.mate r = none then
    let verts_list := (Finset.univ : Finset V).toList
    let adj : V → List V := fun v => (Finset.univ.filter (G.Adj v)).toList
    match hres : findPath M Req verts_list adj r with
    | PathResult.none => none
    | PathResult.aug s v =>
      have hs := findPath_sound_aug (by simp [verts_list]) (by simp [adj]) hfree hres
      have hs2 : FindPathSound M s v := hs.2
      some (exists_flip hs2.choose M r
        (hs.1 ▸ hs2.choose_spec.2.2.1) hfree hs2.choose_spec.2.2.2).choose
    | PathResult.release s v =>
      have hs := findPath_sound_release (by simp [verts_list]) (by simp [adj]) hfree hres
      some (exists_flip_release M hs.2.choose_spec.choose_spec.2.2).choose
  else
    some M

/-- `blossomSearch Req` satisfies `Search.Sound Req` of `Kekule.lean`. -/
theorem blossomSearch_sound (Req : V → Prop) : (blossomSearch (G := G) Req).Sound Req := by
  classical
  intro M r M' h
  unfold blossomSearch at h
  split_ifs at h with hfree
  · dsimp only at h
    split at h
    · cases h
    · rename_i s v hres
      cases h
      have hs := findPath_sound_aug (by simp) (by simp) hfree hres
      have hs2 : FindPathSound M s v := hs.2
      have halt : AltTail M r hs2.choose none := hs.1 ▸ hs2.choose_spec.2.2.1
      have hflip := (exists_flip hs2.choose M r halt hfree hs2.choose_spec.2.2.2).choose_spec
      exact ⟨(hflip r).mpr (Or.inr halt.start_mem), fun u _ hu => (hflip u).mpr (Or.inl hu)⟩
    · rename_i s v hres
      cases h
      have hs := findPath_sound_release (by simp) (by simp) hfree hres
      have hrel := hs.2.choose_spec.choose_spec.2.2
      have hflip := (exists_flip_release M hrel).choose_spec
      refine ⟨(hflip r).mpr (Or.inr hrel.2.1.start_mem), fun u hu hMu => ?_⟩
      exact (hflip u).mpr (Or.inl ⟨hMu, fun e => hrel.2.2.2.2 (e ▸ hu)⟩)
  · cases h
    exact ⟨hfree, fun _ _ hv => hv⟩

/-- `blossomSearch Req` satisfies `Search.Complete Req` of `Kekule.lean`. -/
theorem blossomSearch_complete (Req : V → Prop) : (blossomSearch (G := G) Req).Complete Req := by
  classical
  intro M r h
  unfold blossomSearch at h
  split_ifs at h with hfree
  dsimp only at h
  split at h
  · rename_i hres
    obtain ⟨hc1, hc2⟩ := findPath_complete (by simp) (by simp) hfree hres
    exact ⟨hfree, hc1, hc2⟩
  · cases h
  · cases h

end SearchAlgorithm

end ZchemFormal.Graph.Blossom
