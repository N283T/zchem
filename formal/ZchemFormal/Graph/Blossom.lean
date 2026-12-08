import ZchemFormal.Graph.Matching

/-!
# The blossom search of `Matcher.findPath`: state and invariants

`Matching.lean` and `Kekule.lean` prove what a search from a root has to
decide and that the loops around it are right. The search itself
(`findPath`, `lca`, `markPath`, `markBlossom` in `src/kekulize.zig`:
Edmonds' algorithm with blossoms kept as a `base` array) is **not verified
here**. This file states, as definitions, the invariants its correctness
rests on, and the two properties `Search.Sound` and `Search.Complete` of
`Kekule.lean` ask of it. They are conjectures about the Zig code, listed
as such in `formal/README.md`; the unit tests of `kekulize.zig` check them
against brute force on every graph of up to six vertices and on random
graphs of up to fourteen.

Nothing in this file is a theorem.
-/

namespace ZchemFormal.Graph.Blossom

-- The theorems are about finite graphs with decidable equality of
-- vertices, as in the code, also where only a proof needs them.
set_option linter.unusedDecidableInType false
set_option linter.unusedFintypeInType false

variable {V : Type*} [DecidableEq V] {G : SimpleGraph V}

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

/-- The invariants of the search between two iterations of the loop over
the queue. -/
structure Invariant (M : Matching G) (s : State V) : Prop where
  /-- The root is free and outer. -/
  root_free : M.mate s.root = none
  root_used : s.used s.root
  /-- `used` is exactly "outer": the vertices that are or were in the
  queue. -/
  used_iff : ∀ v, s.used v ↔ Outer M s v
  /-- A parent pointer is an edge of the graph outside the matching. Inside
  a blossom it points around the odd cycle (`markPath`), elsewhere from an
  inner vertex to the outer vertex that reached it. -/
  parent_adj : ∀ v p, s.parent v = some p → G.Adj v p ∧ M.mate v ≠ some p
  /-- `base` names one vertex per blossom (a vertex outside every blossom
  is its own base), and that vertex is outer. -/
  base_idem : ∀ v, s.base (s.base v) = s.base v
  base_used : ∀ v, s.used v → s.used (s.base v)
  /-- A blossom with more than one vertex consists of outer vertices only:
  contracting it made its inner vertices outer (`joining` in `findPath`). -/
  blossom_used : ∀ v, s.base v ≠ v → s.used v
  /-- A blossom is closed under the matching except at its base, whose
  partner (if any) lies outside: the base is where the blossom hangs from
  the tree. -/
  blossom_matched : ∀ v m, v ≠ s.base v → M.mate v = some m → s.base m = s.base v
  /-- What makes a found path usable: from a vertex `t` that an outer
  vertex `v` has just reached (`parent[t] = v`), the parent and match
  pointers lead back to the root along a path that visits no vertex twice
  and alternates: the list of pairs `Chain` reads is an alternating path
  from the root in the sense of `AltTail`, apart from the freeness of its
  end. This is the property `markPath` has to preserve when it redirects
  the parent pointers of a new blossom. -/
  chain : ∀ t v, s.parent t = some v → s.used v → ¬s.used t →
    ∃ p, Chain M s t p ∧ (verts p).Nodup ∧ ∀ q ∈ p, G.Adj q.1 q.2
  /-- No edge joins two scanned outer vertices of different blossoms, and
  every neighbour of a scanned outer vertex is its partner, in its
  blossom, or labelled: scanning is complete. With an empty queue this is
  the certificate that the root has no augmenting path. -/
  scanned_closed : ∀ v w, s.scanned v → G.Adj v w → M.mate v ≠ some w →
    s.base v = s.base w ∨ (¬Outer M s w ∧ s.parent w ≠ none)

/-- **Conjecture (soundness of `findPath`).** When `findPath root` returns
the vertex `v` without `release_optional`, the chain from `v` is an
augmenting path from the root. -/
def FindPathSound (M : Matching G) (s : State V) (v : V) : Prop :=
  ∃ p, Chain M s v p ∧ IsAugPath M s.root p

/-- **Conjecture (completeness of `findPath`).** When `findPath root`
returns `null`, the root has no augmenting path. -/
def FindPathComplete (M : Matching G) (root : V) : Prop :=
  ¬∃ p, IsAugPath M root p

end ZchemFormal.Graph.Blossom
