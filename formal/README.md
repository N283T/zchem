# Formal models of zchem algorithms

Lean 4 with Mathlib. Each file models one piece of the Zig code and proves
properties of the model; the Zig unit tests named below tie the model to the
code.

```bash
cd formal
lake exe cache get   # Mathlib's compiled files, once
lake build
```

`lake build` also compiles `ZchemFormal/Graph/Axioms.lean`, which prints the
axioms of every theorem listed here. Each line must name only `propext`,
`Classical.choice` and `Quot.sound`. There is no `sorry`, no `axiom` and no
`native_decide` in the project.

## Graph

Files in `ZchemFormal/Graph/`. Two subjects: triangle smoothing of distance
bounds (`triangleSmooth` in `src/embed.zig`) and matchings (`Matcher` and
`kekulize` in `src/kekulize.zig`).

### Triangle smoothing (`embed.triangleSmooth`)

The model (`TriangleSmooth.lean`) is the function as written, over any
linearly ordered field: a matrix `v` with the upper bound of a pair at
`v[min][max]` and the lower bound at `v[max][min]`, the loops `k`, `i`,
`j > i` in the code's order, the lower update with its `if ... else if`, the
check `lower - upper > tol` on the pair just written, and the early return
(`smooth tol v = none` is `return false`).

| Theorem | File | Says |
| --- | --- | --- |
| `pivotStep_char` | `TriangleSmooth.lean` | During one pivot `k`, every pair `i < j` (both different from `k`) is replaced by a function of its own two cells and the four cells of `(i,k)` and `(j,k)` *as they were before the pivot*; the pivot's cells and the diagonal do not change. Uses no arithmetic, so it holds for `f64` too: the order of the `i` and `j` loops cannot change a single bit. |
| `smooth_sound` | `TriangleTheorems.lean` | Soundness. Distances `d` (symmetric, triangle inequality) within the input bounds make the pass return `true`, and they are within the output bounds. For `tol <= 0` without any condition; for `tol > 0` if no lower bound is negative. |
| `smooth_none_infeasible` | `TriangleTheorems.lean` | The contradiction test is sound: `false` means that no such `d` exists (same condition on `tol`). |
| `smooth_closed` | `TriangleTheorems.lean` | For input with non-negative bounds and `lower <= upper` (`InputOk`), `tol <= 0` and result `true`: the output is `Good`: symmetric, non-negative, `lower <= upper`, `U(i,j) <= U(i,k) + U(k,j)` and `L(i,j) >= L(i,k) - U(k,j)` for all `i, j, k`. |
| `smooth_tighter` | `TriangleTheorems.lean` | The output bounds are within the input bounds. |
| `smooth_tightest` | `TriangleTheorems.lean` | Any pair of bounds that is closed under the two rules (`Closed`) and within the input contains the output: the output is the tightest closed pair. |
| `smooth_idempotent` | `TriangleTheorems.lean` | One pass is a fixpoint: smoothing the output again returns it unchanged. |
| `smooth_feasible`, `smooth_some_iff_feasible` | `TriangleTheorems.lean` | With `tol <= 0` and `InputOk`, `true` is returned exactly when some `d` fits the bounds; the output's upper bounds are one. |
| `consistent_of_smooth_some` | `TriangleTheorems.lean` | With three or more points and `tol <= 0`, `true` implies `lower <= upper` for every input pair: the check on written pairs misses none. |
| `smooth_two` | `TriangleTheorems.lean` | With two points nothing is ever checked: the pass returns `true` and the matrix as it was, whatever the bounds. |

What this means for the code:

* The lower bound's `else if` (the second rule is not tried when the first
  fired) loses nothing: with non-negative lower bounds and `lower <= upper`
  on the pivot's pairs at most one of the two candidates is positive
  (`lowUpd_eq_max` in `TriangleTheorems.lean`).
* One pass is enough in exact arithmetic. In `f64` it is not a fixpoint bit
  for bit: a second pass can move an upper bound by one unit in the last
  place, because `(a + b) + c` and `a + (b + c)` round differently. The test
  "in f64 a second smoothing pass can move a bound by one ulp" in
  `src/embed.zig` has an example; RDKit's `DoTriangleSmoothing` gives the
  same bits in both passes. The test "a second smoothing pass changes nothing
  when the sums are exact" is the theorem on dyadic numbers.
* The order of the pivots is part of the result in `f64` (it decides how the
  sums associate); the order of `i` and `j` within a pivot is not
  (`pivotStep_char`).
* `tol > 0` with a negative lower bound is outside the theorems: the pass can
  then return `false` for bounds that some distances satisfy. `embed.zig`
  never produces negative lower bounds.
* A matrix of two points with `lower > upper` passes ("smoothing does not
  check a matrix of two points"); RDKit behaves the same.

Not modelled: floating point. Every statement about `<=` between sums is a
statement about exact numbers.

### Matchings (`kekulize.Matcher`, `kekulize.kekulize`)

`Matching G` (`Matching.lean`) is the array `match` of `Matcher`: a partner
or none for every vertex, symmetric, along edges of `G`. An augmenting path
is a list of pairs `(a1, b1), ..., (ak, bk)` with `a1` the free root, every
`(ai, bi)` an edge, `bi` matched to `a(i+1)`, `bk` free and the `ai`
distinct; `exists_flip` is the walk `v = match[to]; match[to] = v; ...` at
the end of `Matcher.augment`.

| Theorem | File | Says |
| --- | --- | --- |
| `kekule_iff_perfectMatching` | `Kekule.lean` | A Kekule structure of a set of atoms (every atom with exactly one double bond, `KekuleStructure`) exists exactly when the graph has a perfect matching in Mathlib's sense (`SimpleGraph.Subgraph.IsPerfectMatching`). |
| `kekule_iff_mate` | `Kekule.lean` | ... and exactly when some `match` array has no free vertex: what `kekulize` looks for. |
| `exists_flip` | `Matching.lean` | Flipping along an augmenting path gives a matching that covers the root, the end and every vertex covered before. |
| `augPath_iff_cover` | `Matching.lean` | From a free vertex `u` there is an augmenting path exactly when some matching covers `u` and every vertex covered now. This is the specification of `Matcher.augment` in the plain mode, without any mention of paths; the brute-force test uses it. |
| `no_augPath_later` | `Matching.lean` | Each root once: if there is no augmenting path from `u` now, there is none after any number of later augmentations. |
| `no_perfect_of_no_augPath` | `Matching.lean` | A failed search from a free vertex proves that no perfect matching exists: `kekulize` may return `error.KekulizeFailure` at the first failure. |
| `berge`, `maximum_iff_no_augPath` | `Berge.lean` | Berge's lemma: a matching is of maximum size exactly when it has no augmenting path. |
| `maximum_of_tried_once` | `Berge.lean` | The first loop of `kekulize` (`for (0..n) |v| _ = matcher.augment(v)`, failures ignored) ends with a maximum matching. |
| `exists_flip_release`, `release_iff_cover` | `Kekule.lean` | The mode `release_optional`: a search from a free root may also end at an outer vertex whose partner is optional, which then becomes free. Such a path or an augmenting path exists exactly when some matching covers the root and every *required* vertex covered now. |
| `loop_none`, `loop_some` | `Kekule.lean` | The second and third loop of `kekulize` (and `aromaticity.forcedDummies`), for any search that is sound and complete in the sense above: a failure means no matching covers all required vertices; success means all roots are covered and no required vertex was lost. The loop does not need the first phase to have found a maximum matching. |

The theorems are about *any* search that returns a path when one exists.
That `Matcher.findPath` is such a search is not proved here:

**Conjecture (not proved).** `Matcher.findPath(root)` terminates, returns a
vertex only if the `parent` chain from it is an augmenting path (or a
release path in the mode `release_optional`), and returns `null` only if
there is none. `Blossom.lean` states this as the definitions
`FindPathSound` and `FindPathComplete`, together with the invariants of the
search (`Invariant`: `base` is constant on blossoms, `used` vertices are
outer, `parent` chains alternate and reach the root) as documented Lean
definitions. They are definitions, not theorems; nothing depends on them.

In place of the proof there is a test, in `src/kekulize.zig`:

* "Matcher against brute force on every graph of up to six vertices": every
  labelled graph, every number of optional vertices, the three phases of
  `kekulize` replayed; every call of `augment` is compared with
  `augPath_iff_cover` / `release_iff_cover` evaluated by a subset dynamic
  programme, the size after phase one with the maximum, and a fresh
  `Matcher` with the reused one (the scratch arrays left by an earlier search
  do not matter).
* "Matcher against brute force on random graphs of up to fourteen vertices":
  the same on random graphs with shuffled adjacency lists.
* "a banned vertex is as good as removed".

The same check was run once, without a difference, on every labelled graph
of seven vertices (2^21 graphs, every number of optional vertices) and of
eight vertices (2^28 graphs without optional vertices, a fifth of them also
with one to four). It took twelve minutes in a ReleaseFast build and is not
part of `zig build test`.
