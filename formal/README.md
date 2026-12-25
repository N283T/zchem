# Formal models of zchem algorithms

Lean 4 with Mathlib. Each file models one piece of the Zig code and proves
properties of the model; the Zig unit tests named below tie the model to the
code.

```bash
cd formal
lake exe cache get   # Mathlib's compiled files, once
lake build
```

`lake build` also compiles `ZchemFormal/Graph/Axioms.lean` and
`ZchemFormal/Fpindex/Axioms.lean`, which print the axioms of every theorem
listed here. Each line must name only `propext`, `Classical.choice` and
`Quot.sound` (or no axiom at all). There is no `sorry`, no `axiom` and no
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
| `upperSmooth_chain4_not_idempotent` | `TriangleTheorems.lean` | With any monotone, strictly non-associative addition (`add a (add b c) < add (add a b) c`), one pass on the 4-point chain `0 - 1 - 2 - 3` leaves `upper(0, 3) = add (add a b) c` and a second pass strictly lowers it to `add a (add b c)`. |

What this means for the code:

* The lower bound's `else if` (the second rule is not tried when the first
  fired) loses nothing: with non-negative lower bounds and `lower <= upper`
  on the pivot's pairs at most one of the two candidates is positive
  (`lowUpd_eq_max` in `TriangleTheorems.lean`).
* One pass is enough in exact arithmetic. In `f64` it is not a fixpoint bit
  for bit: a second pass can move an upper bound by one unit in the last
  place, because `(a + b) + c` and `a + (b + c)` round differently
  (`upperSmooth_chain4_not_idempotent` proves this mechanism for any monotone
  non-associative addition). The test "in f64 a second smoothing pass can move
  a bound by one ulp" in `src/embed.zig` has an example; RDKit's
  `DoTriangleSmoothing` gives the same bits in both passes. The test "a second
  smoothing pass changes nothing when the sums are exact" is the theorem on
  dyadic numbers.
* The order of the pivots is part of the result in `f64` (it decides how the
  sums associate); the order of `i` and `j` within a pivot is not
  (`pivotStep_char`).
* `tol > 0` with a negative lower bound is outside the theorems: the pass can
  then return `false` for bounds that some distances satisfy. `embed.zig`
  never produces negative lower bounds.
* A matrix of two points with `lower > upper` passes ("smoothing does not
  check a matrix of two points"); RDKit behaves the same.

Not modelled: full IEEE 754 floating-point arithmetic for `triangleSmooth`.
The general soundness/completeness/idempotence statements are over exact
ordered fields; only the non-idempotence mechanism of non-associative addition
(`upperSmooth_chain4_not_idempotent`) is formalized for abstract rounded
addition.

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
| `complete_of_all_scanned` | `Blossom.lean` | Tutte–Berge parity barrier: when `StateInv` holds and every outer (`used`) vertex has been scanned, every blossom has odd cardinality and no matching can cover `root` together with all currently matched required vertices, so neither an augmenting path (`FindPathComplete`) nor a release path exists. |
| `lca_spec`, `markPath_spec`, `contract_inv` | `Blossom.lean` | `lca` finds the highest-rank common blossom base on the two ancestor chains; `markPath` reverses parent links and collects every base and mate strictly above the LCA; blossom contraction (`contract`) preserves `StateInv`, including simple alternating chains for every outer vertex (old and newly promoted). |
| `findPath_sound_aug`, `findPath_sound_release`, `findPath_complete` | `Blossom.lean` | Edmonds' blossom search (`findPath`) terminates in at most `|V| + 1` steps, returns `.aug` only when the `parent` chain is an augmenting path (`FindPathSound`), returns `.release` only when the `parent` chain is a release path (`IsReleasePath`), and returns `.none` only when neither exists (`FindPathComplete` and no release path). |
| `blossomSearch_sound`, `blossomSearch_complete` | `Blossom.lean` | Wrapping `findPath` with path flipping gives a `Search G` (`blossomSearch`) that satisfies `Search.Sound` and `Search.Complete` of `Kekule.lean`, discharging the search hypotheses of `maximum_of_tried_once`, `loop_none`, and `loop_some`. |

The model of `findPath` in `Blossom.lean` abstracts over vertex iteration order
(scanning any unscanned outer vertex rather than a fixed FIFO queue), so the
proof applies to BFS order as implemented in `Matcher.findPath`. To tie the
model to the Zig code (mutable arrays, scratch array reuse across calls, and
`banned` vertices), `src/kekulize.zig` also has brute-force tests:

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

## Fingerprint index

The fingerprint index (`src/fpindex.zig`, `docs/fpindex.md`), in exact
arithmetic (and bounded floating-point rounding in `Rounding.lean`), under
`ZchemFormal/Fpindex/`. `Axioms.lean` there runs `#print axioms` on every
theorem during the build: each of the 80 lines reads
`[propext, Classical.choice, Quot.sound]`.

### The model

A fingerprint is a `Finset ι`. With a query `A` and a target `B`,
`a = |A|`, `b = |B|`, `c = |A ∩ B|`. Scores are rationals, written as
`Metric.score` writes them, special cases included (`tanimoto`, `dice`,
`tversky` in `Basic.lean`); `Metric.bound` is the score at `c = min a b`.
Hits are elements of a linear order in which `x < y` reads "x is the better
hit" (`better` in the Zig code: higher score, then earlier input line).

Not modelled: the binary heap of `TopK` (the model replaces the heap by the
set of the k best, `topK`), the popcount loops, threads, memory. The
theorems say which targets may be left unread; that the code reads the
others correctly is what the unit tests against `bruteForce` check.

### Theorems and the code they are about

Line numbers are those of `src/fpindex.zig` when this was written.

#### `Basic.lean`: scores and popcount bounds (`Metric.score`, `Metric.bound`, lines 761 and 787)

| theorem | statement |
|---|---|
| `card_inter_le_min` | `c ≤ min(a, b)` |
| `le_tverskyDen`, `tverskyDen_pos` | for `α, β ≥ 0` and `c ≤ min(a, b)` the Tversky denominator is `α(a−c) + β(b−c) + c ≥ c` |
| `tversky_mono` | "every measure here grows with c" (the comment on `bound`): for `α, β ≥ 0`, `c ≤ c' ≤ min(a, b)` gives `score(c) ≤ score(c')`, the case "denominator 0, score 1" included |
| `tversky_le_bound`, `tversky_finset_le_bound` | no target with `b` bits scores above `bound(a, b)` |
| `tversky_le_one`, `tversky_nonneg` | scores lie in `[0, 1]` |
| `tanimoto_eq_tversky`, `dice_eq_tversky` | Tanimoto is Tversky(1, 1), Dice is Tversky(1/2, 1/2), special cases included |
| `tanimotoBound_eq`, `tanimoto_le_bound`, `tanimoto_finset_le_bound` | `c/(a+b−c) ≤ min(a,b)/max(a,b)` |
| `diceBound_eq`, `dice_le_bound`, `dice_finset_le_bound` | `2c/(a+b) ≤ 2·min(a,b)/(a+b)` |
| `tverskyBound_of_le`, `tverskyBound_of_ge` | the Tversky bound is `b/(αa + (1−α)b)` for `b ≤ a` and `a/((1−β)a + βb)` for `b ≥ a` |

#### `Bins.lean`: skipping bins (`candidateBins` 875, `Block.active` 1395, `Block.scan` 1414)

| theorem | statement |
|---|---|
| `tversky_skip_sound`, `tanimoto_skip_sound`, `dice_skip_sound`, `skip_bin_sound` | threshold search: `bound(a, b) < T` implies no fingerprint of popcount `b` scores `≥ T` |
| `tverskyBound_mono_below`, `tverskyBound_anti_above`, `tverskyBound_le_self` (and the Tanimoto and Dice forms) | the bound rises with `b` up to `b = a` and falls after it |
| `stop_above`, `stop_below` | `Block.scan`, "beyond every member's popcount the bounds only fall": a bin beyond the popcount of a query that is below a level leaves every bin further out below it |
| `tanimotoBound_ge_iff` | for `0 < T ≤ 1`, `a > 0`: `bound ≥ T` iff `⌈aT⌉ ≤ b ≤ ⌊a/T⌋` |
| `diceBound_ge_iff` | iff `⌈aT/(2−T)⌉ ≤ b ≤ ⌊a(2−T)/T⌋` |
| `tverskyBound_ge_iff` | iff `max(1, ⌈Tαa/(1−T+Tα)⌉) ≤ b` and (`β = 0` or `b ≤ ⌊a(1−T+Tβ)/(Tβ)⌋`) |

The code does not use the closed forms: it evaluates the bound for every
bin. The theorems say that what it keeps is an interval.

#### `TopK.lean`: k-nearest searches (`TopK` 822, `Scanner.scan` 1077, `searchParallel` 1190, `Block.active`, `Block.scan`)

| theorem | statement |
|---|---|
| `topK_eq_of_dominated` | leaving out candidates that `k` kept candidates beat does not change the k best |
| `topK_dominates` | a candidate beaten by `k` candidates is beaten by `k` of the k best: the heap is all the test needs |
| `topK_insert` | `TopK.offer`: the k best after a candidate depend only on the k best before it |
| `topK_skip` | a candidate beaten by `k` heap members need not be offered, or read |
| `skip_of_bound_lt_worst` | the rule of `Scanner.scan` and `Block.active`: heap full and `bound < worst score` (strictly: an equal score may win the tie on the line) means `k` hits beat every target of the bin |
| `dominated_mono` | "the k-th scores only rise": what a heap rejects, every later heap rejects |
| `scan_correct` | **the invariant**: a scan in any order, with any skip rule that only skips candidates beaten by `k` members of the current heap, ends with exactly the k best of all candidates |
| `topK_union` | `searchParallel`: the k best of the union are the k best of the workers' k best |

`Block.scan` stops on a side at the first bin with `active(b) = 0`. That
is `stop_above`/`stop_below` (the bound stays below the level) with
`dominated_mono` (the level stays above the bound), and `scan_correct`
then covers the bins never visited.

#### `Rounding.lean`: doubles (`bound_slack`, line 794)

`fl` is any monotone rounding; `RoundingModel fl u η` adds idempotence,
`fl 0 = 0`, and `|fl x - x| ≤ u · |x| + η` on `|x| ≤ 2²⁰` (satisfied by IEEE
754 binary64 with `u = 2⁻⁵³` and `η = 2⁻¹⁰⁷⁵ ≤ 2⁻¹⁰⁰`).

| theorem | statement |
|---|---|
| `tanimotoFl_mono`, `tanimotoFl_le_bound`, `diceFl_mono`, `diceFl_le_bound` | the computed Tanimoto and Dice scores are monotone in `c`: the computed bound dominates every computed score of the bin exactly, whatever `n_bits`; the slack is not needed for them |
| `tverskyDenFl_anti`, `tverskyFl_mono_of_nonpos` | Tversky with a computed `1 − α − β ≤ 0` and a positive computed denominator at `min(a, b)`: the same, exactly |
| `gFl_abs_sub_le`, `KFl_abs_sub_le`, `tverskyDenFl_abs_sub_le`, `tverskyDenFl_pos` | for `RoundingModel fl u η` with `0 ≤ α, β ≤ 1`, `fl α = α`, `fl β = β`, `a, b ≤ 65536`, `u ≤ 2⁻⁵³`, `η ≤ 2⁻¹⁰⁰`: step-by-step error bounds on `g`, `K`, and the denominator, and positivity of the computed denominator whenever the exact denominator is positive |
| `tverskyFl_abs_sub_le`, `tverskyFl_abs_sub_lt_half_slack` | for all `0 ≤ c ≤ min(a, b)` (all edge cases included), `|tverskyFl - tversky| ≤ 10u + 200000η < 5e-10 = bound_slack / 2` |
| `tverskyFl_mono_slack`, `tverskyFl_le_bound_slack` | the computed Tversky score is monotone up to `bound_slack = 1e-9` and never exceeds the computed bound plus `bound_slack` |
| `tverskyFl_skip_sound`, `tverskyFl_neededCommon_sound` | bin skipping (`bound + bound_slack < threshold`) and `neededCommon` bisection with `bound_slack` never drop a target whose computed score reaches `threshold` |

The rounding proof is now completely formalized in Lean for `0 ≤ α, β ≤ 1`
and `n_bits ≤ 65536`, and `src/fpindex.zig` validates Tversky weights against
`[0, 1]` at metric construction and search entry (returning
`error.InvalidMetric` outside `[0, 1]`, checked by the test `"Metric.bound and
search reject Tversky weights outside [0, 1]"`).

#### `Pruning.lean`: early exits (`neededCommon` 929, `Sieve` 967, `Scanner.scanSieve` 1104, `Block.scanBinGroups` 1487)

| theorem | statement |
|---|---|
| `card_inter_le_prefix` | with `P` the positions read: `c ≤ |A∩B∩P| + min(|A∖P|, |B∖P|)` |
| `card_inter_le_prefix_query`, `card_inter_le_prefix_target` | the two sides alone; `scanSieve` uses the query's, `scanBinGroups` both |
| `card_inter_le_union_prefix`, `abandon_union_sound` | with `U ⊇ A` (the union of a block's queries), `|U∩B∩P|` may replace `|A∩B∩P|`: a bound shared by a block. Proved, not used by the code |
| `abandon_sound` | threshold search: if that bound is at most `m` and `score(a, b, m) < T`, the target is no hit |
| `abandon_topK_sound` | k search: if `score(a, b, m)` is below the score of every hit of a full heap, `k` hits beat the target (then `scan_correct`) |
| `tversky_ge_iff`, `tanimoto_ge_iff`, `dice_ge_iff` | the common bits a level needs, exactly: Tanimoto `c ≥ ⌈T(a+b)/(1+T)⌉`, Dice `c ≥ ⌈T(a+b)/2⌉`, Tversky `T(αa+βb) ≤ c(1 − T(1−α−β))` |

`neededCommon` finds that count by bisection on the computed score rather
than from the closed form, so that it agrees with the comparison a hit
goes through; its comment says why the slack makes this safe for Tversky.
