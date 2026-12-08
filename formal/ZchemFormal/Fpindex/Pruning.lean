module

public import ZchemFormal.Fpindex.Bins
public import ZchemFormal.Fpindex.TopK

/-!
Pruning inside a bin: giving up on a target after reading part of it.

A fingerprint is read in groups of words. With `P` the bit positions read
so far, the bits a query `A` and a target `B` share are at most those they
share inside `P` plus what either still has outside `P`. Once that total
is below the number of common bits the threshold (or the k-th score)
needs, the target cannot be a hit and the rest of it is not read.

Zig: `neededCommon`, `Sieve`, `Scanner.scanSieve` (the words where the query
has most bits first), `groupRests`, `Block.scanBinGroups` (groups of eight
words in file order) in `src/fpindex.zig`.
-/

@[expose] public section

namespace Zchem.Fpindex

section Counting

variable {ι : Type*} [DecidableEq ι]

/-- **Partial-scan bound.** After the positions `P`:
`|A ∩ B| ≤ |A ∩ B ∩ P| + min(|A \ P|, |B \ P|)`. -/
theorem card_inter_le_prefix (A B P : Finset ι) :
    (A ∩ B).card ≤ (A ∩ B ∩ P).card + min (A \ P).card (B \ P).card := by
  have h := Finset.card_inter_add_card_sdiff (A ∩ B) P
  have hA : ((A ∩ B) \ P).card ≤ (A \ P).card :=
    Finset.card_le_card (Finset.sdiff_subset_sdiff Finset.inter_subset_left le_rfl)
  have hB : ((A ∩ B) \ P).card ≤ (B \ P).card :=
    Finset.card_le_card (Finset.sdiff_subset_sdiff Finset.inter_subset_right le_rfl)
  have := le_min hA hB
  omega

/-- The query side alone: `|A ∩ B| ≤ |A ∩ B ∩ P| + |A \ P|`. The remaining
popcounts of the query are computed once per query. -/
theorem card_inter_le_prefix_query (A B P : Finset ι) :
    (A ∩ B).card ≤ (A ∩ B ∩ P).card + (A \ P).card :=
  (card_inter_le_prefix A B P).trans (Nat.add_le_add_left (min_le_left _ _) _)

/-- The target side alone: `|A ∩ B| ≤ |A ∩ B ∩ P| + (|B| - |B ∩ P|)`. The
target's popcount is that of its bin, so `|B \ P|` costs one popcount of
the words read, shared by every query of a block. -/
theorem card_inter_le_prefix_target (A B P : Finset ι) :
    (A ∩ B).card ≤ (A ∩ B ∩ P).card + (B.card - (B ∩ P).card) := by
  have h := card_inter_le_prefix A B P
  have hB := Finset.card_inter_add_card_sdiff B P
  have := min_le_right (A \ P).card (B \ P).card
  omega

/-- **A bound shared by a block of queries.** With `U` any superset of the
query (the union of the queries of a block), the bits of `U` the target has
inside `P` bound the common bits of each query there. -/
theorem card_inter_le_union_prefix {A U : Finset ι} (B P : Finset ι) (hU : A ⊆ U) :
    (A ∩ B).card ≤ (U ∩ B ∩ P).card + min (A \ P).card (B \ P).card := by
  have h := card_inter_le_prefix A B P
  have hsub : A ∩ B ∩ P ⊆ U ∩ B ∩ P :=
    Finset.inter_subset_inter (Finset.inter_subset_inter hU le_rfl) le_rfl
  have := Finset.card_le_card hsub
  omega

end Counting

section Scores

variable {α β t : ℚ} {a b c m : ℕ}

/-- A target whose common bits cannot exceed `m`, where even `m` common
bits score below the level, scores below the level. -/
theorem tversky_lt_of_le (hα : 0 ≤ α) (hβ : 0 ≤ β) (hcm : c ≤ m) (hma : m ≤ a) (hmb : m ≤ b)
    (h : tversky α β a b m < t) : tversky α β a b c < t :=
  lt_of_le_of_lt (tversky_mono hα hβ hcm hma hmb) h

/-- **Early exit, threshold search.** `Scanner.scanSieve` leaves a target
when the common bits read plus the smaller of the two remainders is below
`need`, the least `c` that reaches the level; that is, at most some `m`
with `score(a, b, m) < T`. Such a target is no hit. -/
theorem abandon_sound {ι : Type*} [DecidableEq ι] (A B P : Finset ι)
    (hα : 0 ≤ α) (hβ : 0 ≤ β)
    (hm : (A ∩ B ∩ P).card + min (A \ P).card (B \ P).card ≤ m)
    (hma : m ≤ A.card) (hmb : m ≤ B.card)
    (h : tversky α β A.card B.card m < t) :
    tversky α β A.card B.card (A ∩ B).card < t :=
  tversky_lt_of_le hα hβ ((card_inter_le_prefix A B P).trans hm) hma hmb h

/-- The same with the shared bound of a block (`U ⊇ A`). -/
theorem abandon_union_sound {ι : Type*} [DecidableEq ι] {A U : Finset ι} (B P : Finset ι)
    (hU : A ⊆ U) (hα : 0 ≤ α) (hβ : 0 ≤ β)
    (hm : (U ∩ B ∩ P).card + min (A \ P).card (B \ P).card ≤ m)
    (hma : m ≤ A.card) (hmb : m ≤ B.card)
    (h : tversky α β A.card B.card m < t) :
    tversky α β A.card B.card (A ∩ B).card < t :=
  tversky_lt_of_le hα hβ ((card_inter_le_union_prefix B P hU).trans hm) hma hmb h

/-! ## The common bits a level needs, in closed form

The code finds `need` by bisection on the computed score, so that it
agrees with the comparison a hit goes through; these are the exact
values. -/

/-- Tversky: `c` common bits reach `T` iff `T (α a + β b) ≤ c (1 - T (1 - α - β))`. -/
theorem tversky_ge_iff (hα : 0 ≤ α) (hβ : 0 ≤ β) (hc : 0 < c) (hca : c ≤ a) (hcb : c ≤ b) :
    t ≤ tversky α β a b c ↔ t * (α * a + β * b) ≤ c * (1 - t * (1 - α - β)) := by
  have hd := tverskyDen_pos hα hβ hc hca hcb
  rw [tversky_eq_div hα hβ hc hca hcb, le_div_iff₀ hd]
  unfold tverskyDen
  constructor <;> intro h <;> linarith

/-- Tanimoto: `c` common bits reach `T` iff `c ≥ ⌈T (a + b) / (1 + T)⌉`. -/
theorem tanimoto_ge_iff (ht : 0 < t) (hab : 0 < a + b) (hca : c ≤ a) (hcb : c ≤ b) :
    t ≤ tanimoto a b c ↔ ⌈t * ((a : ℚ) + b) / (1 + t)⌉₊ ≤ c := by
  have hcaq : (c : ℚ) ≤ a := by exact_mod_cast hca
  have hcbq : (c : ℚ) ≤ b := by exact_mod_cast hcb
  have habq : (0 : ℚ) < (a : ℚ) + b := by exact_mod_cast hab
  have hc0 : (0 : ℚ) ≤ c := by positivity
  have hden : (0 : ℚ) < (a : ℚ) + b - c := by
    rcases Nat.eq_zero_or_pos c with rfl | hc
    · simpa using habq
    · have : (0 : ℚ) < c := by exact_mod_cast hc
      linarith
  have h1t : (0 : ℚ) < 1 + t := by linarith
  unfold tanimoto
  have hne : ¬(a + b = 0) := by omega
  simp only [hne, ↓reduceIte]
  rw [le_div_iff₀ hden, Nat.ceil_le, div_le_iff₀ h1t]
  constructor <;> intro h <;> linarith

/-- Dice: `c` common bits reach `T` iff `c ≥ ⌈T (a + b) / 2⌉`. -/
theorem dice_ge_iff (hab : 0 < a + b) :
    t ≤ dice a b c ↔ ⌈t * ((a : ℚ) + b) / 2⌉₊ ≤ c := by
  have habq : (0 : ℚ) < (a : ℚ) + b := by exact_mod_cast hab
  unfold dice
  simp only [hab, ↓reduceIte]
  rw [le_div_iff₀ habq, Nat.ceil_le, div_le_iff₀ (by norm_num : (0 : ℚ) < 2)]
  constructor <;> intro h <;> linarith

end Scores

/-! ## Early exit in a k search

The level is the score of the worst hit in a full heap, which only rises
(`dominated_mono`). A target whose score is at most `B < worst` is beaten
by all `k` hits of the heap (`skip_of_bound_lt_worst`), so leaving it
unread, like leaving it unoffered, does not change the result
(`scan_correct`). -/

/-- **Early exit, k search.** A target that cannot share more than `m`
bits, where `m` common bits score strictly below every hit of a full heap,
is beaten by `k` hits: it may be left unread. -/
theorem abandon_topK_sound {ι κ : Type*} [DecidableEq ι] [LinearOrder κ]
    (score : κ → ℚ) (hscore : ∀ u v, score v < score u → u < v)
    {α β : ℚ} {k m : ℕ} {H : Finset κ} {x : κ} (A B P : Finset ι)
    (hα : 0 ≤ α) (hβ : 0 ≤ β)
    (hx : score x = tversky α β A.card B.card (A ∩ B).card)
    (hm : (A ∩ B ∩ P).card + min (A \ P).card (B \ P).card ≤ m)
    (hma : m ≤ A.card) (hmb : m ≤ B.card)
    (hfull : H.card = k) (hworst : ∀ h ∈ H, tversky α β A.card B.card m < score h) :
    k ≤ (betterThan H x).card := by
  apply skip_of_bound_lt_worst score hscore hfull hworst
  rw [hx]
  exact tversky_mono hα hβ ((card_inter_le_prefix A B P).trans hm) hma hmb

end Zchem.Fpindex
