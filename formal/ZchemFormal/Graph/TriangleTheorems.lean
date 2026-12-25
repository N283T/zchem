import ZchemFormal.Graph.TriangleSmooth

/-!
# Triangle bound smoothing: what the pass guarantees

Theorems about `smooth` (the model of `triangleSmooth` in `src/embed.zig`).

For any tolerance:

* `smooth_sound`: a metric within the input bounds is within the output
  bounds, and the pass does not stop on such an input;
* `smooth_none_infeasible`: `false` is only returned when no metric is
  within the input bounds.

Without tolerance (`tol ≤ 0`), for non-negative consistent input bounds:

* `smooth_closed`: the output upper bounds satisfy the triangle inequality,
  the output lower bounds the inverse triangle inequality *with the final
  upper bounds*, and every lower bound is at most its upper bound;
* `smooth_tightest`: the output is the tightest such pair of bounds;
* `smooth_idempotent`: a second pass changes nothing;
* `smooth_feasible`, `smooth_some_iff_feasible`: `true` is returned exactly
  when some metric is within the input bounds (the output upper bounds are
  one).

`consistent_of_smooth_some` and `smooth_two` are about the one case the
check misses: two points.
-/

namespace ZchemFormal.Graph.Triangle

set_option linter.unusedSectionVars false

variable {n : ℕ} {α : Type*} [Field α] [LinearOrder α] [IsStrictOrderedRing α]

/-! ## The loop body on numbers -/

private theorem ifNeg {β : Type*} {c : Prop} [Decidable c] {a b : β} (h : ¬c) :
    (if c then a else b) = b := by simp [h]

theorem upUpd_eq_min (up sum : α) : upUpd up sum = min up sum := by
  unfold upUpd
  split_ifs with h
  · exact (min_eq_right h.le).symm
  · exact (min_eq_left (not_lt.mp h)).symm

theorem le_lowUpd (lo d1 d2 : α) : lo ≤ lowUpd lo d1 d2 := by
  unfold lowUpd
  split_ifs with h1 h2
  · exact h1.le
  · exact h2.le
  · exact le_refl _

/-- With a non-negative lower bound and consistent bounds on the two pairs
with the pivot (`d1 + d2 ≤ 0`), the `else if` of the code loses nothing:
the update is the maximum of the three. -/
theorem lowUpd_eq_max {lo d1 d2 : α} (h0 : 0 ≤ lo) (hs : d1 + d2 ≤ 0) :
    lowUpd lo d1 d2 = max lo (max d1 d2) := by
  unfold lowUpd
  split_ifs with h1 h2
  · rw [max_eq_left (by linarith : d2 ≤ d1), max_eq_right h1.le]
  · rw [max_eq_right (by linarith [not_lt.mp h1] : d1 ≤ d2), max_eq_right h2.le]
  · exact (max_eq_left (max_le (not_lt.mp h1) (not_lt.mp h2))).symm

theorem pairDecide_of_tol_nonpos {tol up lo : α} {p : α × α} (ht : tol ≤ 0)
    (h : pairDecide tol up lo = some p) : p = (up, lo) ∧ lo ≤ up := by
  unfold pairDecide at h
  rw [ifNeg (fun c => absurd c.1 (not_lt.mpr ht))] at h
  split_ifs at h with c
  cases h
  exact ⟨rfl, by linarith [not_lt.mp c]⟩

theorem pairDecide_fix {tol up lo : α} (ht : tol ≤ 0) (hc : lo ≤ up) :
    pairDecide tol up lo = some (up, lo) := by
  unfold pairDecide
  rw [ifNeg (fun c => absurd c.1 (not_lt.mpr ht)), ifNeg (by linarith)]

/-- The loop body keeps a distance `dij` that is within the bounds and
obeys the triangle inequalities within the new bounds, and does not stop. -/
theorem pairVal_sound {tol up0 lo0 uik lik ukj ljk dij dik dkj : α}
    (h0 : lo0 ≤ dij) (h0' : dij ≤ up0) (h1 : lik ≤ dik) (h1' : dik ≤ uik)
    (h2 : ljk ≤ dkj) (h2' : dkj ≤ ukj)
    (t1 : dij ≤ dik + dkj) (t2 : dik ≤ dij + dkj) (t3 : dkj ≤ dik + dij)
    (hl : tol ≤ 0 ∨ 0 ≤ lo0) :
    ∃ up lo, pairVal tol up0 lo0 uik lik ukj ljk = some (up, lo) ∧
      lo ≤ dij ∧ dij ≤ up ∧ lo0 ≤ lo := by
  have hup : dij ≤ upUpd up0 (uik + ukj) := by
    rw [upUpd_eq_min]; exact le_min h0' (by linarith)
  have hlo : lowUpd lo0 (lik - ukj) (ljk - uik) ≤ dij := by
    unfold lowUpd; split_ifs <;> linarith
  have hlo0 := le_lowUpd lo0 (lik - ukj) (ljk - uik)
  refine ⟨_, _, ?_, hlo, hup, hlo0⟩
  unfold pairVal pairDecide
  rw [ifNeg, ifNeg (by linarith)]
  rintro ⟨c1, c2, -⟩
  rcases hl with hl | hl
  · exact absurd c1 (not_lt.mpr hl)
  · exact absurd c2 (not_lt.mpr (div_nonpos_of_nonpos_of_nonneg (by linarith) (by linarith)))

/-! ## Soundness, for any tolerance -/

/-- A symmetric function with the triangle inequality. (Nothing is asked of
`d i i`, and nothing about signs: the fewer conditions, the stronger the
soundness theorems.) -/
structure IsMetric (d : Fin n → Fin n → α) : Prop where
  symm : ∀ i j, d i j = d j i
  tri : ∀ i j k, d i j ≤ d i k + d k j

/-- `d` is within the bounds of `v`. -/
def Sat (d : Fin n → Fin n → α) (v : Mat n α) : Prop :=
  ∀ i j, i < j → v j i ≤ d i j ∧ d i j ≤ v i j

/-- No lower bound is negative. -/
def NonnegLower (v : Mat n α) : Prop := ∀ i j, i < j → 0 ≤ v j i

theorem Sat.bounds {d : Fin n → Fin n → α} {v : Mat n α} (hs : Sat d v) (hd : IsMetric d)
    {i j : Fin n} (hij : i ≠ j) : lower v i j ≤ d i j ∧ d i j ≤ upper v i j := by
  rcases lt_or_gt_of_ne hij with h | h
  · rw [upper_of_lt v h, lower_of_lt v h]; exact hs i j h
  · rw [upper_comm, lower_comm, upper_of_lt v h, lower_of_lt v h, hd.symm i j]; exact hs j i h

theorem pairStep_sound {d : Fin n → Fin n → α} (hd : IsMetric d) {tol : α} {k i j : Fin n}
    {v : Mat n α} (hij : i < j) (hik : i ≠ k) (hjk : j ≠ k) (hs : Sat d v)
    (hl : tol ≤ 0 ∨ NonnegLower v) :
    ∃ w, pairStep tol k i j (upper v i k) (lower v i k) v = some w ∧ Sat d w ∧
      (tol ≤ 0 ∨ NonnegLower w) ∧ upper w i k = upper v i k ∧ lower w i k = lower v i k := by
  have b0 := hs i j hij
  have b1 := hs.bounds hd hik
  have b2 := hs.bounds hd hjk
  have t1 := hd.tri i j k
  have t2 := hd.tri i k j
  have t3 := hd.tri k j i
  have s1 := hd.symm k j
  have s2 := hd.symm j i
  have s3 := hd.symm k i
  obtain ⟨up, lo, hp, hlo, hup, hlo0⟩ :=
    pairVal_sound (tol := tol) b0.1 b0.2 b1.1 b1.2 b2.1 b2.2 (dkj := d j k)
      (by linarith) (by linarith) (by linarith) (hl.imp id fun h => h i j hij)
  refine ⟨write v i j up lo, by unfold pairStep; rw [hp]; rfl, ?_, ?_, ?_, ?_⟩
  · intro x y hxy
    by_cases hxi : x = i ∧ y = j
    · obtain ⟨rfl, rfl⟩ := hxi
      rw [write_up, write_lo v hij.ne]; exact ⟨hlo, hup⟩
    · rw [write_of_ne v _ _ (fun h => absurd hxy (by rw [h.1, h.2]; exact not_lt.mpr hij.le))
          (fun h => hxi ⟨h.2, h.1⟩),
        write_of_ne v _ _ hxi (fun h => absurd hxy (by rw [h.1, h.2]; exact not_lt.mpr hij.le))]
      exact hs x y hxy
  · refine hl.imp id fun hnn x y hxy => ?_
    by_cases hxi : x = i ∧ y = j
    · obtain ⟨rfl, rfl⟩ := hxi
      rw [write_lo v hij.ne]; exact le_trans (hnn _ _ hij) hlo0
    · rw [write_of_ne v _ _ (fun h => absurd hxy (by rw [h.1, h.2]; exact not_lt.mpr hij.le))
          (fun h => hxi ⟨h.2, h.1⟩)]
      exact hnn x y hxy
  · exact upper_congr (write_of_ne v _ _ (fun h => hjk h.2.symm) (fun h => hij.ne h.1))
      (write_of_ne v _ _ (fun h => hik h.1.symm) (fun h => hjk h.1.symm))
  · exact lower_congr (write_of_ne v _ _ (fun h => hjk h.2.symm) (fun h => hij.ne h.1))
      (write_of_ne v _ _ (fun h => hik h.1.symm) (fun h => hjk h.1.symm))

theorem rowStep_sound {d : Fin n → Fin n → α} (hd : IsMetric d) {tol : α} {k i : Fin n}
    {v : Mat n α} (hik : i ≠ k) (hs : Sat d v) (hl : tol ≤ 0 ∨ NonnegLower v) :
    ∃ w, rowStep tol k i v = some w ∧ Sat d w ∧ (tol ≤ 0 ∨ NonnegLower w) := by
  obtain ⟨w, hw, hp⟩ := foldlM_total
    (fun w j => pairStep tol k i j (upper v i k) (lower v i k) w)
    (fun w => Sat d w ∧ (tol ≤ 0 ∨ NonnegLower w) ∧
      upper w i k = upper v i k ∧ lower w i k = lower v i k)
    ((List.finRange n).filter fun j => i < j ∧ j ≠ k) v ⟨hs, hl, rfl, rfl⟩
    (by
      intro s j hj ⟨hs', hl', hu, hlw⟩
      have hj' : i < j ∧ j ≠ k := by simpa using hj
      obtain ⟨w, h1, h2, h3, h4, h5⟩ := pairStep_sound hd (tol := tol) hj'.1 hik hj'.2 hs' hl'
      rw [hu, hlw] at h1
      exact ⟨w, h1, h2, h3, h4.trans hu, h5.trans hlw⟩)
  exact ⟨w, hw, hp.1, hp.2.1⟩

theorem pivotStep_sound {d : Fin n → Fin n → α} (hd : IsMetric d) {tol : α} {k : Fin n}
    {v : Mat n α} (hs : Sat d v) (hl : tol ≤ 0 ∨ NonnegLower v) :
    ∃ w, pivotStep tol k v = some w ∧ Sat d w ∧ (tol ≤ 0 ∨ NonnegLower w) :=
  foldlM_total (fun w i => rowStep tol k i w) (fun w => Sat d w ∧ (tol ≤ 0 ∨ NonnegLower w))
    _ v ⟨hs, hl⟩ (by
      intro s i hi ⟨hs', hl'⟩
      exact rowStep_sound hd (by simpa using hi) hs' hl')

/-- **Soundness.** A metric within the input bounds is within the output
bounds, and the pass does not stop: no feasible point is lost. With a
tolerance (`0 < tol`) this needs the lower bounds to be non-negative, as
they are in zchem. -/
theorem smooth_sound {d : Fin n → Fin n → α} (hd : IsMetric d) {tol : α} {v : Mat n α}
    (hs : Sat d v) (hl : tol ≤ 0 ∨ NonnegLower v) : ∃ w, smooth tol v = some w ∧ Sat d w := by
  obtain ⟨w, hw, hp⟩ := foldlM_total (fun w k => pivotStep tol k w)
    (fun w => Sat d w ∧ (tol ≤ 0 ∨ NonnegLower w)) (List.finRange n) v ⟨hs, hl⟩
    (by
      intro s k _ ⟨hs', hl'⟩
      exact pivotStep_sound hd hs' hl')
  exact ⟨w, hw, hp.1⟩

/-- **The contradiction test is sound.** `false` (here `none`) is returned
only when no metric is within the input bounds, with or without tolerance. -/
theorem smooth_none_infeasible {tol : α} {v : Mat n α} (hl : tol ≤ 0 ∨ NonnegLower v)
    (h : smooth tol v = none) : ¬∃ d : Fin n → Fin n → α, IsMetric d ∧ Sat d v := by
  rintro ⟨d, hd, hs⟩
  obtain ⟨w, hw, -⟩ := smooth_sound hd hs hl
  rw [h] at hw
  cases hw

/-! ## One pivot without tolerance -/

/-- A pivot without tolerance, on a pair `a < b` without the pivot. -/
theorem pivotStep_pair {tol : α} (ht : tol ≤ 0) {k : Fin n} {v w : Mat n α}
    (h : pivotStep tol k v = some w) {a b : Fin n} (hab : a < b) (hak : a ≠ k) (hbk : b ≠ k) :
    upper w a b = min (upper v a b) (upper v a k + upper v k b) ∧
    lower w a b = lowUpd (lower v a b) (lower v a k - upper v k b) (lower v b k - upper v a k) ∧
    lower w a b ≤ upper w a b := by
  have h2 := (pivotStep_char h).2 a b hab hak hbk
  unfold pairVal at h2
  obtain ⟨e, hle⟩ := pairDecide_of_tol_nonpos ht h2
  have e1 := congrArg Prod.fst e
  have e2 := congrArg Prod.snd e
  simp only at e1 e2
  rw [upper_of_lt w hab, lower_of_lt w hab, upper_of_lt v hab, lower_of_lt v hab, e1, e2,
    upper_comm v k b]
  exact ⟨upUpd_eq_min _ _, rfl, hle⟩

theorem pivotStep_keep {tol : α} {k : Fin n} {v w : Mat n α} (h : pivotStep tol k v = some w)
    (i : Fin n) : upper w i k = upper v i k ∧ lower w i k = lower v i k := by
  have h1 := (pivotStep_char h).1
  exact ⟨upper_congr (h1 i k (Or.inr (Or.inl rfl))) (h1 k i (Or.inl rfl)),
    lower_congr (h1 i k (Or.inr (Or.inl rfl))) (h1 k i (Or.inl rfl))⟩

/-- A pivot without tolerance only tightens, and leaves every pair it
looked at with `lower ≤ upper`. No assumption on the input. -/
theorem pivotStep_weak {tol : α} (ht : tol ≤ 0) {k : Fin n} {v w : Mat n α}
    (h : pivotStep tol k v = some w) {i j : Fin n} (hij : i ≠ j) :
    upper w i j ≤ upper v i j ∧ lower v i j ≤ lower w i j ∧
      (i ≠ k → j ≠ k → lower w i j ≤ upper w i j) := by
  by_cases hi : i = k
  · subst hi
    rw [upper_comm w, lower_comm w, upper_comm v, lower_comm v, (pivotStep_keep h j).1,
      (pivotStep_keep h j).2]
    exact ⟨le_refl _, le_refl _, fun h => absurd rfl h⟩
  by_cases hj : j = k
  · subst hj
    rw [(pivotStep_keep h i).1, (pivotStep_keep h i).2]
    exact ⟨le_refl _, le_refl _, fun _ h => absurd rfl h⟩
  rcases lt_or_gt_of_ne hij with hlt | hlt
  · obtain ⟨e1, e2, e3⟩ := pivotStep_pair ht h hlt hi hj
    exact ⟨by rw [e1]; exact min_le_left _ _, by rw [e2]; exact le_lowUpd _ _ _, fun _ _ => e3⟩
  · obtain ⟨e1, e2, e3⟩ := pivotStep_pair ht h hlt hj hi
    rw [upper_comm w i j, lower_comm w i j, upper_comm v i j, lower_comm v i j]
    exact ⟨by rw [e1]; exact min_le_left _ _, by rw [e2]; exact le_lowUpd _ _ _, fun _ _ => e3⟩

/-- A pivot without tolerance on non-negative, consistent bounds is the
`PivotSpec` of `TriangleAlgebra.lean`. -/
theorem pivotStep_spec {tol : α} (ht : tol ≤ 0) {k : Fin n} {v w : Mat n α}
    (h : pivotStep tol k v = some w) (hnn : ∀ i j, i ≠ j → 0 ≤ lower v i j)
    (hc : ∀ i j, i ≠ j → lower v i j ≤ upper v i j) :
    PivotSpec k (upper v) (lower v) (upper w) (lower w) := by
  have key : ∀ a b, a < b → a ≠ k → b ≠ k →
      upper w a b = min (upper v a b) (upper v a k + upper v k b) ∧
      lower w a b = max (lower v a b) (max (lower v a k - upper v k b)
        (lower v b k - upper v a k)) := by
    intro a b hab hak hbk
    obtain ⟨e1, e2, -⟩ := pivotStep_pair ht h hab hak hbk
    refine ⟨e1, ?_⟩
    rw [e2]
    have c1 := hc a k hak
    have c2 := hc b k hbk
    have s := upper_comm v k b
    exact lowUpd_eq_max (hnn a b hab.ne) (by linarith)
  refine ⟨fun i _ => (pivotStep_keep h i).1, fun i _ => (pivotStep_keep h i).2, ?_, ?_, ?_⟩
  · intro i j hij hi hj
    rcases lt_or_gt_of_ne hij with hlt | hlt
    · exact (key i j hlt hi hj).1
    · rw [upper_comm w i j, (key j i hlt hj hi).1, upper_comm v j i, upper_comm v j k,
        upper_comm v k i, add_comm]
  · intro i j hij hi hj
    rcases lt_or_gt_of_ne hij with hlt | hlt
    · exact (key i j hlt hi hj).2
    · rw [lower_comm w i j, (key j i hlt hj hi).2, lower_comm v j i, upper_comm v k i,
        upper_comm v j k, max_comm (lower v j k - upper v i k)]
  · intro i j hij hi hj
    exact (pivotStep_weak ht h hij).2.2 hi hj

/-! ## The whole pass without tolerance -/

theorem Good.mono {ι : Type*} {S T : Set ι} {U L : ι → ι → α} (h : T ⊆ S) (g : Good S U L) :
    Good T U L :=
  ⟨g.symU, g.symL, g.nonnegU, g.nonnegL, g.cons, fun m hm => g.triU m (h hm),
    fun m hm => g.triL m (h hm)⟩

theorem Within.trans {ι : Type*} {W M U L U' L' : ι → ι → α} (h1 : Within W M U' L')
    (h2 : Within U' L' U L) : Within W M U L :=
  fun i j hij => ⟨le_trans (h1 i j hij).1 (h2 i j hij).1, le_trans (h2 i j hij).2 (h1 i j hij).2⟩

/-- The conditions on the input of the theorems without tolerance: off the
diagonal, bounds are non-negative and no lower bound is above its upper
bound. -/
structure InputOk (v : Mat n α) : Prop where
  nonnegU : ∀ i j, i ≠ j → 0 ≤ upper v i j
  nonnegL : ∀ i j, i ≠ j → 0 ≤ lower v i j
  cons : ∀ i j, i ≠ j → lower v i j ≤ upper v i j

/-- Everything the pass without tolerance establishes, as one invariant of
the loop over the pivots. -/
theorem smooth_inv {tol : α} (ht : tol ≤ 0) {v w : Mat n α} (hin : InputOk v)
    (h : smooth tol v = some w) :
    Good Set.univ (upper w) (lower w) ∧
    Within (upper w) (lower w) (upper v) (lower v) ∧
    ∀ W M : Fin n → Fin n → α, Closed W M → Within W M (upper v) (lower v) →
      Within W M (upper w) (lower w) := by
  have := foldlM_some_inv (fun w k => pivotStep tol k w)
    (fun done s => Good {m | m ∈ done} (upper s) (lower s) ∧
      Within (upper s) (lower s) (upper v) (lower v) ∧
      ∀ W M : Fin n → Fin n → α, Closed W M → Within W M (upper v) (lower v) →
        Within W M (upper s) (lower s))
    (List.finRange n) [] v w
    ⟨⟨upper_comm v, lower_comm v, hin.nonnegU, hin.nonnegL, hin.cons,
        fun m hm => absurd hm (by simp), fun m hm => absurd hm (by simp)⟩,
      fun i j _ => ⟨le_refl _, le_refl _⟩, fun W M _ hw => hw⟩
    (by
      intro done s k s' _ ⟨g, hmono, htight⟩ hstep
      have p := pivotStep_spec ht hstep g.nonnegL g.cons
      refine ⟨(g.step p (upper_comm s') (lower_comm s')).mono ?_, ?_, ?_⟩
      · intro m hm
        rcases List.mem_append.mp hm with hm | hm
        · exact Set.mem_insert_of_mem _ hm
        · rw [List.mem_singleton.mp hm]; exact Set.mem_insert _ _
      · exact (p.mono (upper_comm s') (lower_comm s') (upper_comm s) (lower_comm s)).trans hmono
      · intro W M c hw
        exact Within.step (upper_comm s) (upper_comm s') (lower_comm s') p c (htight W M c hw))
    h
  refine ⟨this.1.mono ?_, this.2.1, this.2.2⟩
  intro m _
  simp

/-- **The output is closed.** After one pass without tolerance the upper
bounds satisfy the triangle inequality (`triU`), the lower bounds the
inverse triangle inequality with the *final* upper bounds (`triL`), and
every lower bound is at most its upper bound (`cons`). -/
theorem smooth_closed {tol : α} (ht : tol ≤ 0) {v w : Mat n α} (hin : InputOk v)
    (h : smooth tol v = some w) : Good Set.univ (upper w) (lower w) :=
  (smooth_inv ht hin h).1

/-- The output bounds are within the input bounds. -/
theorem smooth_tighter {tol : α} (ht : tol ≤ 0) {v w : Mat n α} (hin : InputOk v)
    (h : smooth tol v = some w) : Within (upper w) (lower w) (upper v) (lower v) :=
  (smooth_inv ht hin h).2.1

/-- **The output is the tightest closed pair.** Any upper bounds `W` with
the triangle inequality and lower bounds `M` with the inverse triangle
inequality (against `W`) that lie within the input bounds lie within the
output bounds. With `smooth_closed`: one pass gives the largest such upper
bounds and the smallest such lower bounds. -/
theorem smooth_tightest {tol : α} (ht : tol ≤ 0) {v w : Mat n α} (hin : InputOk v)
    (h : smooth tol v = some w) {W M : Fin n → Fin n → α} (c : Closed W M)
    (hw : Within W M (upper v) (lower v)) : Within W M (upper w) (lower w) :=
  (smooth_inv ht hin h).2.2 W M c hw

theorem write_self (v : Mat n α) (i j : Fin n) : write v i j (v i j) (v j i) = v := by
  funext x y
  unfold write
  split_ifs with h1 h2
  · rw [h1.1, h1.2]
  · rw [h2.1, h2.2]
  · rfl

/-- A pass without tolerance over closed bounds changes nothing. -/
theorem smooth_of_closed {tol : α} (ht : tol ≤ 0) {w : Mat n α}
    (g : Good Set.univ (upper w) (lower w)) : smooth tol w = some w := by
  have pair : ∀ k i j : Fin n, i < j → i ≠ k → j ≠ k →
      pairStep tol k i j (upper w i k) (lower w i k) w = some w := by
    intro k i j hij hik hjk
    have t1 := g.triU k (Set.mem_univ _) i j hij.ne hik hjk
    have t2 := g.triL k (Set.mem_univ _) i j hij.ne hik hjk
    have t3 := g.triL k (Set.mem_univ _) j i hij.ne' hjk hik
    have c := g.cons i j hij.ne
    rw [upper_of_lt w hij] at t1 c
    rw [lower_of_lt w hij] at t2 c
    rw [lower_comm w j i, lower_of_lt w hij, upper_comm w k i] at t3
    rw [upper_comm w k j] at t1 t2
    unfold pairStep pairVal
    have e1 : upUpd (w i j) (upper w i k + upper w j k) = w i j := by
      unfold upUpd; rw [ifNeg (not_lt.mpr t1)]
    have e2 : lowUpd (w j i) (lower w i k - upper w j k) (lower w j k - upper w i k) = w j i := by
      unfold lowUpd; rw [ifNeg (not_lt.mpr t2), ifNeg (not_lt.mpr t3)]
    rw [e1, e2, pairDecide_fix ht c]
    simp [write_self]
  have row : ∀ k i : Fin n, i ≠ k → rowStep tol k i w = some w := by
    intro k i hik
    obtain ⟨s, hs, rfl⟩ := foldlM_total
      (fun s j => pairStep tol k i j (upper w i k) (lower w i k) s) (fun s => s = w)
      ((List.finRange n).filter fun j => i < j ∧ j ≠ k) w rfl
      (by
        rintro s j hj rfl
        have hj' : i < j ∧ j ≠ k := by simpa using hj
        exact ⟨s, pair k i j hj'.1 hik hj'.2, rfl⟩)
    exact hs
  have pivot : ∀ k : Fin n, pivotStep tol k w = some w := by
    intro k
    obtain ⟨s, hs, rfl⟩ := foldlM_total (fun s i => rowStep tol k i s) (fun s => s = w)
      ((List.finRange n).filter fun i => i ≠ k) w rfl
      (by
        rintro s i hi rfl
        exact ⟨s, row k i (by simpa using hi), rfl⟩)
    exact hs
  obtain ⟨s, hs, rfl⟩ := foldlM_total (fun s k => pivotStep tol k s) (fun s => s = w)
    (List.finRange n) w rfl
    (by
      rintro s k _ rfl
      exact ⟨s, pivot k, rfl⟩)
  exact hs

/-- **One pass is a fixpoint.** A second pass over the output of a pass
without tolerance returns `true` and changes no bound: the single
Floyd-Warshall-style pass of the code already gives the tightest lower
bounds. (In exact arithmetic; see the README for `f64`.) -/
theorem smooth_idempotent {tol : α} (ht : tol ≤ 0) {v w : Mat n α} (hin : InputOk v)
    (h : smooth tol v = some w) : smooth tol w = some w :=
  smooth_of_closed ht (smooth_closed ht hin h)

/-- **`true` means feasible.** When a pass without tolerance returns
`true`, its upper bounds (with a zero diagonal) are a metric within the
input bounds: non-negative, zero on the diagonal, symmetric, with the
triangle inequality. -/
theorem smooth_feasible {tol : α} (ht : tol ≤ 0) {v w : Mat n α} (hin : InputOk v)
    (h : smooth tol v = some w) :
    ∃ d : Fin n → Fin n → α, IsMetric d ∧ Sat d v ∧ (∀ i, d i i = 0) ∧ ∀ i j, 0 ≤ d i j := by
  obtain ⟨g, hmono, -⟩ := smooth_inv ht hin h
  have hd : ∀ i j, i ≠ j → (if i = j then (0 : α) else upper w i j) = upper w i j :=
    fun i j hij => ifNeg hij
  refine ⟨fun i j => if i = j then 0 else upper w i j, ⟨?_, ?_⟩, ?_, ?_, ?_⟩
  · intro i j
    by_cases hij : i = j
    · simp [hij]
    · simp only [ifNeg hij, ifNeg (Ne.symm hij)]; exact g.symU i j
  · intro i j k
    by_cases hij : i = j
    · subst hij
      by_cases hik : i = k
      · simp [hik]
      · simp only [ite_true, ifNeg hik, ifNeg (Ne.symm hik)]
        have := g.nonnegU i k hik
        have := g.nonnegU k i (Ne.symm hik)
        linarith
    by_cases hik : i = k
    · subst hik; simp [hij]
    by_cases hkj : k = j
    · subst hkj; simp [hij]
    simp only [ifNeg hij, ifNeg hik, ifNeg hkj]
    exact g.triU k (Set.mem_univ _) i j hij hik (Ne.symm hkj)
  · intro i j hij
    simp only [ifNeg hij.ne]
    have h1 := hmono i j hij.ne
    have h2 := g.cons i j hij.ne
    rw [upper_of_lt v hij, lower_of_lt v hij] at h1
    exact ⟨le_trans h1.2 h2, h1.1⟩
  · intro i; simp
  · intro i j
    by_cases hij : i = j
    · simp [hij]
    · simp only [ifNeg hij]; exact g.nonnegU i j hij

/-- **Without tolerance the test is exact.** For non-negative consistent
input bounds, `triangleSmooth(bounds, 0.0)` returns `true` if and only if
some metric is within the bounds. -/
theorem smooth_some_iff_feasible {tol : α} (ht : tol ≤ 0) {v : Mat n α} (hin : InputOk v) :
    (∃ w, smooth tol v = some w) ↔ ∃ d : Fin n → Fin n → α, IsMetric d ∧ Sat d v := by
  constructor
  · rintro ⟨w, h⟩
    obtain ⟨d, hd, hs, -⟩ := smooth_feasible ht hin h
    exact ⟨d, hd, hs⟩
  · rintro ⟨d, hd, hs⟩
    obtain ⟨w, hw, -⟩ := smooth_sound hd hs (Or.inl ht)
    exact ⟨w, hw⟩

/-! ## What the check sees of the input -/

/-- With a third point `m`, a pass without tolerance that returns `true`
has seen `lower ≤ upper` for the input pair `i, j`: with three or more
points an inconsistent input pair is always reported. -/
theorem consistent_of_smooth_some {tol : α} (ht : tol ≤ 0) {v w : Mat n α}
    (h : smooth tol v = some w) {i j m : Fin n} (hij : i ≠ j) (him : i ≠ m) (hjm : j ≠ m) :
    lower v i j ≤ upper v i j := by
  have := foldlM_some_inv (fun w k => pivotStep tol k w)
    (fun done s => (upper s i j ≤ upper v i j ∧ lower v i j ≤ lower s i j) ∧
      (m ∈ done → lower v i j ≤ upper v i j))
    (List.finRange n) [] v w ⟨⟨le_refl _, le_refl _⟩, fun hm => absurd hm (by simp)⟩
    (by
      intro done s k s' _ ⟨hmono, hdone⟩ hstep
      obtain ⟨w1, w2, w3⟩ := pivotStep_weak ht hstep hij
      refine ⟨⟨le_trans w1 hmono.1, le_trans hmono.2 w2⟩, fun hm => ?_⟩
      rcases List.mem_append.mp hm with hm | hm
      · exact hdone hm
      · have hk : m = k := List.mem_singleton.mp hm
        subst hk
        have := w3 him hjm
        linarith [hmono.1, hmono.2])
    h
  exact this.2 (by simp)

/-- With two points nothing is checked: the pass returns `true` and leaves
the matrix alone, also when the lower bound is above the upper bound. -/
theorem smooth_two (tol : α) (v : Mat 2 α) : smooth tol v = some v := by
  rfl

/-! ## Non-associative (floating-point) addition and a second pass

In exact arithmetic (`smooth_idempotent`), one pass is a fixpoint. With a
rounded addition `add` (such as IEEE 754 `f64`), `(a + b) + c` and
`a + (b + c)` can round differently. On a 4-point chain `0 - 1 - 2 - 3`,
pivot 1 runs before `(1, 3)` has been tightened, so pass 1 computes
`upper(0, 3)` via pivot 2 as `add (add a b) c`; pass 2 then also sees
`add a (add b c)` via pivot 1, lowering `upper(0, 3)` whenever
`add a (add b c) < add (add a b) c` (as in `src/embed.zig`'s test
`"in f64 a second smoothing pass can move a bound by one ulp"`). -/

/-- Upper-bound-only triangle update for one pair under arbitrary addition
`add` (matching `smooth 0` when all lower bounds stay `0`). -/
def upperPairStep (add : α → α → α) (k i j : Fin n) (uik : α) (v : Mat n α) : Mat n α :=
  write v i j (upUpd (v i j) (add uik (upper v j k))) (v j i)

/-- One pivot of `smooth 0` on a zero-lower-bound matrix under arbitrary
addition `add`. -/
def upperPivotStep (add : α → α → α) (k : Fin n) (v : Mat n α) : Mat n α :=
  ((List.finRange n).filter fun i => i ≠ k).foldl
    (fun w i =>
      ((List.finRange n).filter fun j => i < j ∧ j ≠ k).foldl
        (fun w' j => upperPairStep add k i j (upper w i k) w') w) v

/-- One full pass of `smooth 0` on a zero-lower-bound matrix under
arbitrary addition `add`. -/
def upperSmooth (add : α → α → α) (v : Mat n α) : Mat n α :=
  (List.finRange n).foldl (fun w k => upperPivotStep add k w) v

/-- A 4-point matrix with zero diagonal and zero lower bounds, specified
by its six upper bounds `u01, u02, u03, u12, u13, u23`. -/
def mat4 (u01 u02 u03 u12 u13 u23 : α) : Mat 4 α := fun i j =>
  match i.1, j.1 with
  | 0, 1 => u01
  | 0, 2 => u02
  | 0, 3 => u03
  | 1, 2 => u12
  | 1, 3 => u13
  | 2, 3 => u23
  | _, _ => 0

/-- The 4-point chain `0 - 1 - 2 - 3` with edge upper bounds `a, b, c`,
large upper bound `M` on non-edges, and zero lower bounds. -/
def chain4 (a b c M : α) : Mat 4 α := mat4 a M M b M c

private theorem upperPivotStep_mat4_0 (add : α → α → α) (u01 u02 u03 u12 u13 u23 : α) :
    upperPivotStep add 0 (mat4 u01 u02 u03 u12 u13 u23) =
      mat4 u01 u02 u03 (upUpd u12 (add u01 u02)) (upUpd u13 (add u01 u03))
        (upUpd u23 (add u02 u03)) := by
  funext i j
  fin_cases i <;> fin_cases j <;> rfl

private theorem upperPivotStep_mat4_1 (add : α → α → α) (u01 u02 u03 u12 u13 u23 : α) :
    upperPivotStep add 1 (mat4 u01 u02 u03 u12 u13 u23) =
      mat4 u01 (upUpd u02 (add u01 u12)) (upUpd u03 (add u01 u13)) u12 u13
        (upUpd u23 (add u12 u13)) := by
  funext i j
  fin_cases i <;> fin_cases j <;> rfl

private theorem upperPivotStep_mat4_2 (add : α → α → α) (u01 u02 u03 u12 u13 u23 : α) :
    upperPivotStep add 2 (mat4 u01 u02 u03 u12 u13 u23) =
      mat4 (upUpd u01 (add u02 u12)) u02 (upUpd u03 (add u02 u23)) u12
        (upUpd u13 (add u12 u23)) u23 := by
  funext i j
  fin_cases i <;> fin_cases j <;> rfl

private theorem upperPivotStep_mat4_3 (add : α → α → α) (u01 u02 u03 u12 u13 u23 : α) :
    upperPivotStep add 3 (mat4 u01 u02 u03 u12 u13 u23) =
      mat4 (upUpd u01 (add u03 u13)) (upUpd u02 (add u03 u23)) u03
        (upUpd u12 (add u13 u23)) u13 u23 := by
  funext i j
  fin_cases i <;> fin_cases j <;> rfl

/-- **Why a second pass can lower an upper bound in `f64`.** On the 4-point
chain `0 - 1 - 2 - 3`, if rounded addition is monotone and strictly
non-associative (`add a (add b c) < add (add a b) c`), then one pass of
`upperSmooth` leaves `upper(0, 3) = add (add a b) c`, while a second pass
strictly lowers it to `add a (add b c)`. -/
theorem upperSmooth_chain4_not_idempotent (add : α → α → α) {a b c M : α}
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (hadd_mono : ∀ x₁ x₂ y₁ y₂, x₁ ≤ x₂ → y₁ ≤ y₂ → add x₁ y₁ ≤ add x₂ y₂)
    (hadd_ge_l : ∀ x y, 0 ≤ y → x ≤ add x y)
    (hadd_ge_r : ∀ x y, 0 ≤ x → y ≤ add x y)
    (hab : add a b < M) (hbc : add b c < M)
    (habc : add (add a b) c < M) (hassoc : add a (add b c) < add (add a b) c) :
    let w1 := upperSmooth add (chain4 a b c M)
    let w2 := upperSmooth add w1
    w1 0 3 = add (add a b) c ∧ w2 0 3 = add a (add b c) ∧ w2 0 3 < w1 0 3 := by
  have hM0 : 0 ≤ M := le_trans (le_trans ha (hadd_ge_l a b hb)) hab.le
  have hab0 : 0 ≤ add a b := le_trans ha (hadd_ge_l a b hb)
  have hbc0 : 0 ≤ add b c := le_trans hb (hadd_ge_l b c hc)
  have habc0 : 0 ≤ add (add a b) c := le_trans hab0 (hadd_ge_l _ c hc)
  have habc'0 : 0 ≤ add a (add b c) := le_trans ha (hadd_ge_l a _ hbc0)
  have hup_ge : ∀ x y : α, x ≤ y → upUpd x y = x := fun x y h => by
    simp [upUpd, not_lt.mpr h]
  have hup_lt : ∀ x y : α, y < x → upUpd x y = y := fun x y h => by
    simp [upUpd, h]
  have habc_ab : add a b ≤ add (add a b) c := hadd_ge_l (add a b) c hc
  have habc_bc : add b c ≤ add a (add b c) := hadd_ge_r a (add b c) ha
  have h_ab_le_abc' : add a b ≤ add a (add b c) :=
    hadd_mono a a b (add b c) le_rfl (hadd_ge_l b c hc)
  have hw1 : upperSmooth add (chain4 a b c M) = mat4 a (add a b) (add (add a b) c) b (add b c) c := by
    change upperPivotStep add 3 (upperPivotStep add 2 (upperPivotStep add 1
      (upperPivotStep add 0 (mat4 a M M b M c)))) = _
    rw [upperPivotStep_mat4_0,
      hup_ge b (add a M) (le_trans (le_trans (hadd_ge_r a b ha) hab.le) (hadd_ge_r a M ha)),
      hup_ge M (add a M) (hadd_ge_r a M ha),
      hup_ge c (add M M) (le_trans (le_trans (hadd_ge_r b c hb) hbc.le) (hadd_ge_l M M hM0))]
    rw [upperPivotStep_mat4_1,
      hup_lt M (add a b) hab,
      hup_ge M (add a M) (hadd_ge_r a M ha),
      hup_ge c (add b M) (le_trans (le_trans (hadd_ge_r b c hb) hbc.le) (hadd_ge_r b M hb))]
    rw [upperPivotStep_mat4_2,
      hup_ge a (add (add a b) b) (le_trans (hadd_ge_l a b hb) (hadd_ge_l _ b hb)),
      hup_lt M (add (add a b) c) habc,
      hup_lt M (add b c) hbc]
    rw [upperPivotStep_mat4_3,
      hup_ge a (add (add (add a b) c) (add b c))
        (le_trans (hadd_ge_l a b hb) (le_trans habc_ab (hadd_ge_l _ _ hbc0))),
      hup_ge (add a b) (add (add (add a b) c) c) (le_trans habc_ab (hadd_ge_l _ c hc)),
      hup_ge b (add (add b c) c) (le_trans (hadd_ge_l b c hc) (hadd_ge_l _ c hc))]
  have hw2 : upperSmooth add (mat4 a (add a b) (add (add a b) c) b (add b c) c) =
      mat4 a (add a b) (add a (add b c)) b (add b c) c := by
    change upperPivotStep add 3 (upperPivotStep add 2 (upperPivotStep add 1
      (upperPivotStep add 0 (mat4 a (add a b) (add (add a b) c) b (add b c) c)))) = _
    rw [upperPivotStep_mat4_0,
      hup_ge b (add a (add a b)) (le_trans (hadd_ge_r a b ha) (hadd_ge_r a _ ha)),
      hup_ge (add b c) (add a (add (add a b) c))
        (le_trans (le_trans habc_bc hassoc.le) (hadd_ge_r a _ ha)),
      hup_ge c (add (add a b) (add (add a b) c))
        (le_trans (hadd_ge_r (add a b) c hab0) (hadd_ge_r _ _ hab0))]
    rw [upperPivotStep_mat4_1,
      hup_ge (add a b) (add a b) le_rfl,
      hup_lt (add (add a b) c) (add a (add b c)) hassoc,
      hup_ge c (add b (add b c)) (le_trans (hadd_ge_r b c hb) (hadd_ge_r b _ hb))]
    rw [upperPivotStep_mat4_2,
      hup_ge a (add (add a b) b) (le_trans (hadd_ge_l a b hb) (hadd_ge_l _ b hb)),
      hup_ge (add a (add b c)) (add (add a b) c) hassoc.le,
      hup_ge (add b c) (add b c) le_rfl]
    rw [upperPivotStep_mat4_3,
      hup_ge a (add (add a (add b c)) (add b c))
        (le_trans (hadd_ge_l a _ hbc0) (hadd_ge_l _ _ hbc0)),
      hup_ge (add a b) (add (add a (add b c)) c) (le_trans h_ab_le_abc' (hadd_ge_l _ c hc)),
      hup_ge b (add (add b c) c) (le_trans (hadd_ge_l b c hc) (hadd_ge_l _ c hc))]
  change (upperSmooth add (chain4 a b c M)) 0 3 = _ ∧
    (upperSmooth add (upperSmooth add (chain4 a b c M))) 0 3 = _ ∧ _
  rw [hw1, hw2]
  exact ⟨rfl, rfl, hassoc⟩

end ZchemFormal.Graph.Triangle
