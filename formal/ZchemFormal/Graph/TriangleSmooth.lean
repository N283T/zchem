import ZchemFormal.Graph.TriangleAlgebra

/-!
# Triangle bound smoothing

A model of `triangleSmooth` in `src/embed.zig` (RDKit's
`triangleSmoothBounds`), with the matrix layout and the loop order of the
Zig code:

```zig
for (0..n) |k| {
    for (0..n - 1) |i| {
        if (i == k) continue;
        const u_ik = bounds.upper(i, k).*;
        const l_ik = bounds.lower(i, k).*;
        for (i + 1..n) |j| {
            if (j == k) continue;
            ... // `pairVal` below, on v[i][j] (upper) and v[j][i] (lower)
        }
    }
}
```

The matrix `v` holds the upper bound of a pair `i < j` at `v i j` and its
lower bound at `v j i`. `smooth tol v` is `some w` when the Zig function
returns `true` and leaves `w` in the matrix, `none` when it returns `false`.
The numbers are those of a linearly ordered field (think `ℚ`); the Zig code
computes in `f64`, where sums round (see `formal/README.md`).

The row `i = n - 1` is part of the model's loop over `i`; its loop over `j`
is empty, as in the Zig code, where `i` stops at `n - 2`.
-/

namespace ZchemFormal.Graph.Triangle

set_option linter.unusedSectionVars false

variable {n : ℕ} {α : Type*} [Field α] [LinearOrder α] [IsStrictOrderedRing α]

/-- The bounds matrix: upper bounds above the diagonal, lower bounds below. -/
abbrev Mat (n : ℕ) (α : Type*) := Fin n → Fin n → α

/-- `Bounds.upper` -/
def upper (v : Mat n α) (i j : Fin n) : α := v (min i j) (max i j)

/-- `Bounds.lower` -/
def lower (v : Mat n α) (i j : Fin n) : α := v (max i j) (min i j)

/-- Stores `up` at `[i][j]` and `lo` at `[j][i]`. -/
def write (v : Mat n α) (i j : Fin n) (up lo : α) : Mat n α :=
  fun x y => if x = i ∧ y = j then up else if x = j ∧ y = i then lo else v x y

/-- The lower bound update, with the `else if` of the code: the second
difference is only looked at when the first does not raise the bound. -/
def lowUpd (lo d1 d2 : α) : α := if lo < d1 then d1 else if lo < d2 then d2 else lo

/-- The upper bound update: `if (up.* > sum) up.* = sum`. -/
def upUpd (up sum : α) : α := if sum < up then sum else up

/-- The end of the loop body: with a tolerance, a lower bound above the
upper bound by less than the fraction `tol` raises the upper bound;
otherwise a lower bound above the upper bound is `return false` (`none`). -/
def pairDecide (tol up lo : α) : Option (α × α) :=
  if 0 < tol ∧ 0 < (lo - up) / lo ∧ (lo - up) / lo < tol then some (lo, lo)
  else if 0 < lo - up then none
  else some (up, lo)

/-- The body of the innermost loop on numbers: the new upper and lower bound
of the pair, or `none` for `return false`. -/
def pairVal (tol up0 lo0 uik lik ukj ljk : α) : Option (α × α) :=
  pairDecide tol (upUpd up0 (uik + ukj)) (lowUpd lo0 (lik - ukj) (ljk - uik))

/-- The body of the innermost loop. `uik` and `lik` were read before the
loop over `j`. -/
def pairStep (tol : α) (k i j : Fin n) (uik lik : α) (v : Mat n α) : Option (Mat n α) :=
  (pairVal tol (v i j) (v j i) uik lik (upper v j k) (lower v j k)).map
    fun p => write v i j p.1 p.2

/-- The loop over `j` for one `i`. -/
def rowStep (tol : α) (k i : Fin n) (v : Mat n α) : Option (Mat n α) :=
  ((List.finRange n).filter fun j => i < j ∧ j ≠ k).foldlM
    (fun w j => pairStep tol k i j (upper v i k) (lower v i k) w) v

/-- The loop over `i` for one pivot `k`. -/
def pivotStep (tol : α) (k : Fin n) (v : Mat n α) : Option (Mat n α) :=
  ((List.finRange n).filter fun i => i ≠ k).foldlM (fun w i => rowStep tol k i w) v

/-- `triangleSmooth`: `some w` for `true` with the matrix `w`, `none` for
`false`. -/
def smooth (tol : α) (v : Mat n α) : Option (Mat n α) :=
  (List.finRange n).foldlM (fun w k => pivotStep tol k w) v

/-! ## Folds in `Option` -/

/-- A loop whose every step succeeds from a state with `P` and keeps `P`
succeeds and ends with `P`. -/
theorem foldlM_total {σ β : Type*} (f : σ → β → Option σ) (P : σ → Prop) :
    ∀ (l : List β) (s : σ), P s → (∀ s x, x ∈ l → P s → ∃ s', f s x = some s' ∧ P s') →
      ∃ s', l.foldlM f s = some s' ∧ P s'
  | [], s, hs, _ => ⟨s, rfl, hs⟩
  | x :: l, s, hs, h => by
    obtain ⟨s1, h1, hp1⟩ := h s x (by simp) hs
    obtain ⟨s', h', hp'⟩ :=
      foldlM_total f P l s1 hp1 (fun s y hy => h s y (List.mem_cons_of_mem _ hy))
    exact ⟨s', by rw [List.foldlM_cons, h1]; exact h', hp'⟩

/-- An invariant `Q done s` over the list of steps done so far holds at the
end of a loop that succeeds. -/
theorem foldlM_some_inv {σ β : Type*} (f : σ → β → Option σ) (Q : List β → σ → Prop) :
    ∀ (l done : List β) (s s' : σ), Q done s →
      (∀ done s x s', x ∈ l → Q done s → f s x = some s' → Q (done ++ [x]) s') →
      l.foldlM f s = some s' → Q (done ++ l) s'
  | [], done, s, s', hs, _, h => by
    cases h
    simpa using hs
  | x :: l, done, s, s', hs, hstep, h => by
    rw [List.foldlM_cons] at h
    obtain ⟨s1, h1, h2⟩ := Option.bind_eq_some_iff.mp h
    have := foldlM_some_inv f Q l (done ++ [x]) s1 s' (hstep done s x s1 (by simp) hs h1)
      (fun d s y s' hy => hstep d s y s' (List.mem_cons_of_mem _ hy)) h2
    simpa using this

/-! ## The matrix layout -/

theorem upper_comm (v : Mat n α) (i j : Fin n) : upper v i j = upper v j i := by
  simp [upper, min_comm, max_comm]

theorem lower_comm (v : Mat n α) (i j : Fin n) : lower v i j = lower v j i := by
  simp [lower, min_comm, max_comm]

theorem upper_of_lt (v : Mat n α) {i j : Fin n} (h : i < j) : upper v i j = v i j := by
  simp [upper, min_eq_left h.le, max_eq_right h.le]

theorem lower_of_lt (v : Mat n α) {i j : Fin n} (h : i < j) : lower v i j = v j i := by
  simp [lower, min_eq_left h.le, max_eq_right h.le]

theorem upper_congr {v w : Mat n α} {x y : Fin n} (h1 : w x y = v x y) (h2 : w y x = v y x) :
    upper w x y = upper v x y := by
  rcases le_total x y with h | h
  · simp [upper, min_eq_left h, max_eq_right h, h1]
  · simp [upper, min_eq_right h, max_eq_left h, h2]

theorem lower_congr {v w : Mat n α} {x y : Fin n} (h1 : w x y = v x y) (h2 : w y x = v y x) :
    lower w x y = lower v x y := by
  rcases le_total x y with h | h
  · simp [lower, min_eq_left h, max_eq_right h, h2]
  · simp [lower, min_eq_right h, max_eq_left h, h1]

theorem write_of_ne (v : Mat n α) {i j x y : Fin n} (up lo : α)
    (h1 : ¬(x = i ∧ y = j)) (h2 : ¬(x = j ∧ y = i)) : write v i j up lo x y = v x y := by
  simp [write, h1, h2]

theorem write_up (v : Mat n α) (i j : Fin n) (up lo : α) : write v i j up lo i j = up := by
  simp [write]

theorem write_lo (v : Mat n α) {i j : Fin n} (h : i ≠ j) (up lo : α) :
    write v i j up lo j i = lo := by
  simp [write, h, Ne.symm h]

theorem pairStep_eq_some {tol : α} {k i j : Fin n} {uik lik : α} {v w : Mat n α}
    (h : pairStep tol k i j uik lik v = some w) :
    ∃ p, pairVal tol (v i j) (v j i) uik lik (upper v j k) (lower v j k) = some p ∧
      w = write v i j p.1 p.2 := by
  unfold pairStep at h
  obtain ⟨p, hp, rfl⟩ := Option.map_eq_some_iff.mp h
  exact ⟨p, hp, rfl⟩

/-! ## What one pivot does to the matrix -/

/-- The loop over `j`, for any list of distinct `j`: the cells of the pairs
`(i, j)` get what `pairVal` gives on the values from before the loop, and no
other cell changes. -/
theorem row_fold_char (tol : α) (k i : Fin n) (uik lik : α) :
    ∀ (l : List (Fin n)) (v w : Mat n α), l.Nodup → (∀ j ∈ l, i < j ∧ j ≠ k) →
      l.foldlM (fun w j => pairStep tol k i j uik lik w) v = some w →
      (∀ x y, ¬(x = i ∧ y ∈ l) → ¬(y = i ∧ x ∈ l) → w x y = v x y) ∧
      (∀ j ∈ l, pairVal tol (v i j) (v j i) uik lik (upper v j k) (lower v j k)
        = some (w i j, w j i))
  | [], v, w, _, _, h => by
    cases h
    simp
  | j :: l, v, w, hnd, hl, h => by
    rw [List.foldlM_cons] at h
    obtain ⟨w1, h1, h2⟩ := Option.bind_eq_some_iff.mp h
    obtain ⟨p, hp, rfl⟩ := pairStep_eq_some h1
    have hij : i < j := (hl j (by simp)).1
    have hjk : j ≠ k := (hl j (by simp)).2
    obtain ⟨hjl, hnd'⟩ := List.nodup_cons.mp hnd
    obtain ⟨ih1, ih2⟩ := row_fold_char tol k i uik lik l _ w hnd'
      (fun j' hj' => hl j' (List.mem_cons_of_mem _ hj')) h2
    constructor
    · intro x y hx hy
      rw [ih1 x y (fun h => hx ⟨h.1, List.mem_cons_of_mem _ h.2⟩)
        (fun h => hy ⟨h.1, List.mem_cons_of_mem _ h.2⟩)]
      exact write_of_ne v _ _ (fun h => hx ⟨h.1, by simp [h.2]⟩) (fun h => hy ⟨h.2, by simp [h.1]⟩)
    · intro j' hj'
      rcases List.mem_cons.mp hj' with rfl | hj'
      · rw [ih1 i j' (fun h => hjl h.2) (fun h => hij.ne' h.1),
          ih1 j' i (fun h => hij.ne' h.1) (fun h => hjl h.2), write_up, write_lo v hij.ne, hp]
      · have hne : j' ≠ j := fun h => hjl (h ▸ hj')
        have hij' := hl j' (List.mem_cons_of_mem _ hj')
        have key := ih2 j' hj'
        have e1 : write v i j p.1 p.2 i j' = v i j' :=
          write_of_ne v _ _ (fun h => hne h.2) (fun h => hij.ne h.1)
        have e2 : write v i j p.1 p.2 j' i = v j' i :=
          write_of_ne v _ _ (fun h => hij'.1.ne' h.1) (fun h => hne h.1)
        have e3 : write v i j p.1 p.2 j' k = v j' k :=
          write_of_ne v _ _ (fun h => hjk h.2.symm) (fun h => hne h.1)
        have e4 : write v i j p.1 p.2 k j' = v k j' :=
          write_of_ne v _ _ (fun h => hne h.2) (fun h => hjk h.1.symm)
        rw [e1, e2, upper_congr e3 e4, lower_congr e3 e4] at key
        exact key

/-- `rowStep`: the pairs `(i, j)` with `i < j`, `j ≠ k` are updated from the
values at the start of the row; no other cell changes. -/
theorem rowStep_char {tol : α} {k i : Fin n} {v w : Mat n α} (h : rowStep tol k i v = some w) :
    (∀ x y, ¬(x = i ∧ i < y ∧ y ≠ k) → ¬(y = i ∧ i < x ∧ x ≠ k) → w x y = v x y) ∧
    (∀ j, i < j → j ≠ k →
      pairVal tol (v i j) (v j i) (upper v i k) (lower v i k) (upper v j k) (lower v j k)
        = some (w i j, w j i)) := by
  obtain ⟨h1, h2⟩ := row_fold_char tol k i (upper v i k) (lower v i k) _ v w
    ((List.nodup_finRange n).filter _) (fun j hj => by simpa using hj) h
  constructor
  · intro x y hx hy
    exact h1 x y (fun h => hx ⟨h.1, by simpa using h.2⟩) (fun h => hy ⟨h.1, by simpa using h.2⟩)
  · intro j hij hjk
    exact h2 j (by simp [hij, hjk])

/-- The loop over `i`, for any list of distinct `i ≠ k`. -/
theorem pivot_fold_char (tol : α) (k : Fin n) :
    ∀ (l : List (Fin n)) (v w : Mat n α), l.Nodup → (∀ i ∈ l, i ≠ k) →
      l.foldlM (fun w i => rowStep tol k i w) v = some w →
      (∀ x y, ¬(x ∈ l ∧ x < y ∧ y ≠ k) → ¬(y ∈ l ∧ y < x ∧ x ≠ k) → w x y = v x y) ∧
      (∀ i ∈ l, ∀ j, i < j → j ≠ k →
        pairVal tol (v i j) (v j i) (upper v i k) (lower v i k) (upper v j k) (lower v j k)
          = some (w i j, w j i))
  | [], v, w, _, _, h => by
    cases h
    simp
  | i :: l, v, w, hnd, hl, h => by
    rw [List.foldlM_cons] at h
    obtain ⟨w1, h1, h2⟩ := Option.bind_eq_some_iff.mp h
    obtain ⟨r1, r2⟩ := rowStep_char h1
    have hik : i ≠ k := hl i (by simp)
    obtain ⟨hil, hnd'⟩ := List.nodup_cons.mp hnd
    obtain ⟨ih1, ih2⟩ := pivot_fold_char tol k l w1 w hnd'
      (fun i' hi' => hl i' (List.mem_cons_of_mem _ hi')) h2
    constructor
    · intro x y hx hy
      rw [ih1 x y (fun h => hx ⟨List.mem_cons_of_mem _ h.1, h.2⟩)
        (fun h => hy ⟨List.mem_cons_of_mem _ h.1, h.2⟩)]
      exact r1 x y (fun h => hx ⟨by simp [h.1], h.1 ▸ h.2⟩) (fun h => hy ⟨by simp [h.1], h.1 ▸ h.2⟩)
    · intro i' hi' j hij hjk
      rcases List.mem_cons.mp hi' with rfl | hi'
      · have := r2 j hij hjk
        rw [ih1 i' j (fun h => hil h.1) (fun h => hil (by
            have := h.2.1
            exact absurd hij (not_lt.mpr this.le))),
          ih1 j i' (fun h => absurd hij (not_lt.mpr h.2.1.le)) (fun h => hil h.1)]
        exact this
      · have hne : i' ≠ i := fun h => hil (h ▸ hi')
        have hi'k : i' ≠ k := hl i' (List.mem_cons_of_mem _ hi')
        have key := ih2 i' hi' j hij hjk
        -- the cells this reads were not written by row `i`
        have e1 : w1 i' j = v i' j :=
          r1 _ _ (fun h => hne h.1) (fun h => absurd hij (not_lt.mpr (h.1 ▸ h.2.1).le))
        have e2 : w1 j i' = v j i' :=
          r1 _ _ (fun h => absurd hij (not_lt.mpr (h.1 ▸ h.2.1).le)) (fun h => hne h.1)
        have e3 : w1 i' k = v i' k := r1 _ _ (fun h => h.2.2 rfl) (fun h => hik h.1.symm)
        have e4 : w1 k i' = v k i' := r1 _ _ (fun h => hik h.1.symm) (fun h => h.2.2 rfl)
        have e5 : w1 j k = v j k := r1 _ _ (fun h => h.2.2 rfl) (fun h => hik h.1.symm)
        have e6 : w1 k j = v k j := r1 _ _ (fun h => hik h.1.symm) (fun h => h.2.2 rfl)
        rw [e1, e2, upper_congr e3 e4, lower_congr e3 e4, upper_congr e5 e6,
          lower_congr e5 e6] at key
        exact key

/-- `pivotStep`: every pair without `k` is updated once, from the values at
the start of the pivot; the pairs with `k` and the diagonal do not change.
This is why the order of the loops over `i` and `j` does not matter for the
result, in any arithmetic. -/
theorem pivotStep_char {tol : α} {k : Fin n} {v w : Mat n α} (h : pivotStep tol k v = some w) :
    (∀ x y, (x = k ∨ y = k ∨ x = y) → w x y = v x y) ∧
    (∀ i j, i < j → i ≠ k → j ≠ k →
      pairVal tol (v i j) (v j i) (upper v i k) (lower v i k) (upper v j k) (lower v j k)
        = some (w i j, w j i)) := by
  obtain ⟨h1, h2⟩ := pivot_fold_char tol k _ v w ((List.nodup_finRange n).filter _)
    (fun i hi => by simpa using hi) h
  constructor
  · rintro x y (rfl | rfl | rfl)
    · exact h1 _ _ (fun h => by simp at h) (fun h => h.2.2 rfl)
    · exact h1 _ _ (fun h => h.2.2 rfl) (fun h => by simp at h)
    · exact h1 _ _ (fun h => lt_irrefl _ h.2.1) (fun h => lt_irrefl _ h.2.1)
  · intro i j hij hik hjk
    exact h2 i (by simp [hik]) j hij hjk

end ZchemFormal.Graph.Triangle
