import ZchemFormal.Graph.TriangleTheorems
import ZchemFormal.Graph.Berge
import ZchemFormal.Graph.Kekule
import ZchemFormal.Graph.Blossom

/-!
# Axioms of the main theorems

`lake build` prints the axioms each theorem depends on. Every one must list
only `propext`, `Classical.choice` and `Quot.sound` (Lean's and Mathlib's
standard axioms): no `sorryAx`, no `Lean.ofReduceBool` (`native_decide`),
no axiom of this project.
-/

open ZchemFormal.Graph ZchemFormal.Graph.Triangle

#print axioms pivotStep_char
#print axioms smooth_sound
#print axioms smooth_none_infeasible
#print axioms smooth_closed
#print axioms smooth_tighter
#print axioms smooth_tightest
#print axioms smooth_idempotent
#print axioms smooth_feasible
#print axioms smooth_some_iff_feasible
#print axioms consistent_of_smooth_some
#print axioms smooth_two
#print axioms upperSmooth_chain4_not_idempotent

#print axioms kekule_iff_perfectMatching
#print axioms kekule_iff_mate
#print axioms exists_flip
#print axioms exists_augPath_of_cover
#print axioms augPath_iff_cover
#print axioms no_augPath_later
#print axioms no_perfect_of_no_augPath
#print axioms berge
#print axioms maximum_iff_no_augPath
#print axioms maximum_of_tried_once
#print axioms exists_flip_release
#print axioms exists_path_of_required_cover
#print axioms release_iff_cover
#print axioms loop_none
#print axioms loop_some

#print axioms Blossom.complete_of_all_scanned
#print axioms Blossom.lca_spec
#print axioms Blossom.markPath_spec
#print axioms Blossom.contract_inv
#print axioms Blossom.findPath_sound_aug
#print axioms Blossom.findPath_sound_release
#print axioms Blossom.findPath_complete
#print axioms Blossom.blossomSearch_sound
#print axioms Blossom.blossomSearch_complete
