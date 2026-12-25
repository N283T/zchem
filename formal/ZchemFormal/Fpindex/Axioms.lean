module

import ZchemFormal.Fpindex.Basic
import ZchemFormal.Fpindex.Bins
import ZchemFormal.Fpindex.TopK
import ZchemFormal.Fpindex.Rounding
import ZchemFormal.Fpindex.Pruning

/-!
The axioms every theorem of `Fpindex` depends on, printed by `lake build`.
Each line must list only `propext`, `Classical.choice` and `Quot.sound`
(or no axiom at all).
-/

open Zchem.Fpindex

#print axioms card_inter_le_min
#print axioms le_tverskyDen
#print axioms tverskyDen_pos
#print axioms tversky_eq_div
#print axioms tversky_nonneg
#print axioms tversky_le_one
#print axioms tversky_mono
#print axioms tversky_le_bound
#print axioms tversky_finset_le_bound
#print axioms tverskyBound_of_le
#print axioms tverskyBound_of_ge
#print axioms tverskyBound_zero_left
#print axioms tverskyBound_zero_right
#print axioms tverskyBound_nonneg
#print axioms tanimoto_eq_tversky
#print axioms dice_eq_tversky
#print axioms tanimotoBound_eq_tversky
#print axioms diceBound_eq_tversky
#print axioms tanimotoBound_eq
#print axioms diceBound_eq
#print axioms tanimoto_le_bound
#print axioms dice_le_bound
#print axioms tanimoto_finset_le_bound
#print axioms dice_finset_le_bound
#print axioms tanimoto_mono
#print axioms dice_mono
#print axioms tversky_skip_sound
#print axioms tanimoto_skip_sound
#print axioms dice_skip_sound
#print axioms skip_bin_sound
#print axioms tverskyBound_mono_below
#print axioms tverskyBound_anti_above
#print axioms tverskyBound_le_self
#print axioms stop_above
#print axioms stop_below
#print axioms tanimotoBound_mono_below
#print axioms tanimotoBound_anti_above
#print axioms diceBound_mono_below
#print axioms diceBound_anti_above
#print axioms tverskyBound_ge_iff
#print axioms tanimotoBound_ge_iff
#print axioms diceBound_ge_iff
#print axioms topK_subset
#print axioms betterThan_mono
#print axioms betterThan_trans
#print axioms topK_dominates
#print axioms topK_eq_of_dominated
#print axioms topK_insert
#print axioms topK_skip
#print axioms dominated_mono
#print axioms topK_union
#print axioms scan_correct
#print axioms skip_of_bound_lt_worst
#print axioms tanimotoFl_mono
#print axioms tanimotoFl_le_bound
#print axioms diceFl_mono
#print axioms diceFl_le_bound
#print axioms tverskyDenFl_anti
#print axioms tverskyFl_mono_of_nonpos
#print axioms gFl_abs_sub_le
#print axioms KFl_abs_sub_le
#print axioms tverskyDenFl_abs_sub_le
#print axioms tverskyDenFl_pos
#print axioms tverskyFl_abs_sub_le
#print axioms tverskyFl_abs_sub_lt_half_slack
#print axioms tverskyFl_mono_slack
#print axioms tverskyFl_le_bound_slack
#print axioms tverskyFl_skip_sound
#print axioms tverskyFl_neededCommon_sound
#print axioms card_inter_le_prefix
#print axioms card_inter_le_prefix_query
#print axioms card_inter_le_prefix_target
#print axioms card_inter_le_union_prefix
#print axioms tversky_lt_of_le
#print axioms abandon_sound
#print axioms abandon_union_sound
#print axioms tversky_ge_iff
#print axioms tanimoto_ge_iff
#print axioms dice_ge_iff
#print axioms abandon_topK_sound
