import FilterBudget

namespace ReducedModel.Recip
open Real Set Filter Topology

lemma H_deriv {γ u : ℝ} (hg : 0 < γ) (hu : 0 < u) :
    HasDerivAt (H γ) (G γ u) u := by
  have hd := hasDerivAt_id' u
  have hG := (hd.rpow_const (p := γ) (Or.inl hu.ne')).sub_const 1
  have hp : 0 < 1 + γ := by positivity
  apply (((hd.mul hG).sub ((hd.sub_const 1).const_mul γ)).div_const (1+γ)).congr_deriv
  unfold G
  rw [rpow_sub_one hu.ne']
  field_simp
  ring

lemma H_pos {γ u : ℝ} (hg : 0 < γ) (hu : 0 < u) (hn : u ≠ 1) :
    0 < H γ u := by
  have h := one_add_mul_self_lt_rpow_one_add
    (show -1 ≤ u-1 by linarith only [hu]) (sub_ne_zero.mpr hn)
    (show 1 < 1+γ by linarith only [hg])
  rw [show 1+(u-1)=u by ring, rpow_add hu, rpow_one] at h
  unfold H G
  exact div_pos (by linarith only [h]) (by positivity)

lemma prim_pos {β s u : ℝ} (hb : 0 < β) (hb' : β < 1) (hs : 0 < s)
    (hu : 0 < u) (hn : u ≠ 1) :
    0 < Equal.primitive (1-β) s u := by
  have ha := sub_pos.mpr hb'
  have ha' := sub_lt_self (1 : ℝ) hb
  by_contra! he
  have hm : IsLocalMin (Equal.primitive (1-β) s) u := by
    filter_upwards [Ioi_mem_nhds hu] with v hv
    exact he.trans (Equal.primitive_nonneg ha ha' hs hv)
  have h := hm.hasDerivAt_eq_zero (Equal.primitive_deriv ha ha' hu)
  have hn' : u^s ≠ 1 := by
    rcases lt_or_gt_of_ne hn with hlt|hlt
    · exact (rpow_lt_one hu.le hlt hs).ne
    · exact (one_lt_rpow hlt hs).ne'
  exact (div_ne_zero (sub_ne_zero.mpr hn') (Equal.kernel_den_pos ha ha' s hu).ne') h

#print axioms H_deriv
#print axioms H_pos
#print axioms prim_pos
end ReducedModel.Recip
