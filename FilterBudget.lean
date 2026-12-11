import FilterDefs
import Mathlib.Analysis.Convex.SpecificFunctions.Pow

/-! The reciprocal-energy budget outside f > y > 1. -/
namespace ReducedModel.Recip
open Real

private lemma H_tangent {γ u v : ℝ} (hg : 0 < γ) (hu : 0 < u) (hv : 0 < v) :
    G γ u * (v-u) ≤ H γ v - H γ u := by
  have ht := one_add_mul_self_le_rpow_one_add
    (show -1 ≤ v/u-1 by linarith only [(div_pos hv hu)])
    (show 1 ≤ 1+γ by linarith)
  rw [show 1+(v/u-1)=v/u by ring, div_rpow hv.le hu.le,
    rpow_add hv, rpow_add hu, rpow_one, rpow_one] at ht
  have hl := (le_div_iff₀ (mul_pos hu (rpow_pos_of_pos hu γ))).mp ht
  have he : (v/u)*(u*u^γ)=v*u^γ := by field_simp
  unfold H G
  rw [← sub_div, le_div_iff₀ (by positivity)]
  linarith only [hl, he, congrArg (fun t => γ*t) he]

lemma H_nonneg {γ u : ℝ} (hg : 0 < γ) (hu : 0 < u) : 0 ≤ H γ u := by
  have h := H_tangent hg one_pos hu
  simpa [H, G] using h

/-- Apply the tangent inequalities first at y and then at f. -/
lemma H_le {γ f y : ℝ} (hg : 0 < γ) (hf : 0 < f) (hy : 0 < y) :
    H γ f ≤ A γ y + B γ y f + G γ y*(f-y) := by
  have h₁ := H_tangent hg hy one_pos
  rw [show H γ 1 = 0 by simp [H, G]] at h₁
  unfold A B
  linarith only [h₁, H_tangent hg hf hy]

private lemma pair_pos {γ u v : ℝ} (hg : 0 < γ) (hu : 0 < u) (hv : 0 < v)
    (hn : u ≠ v) : 0 < (G γ u - G γ v)*(u-v) := by
  unfold G
  rw [sub_sub_sub_cancel_right]
  rcases lt_or_gt_of_ne hn with h|h
  · exact mul_pos_of_neg_of_neg (sub_neg.mpr (rpow_lt_rpow hu.le h hg)) (sub_neg.mpr h)
  · exact mul_pos (sub_pos.mpr (rpow_lt_rpow hv.le h hg)) (sub_pos.mpr h)

private lemma pair_nonneg {γ u v : ℝ} (hg : 0 < γ) (hu : 0 < u) (hv : 0 < v) :
    0 ≤ (G γ u - G γ v)*(u-v) := by
  by_cases hn : u = v
  · simp [hn]
  exact (pair_pos hg hu hv hn).le

/-- Only f < y < 1 can contribute a positive cross term in these cases.
Concavity on [f,1] gives its square bound. -/
private lemma cross {γ f y : ℝ} (hg : 0 < γ) (hg' : γ ≤ 1)
    (hy : 0 < y) (hf : 0 < f) (hcase : f ≤ y ∨ y ≤ 1)
    (ht : 0 < G γ y*(f-y)) :
    (G γ y*(f-y))^2 ≤ A γ y * B γ y f := by
  have hy1 : y < 1 := by
    by_contra! h
    have hf' : f ≤ y := hcase.elim id (fun h' => by
      have he := h.antisymm h'
      simp [G, ← he] at ht)
    exact (not_lt.mpr (mul_nonpos_of_nonneg_of_nonpos
      (sub_nonneg.mpr (one_le_rpow h hg.le)) (sub_nonpos.mpr hf'))) ht
  have hfy : f < y := by
    by_contra! h
    exact (not_lt.mpr (mul_nonpos_of_nonpos_of_nonneg
      (sub_nonpos.mpr (rpow_le_one hy.le hy1.le hg.le)) (sub_nonneg.mpr h))) ht
  have h := (Real.concaveOn_rpow hg.le hg').slope_anti_adjacent
    (Set.mem_Ici.mpr hf.le) (Set.mem_Ici.mpr zero_le_one) hfy hy1
  simp only [one_rpow] at h
  rw [div_le_div_iff₀ (sub_pos.mpr hy1) (sub_pos.mpr hfy)] at h
  unfold A B G at *
  linarith only [mul_le_mul_of_nonneg_left h ht.le]

lemma budget {a γ c y f : ℝ} (ha : 1 < a) (hg : 0 < γ) (hg' : γ ≤ 1)
    (hy : 0 < y) (hf : 0 < f) (hc : c < 1) (hcase : f ≤ y ∨ y ≤ 1)
    (hne : y ≠ 1 ∨ f ≠ 1) :
    (a-1)/a*c*H γ f < A γ y + (a-1)*B γ y f := by
  have ha' := one_pos.trans ha
  have hη := div_pos (sub_pos.mpr ha) ha'
  have hA : 0 ≤ A γ y := by
    simpa only [A, show G γ 1 = 0 by simp [G], sub_zero] using pair_nonneg hg hy one_pos
  have hB : 0 ≤ B γ y f := pair_nonneg hg hy hf
  have hpos : 0 < A γ y + (a-1)*B γ y f := by
    by_cases hn : y = 1
    · have hnf : y ≠ f := by
        intro he
        exact (hne.resolve_left (not_not.mpr hn)) (he.symm.trans hn)
      exact add_pos_of_nonneg_of_pos hA (mul_pos (sub_pos.mpr ha) (pair_pos hg hy hf hnf))
    · have hY : 0 < A γ y := by
        simpa only [A, show G γ 1 = 0 by simp [G], sub_zero] using pair_pos hg hy one_pos hn
      exact add_pos_of_pos_of_nonneg hY (mul_nonneg (sub_pos.mpr ha).le hB)
  have hbound : (a-1)/a * H γ f ≤ A γ y + (a-1)*B γ y f := by
    rcases le_or_gt (G γ y*(f-y)) 0 with ht|ht
    · have hs : (0:ℝ)^2 ≤ A γ y * B γ y f := by simpa using mul_nonneg hA hB
      refine le_trans (mul_le_mul_of_nonneg_left ?_ hη.le) (Reciprocal.budget ha.le hA hB hs)
      linarith only [H_le hg hf hy, ht]
    · have hs := cross hg hg' hy hf hcase ht
      refine le_trans (mul_le_mul_of_nonneg_left ?_ hη.le) (Reciprocal.budget ha.le hA hB hs)
      linarith only [H_le hg hf hy, ht]
  rcases (H_nonneg hg hf).eq_or_lt with he|hp
  · rw [← he, mul_zero]
    exact hpos
  · exact lt_of_lt_of_le
      (mul_lt_mul_of_pos_right (show (a-1)/a*c < (a-1)/a from mul_lt_of_lt_one_right hη hc) hp)
      hbound

#print axioms H_nonneg
#print axioms H_le
#print axioms budget
end ReducedModel.Recip
