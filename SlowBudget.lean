import SlowDefs

/- The variable weight pays for the mixed product. Its logarithmic derivative
is strictly less than one even at the boundary x = 0. -/
namespace ReducedModel.Slower
open Real Recip

lemma Bound.dominates {a b γ m h c : ℝ} (hw : Bound a b γ m h)
    (hb : 0 < b) (hg : 0 < γ) (hc : c < 1) :
    h < 4*b*(m/(2*((1-a)*b))*(2*a-c)) := by
  have hm := hg.trans_le hw.hgm
  have ha := sub_pos.mpr hw.ha
  have he : 4*b*(m/(2*((1-a)*b))*(2*a-c)) = 2*m*(2*a-c)/(1-a) := by
    field_simp
    ring
  rw [he, lt_div_iff₀ ha]
  exact lt_of_le_of_lt hw.budget (mul_lt_mul_of_pos_left (sub_lt_sub_left hc _) (by positivity))

lemma square_budget {A e b k h S : ℝ} (hb : 0 < b) (hh : 0 < h) (ha : 0 ≤ A)
    (hk : h < 4*b*k) (hs : S ≠ 0) (he : S*e ≤ 0 ∨ e^2 ≤ h*A) :
    0 < b*A - S*e + k*S^2 := by
  have hp := sq_pos_of_ne_zero hs
  rcases he with he | he
  · have hkp : 0 < k := pos_of_mul_pos_right (hh.trans hk) (by positivity)
    exact add_pos_of_nonneg_of_pos (sub_nonneg.mpr (he.trans (mul_nonneg hb.le ha))) (mul_pos hkp hp)
  · apply pos_of_mul_pos_left _ (show 0 ≤ 4*b*h by positivity)
    linarith only [sq_nonneg (2*b*e-h*S), mul_lt_mul_of_pos_right hk (mul_pos hh hp),
      mul_le_mul_of_nonneg_left he (sq_nonneg b)]

lemma power_gap {y γ : ℝ} (hy : 0 < y) (hg : 0 < γ) (hne : y ≠ 1) :
    0 < A γ y := by
  rcases lt_or_gt_of_ne hne with h | h
  · exact mul_pos_of_neg_of_neg (sub_neg.mpr (rpow_lt_one hy.le h hg)) (sub_neg.mpr h)
  · exact mul_pos (sub_pos.mpr (one_lt_rpow h hg)) (sub_pos.mpr h)

#print axioms Bound.dominates
#print axioms square_budget
end ReducedModel.Slower
