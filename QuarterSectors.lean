import QuarterAlgebra
import QuarterCharts

/- The bounded charts use a strict upper endpoint.  Equality at a seam
goes to the next chart, and the diagonal uses the ordinary quadratic. -/
namespace ReducedModel.Quarter

private lemma low_first {t w : ℝ} (ht : 0 < t) (ht' : t < 1) (hw : 0 < w) :
    0 < P t w := by
  let u := 1-t
  have hu : 0 < u := sub_pos.mpr ht'
  have hu' : u < 1 := sub_lt_self _ ht
  have et : 1-u = t := sub_sub_cancel _ _
  rcases le_or_gt w 1 with hl | hl
  · have h := ll hu hu' (sub_nonneg.mpr hl) (sub_lt_self _ hw)
    rwa [et, sub_sub_cancel] at h
  rcases lt_or_ge (w-1) u with hi | ho
  · have hz := div_nonneg (sub_nonneg.mpr hl.le) hu.le
    have h := lhi hu hu' hz ((div_lt_one hu).mpr hi)
    have ew : 1+u*((w-1)/u) = w := by rw [mul_div_cancel₀ _ hu.ne']; ring
    rwa [et, ew] at h
  · have hz : 0 ≤ w-(1+u) := by linarith only [ho]
    have h := lho hu hu' hz
    have ew : 1+u+(w-(1+u)) = w := by ring
    rwa [et, ew] at h

private lemma low_second {t w : ℝ} (ht : 1 ≤ t) (hw : 0 < w) (hw' : w < 1) :
    0 < P t w := by
  let u := 1-w
  have hu : 0 < u := sub_pos.mpr hw'
  have hu' : u < 1 := sub_lt_self _ hw
  have ew : 1-u = w := sub_sub_cancel _ _
  rcases lt_or_ge (t-1) u with hi | hi
  · have hz := div_nonneg (sub_nonneg.mpr ht) hu.le
    have h := hli hu hu' hz ((div_lt_one hu).mpr hi)
    have et : 1+u*((t-1)/u) = t := by rw [mul_div_cancel₀ _ hu.ne']; ring
    rwa [et, ew] at h
  rcases lt_or_ge (t-1) (2*u) with hm | ho
  · have hz := div_nonneg (sub_nonneg.mpr hi) hu.le
    have hz' : (t-1-u)/u < 1 := (div_lt_one hu).mpr (by linarith only [hm])
    have h := hlm hu hu' hz hz'
    have et : 1+u*(1+(t-1-u)/u) = t := by
      rw [mul_add, mul_div_cancel₀ _ hu.ne']
      ring
    rwa [et, ew] at h
  · have hz : 0 ≤ t-(1+2*u) := by linarith only [ho]
    have h := hlo hu hu' hz
    have et : 1+2*u+(t-(1+2*u)) = t := by ring
    rwa [et, ew] at h

private lemma radial_tests {t w : ℝ} (hw : 1 ≤ w) (hwt : w < t) :
    0 < R4 t w ∨ slope t w < 0 ∧ 0 < L4 t w := by
  let s := t-1
  let z := (w-1)/s
  have hs : 0 < s := sub_pos.mpr (hw.trans_lt hwt)
  have hz : 0 ≤ z := div_nonneg (sub_nonneg.mpr hw) hs.le
  have hz' : z < 1 := (div_lt_one hs).mpr (sub_lt_sub_right hwt 1)
  have et : 1+s = t := by unfold s; ring
  have ew : 1+s*z = w := by unfold z; rw [mul_div_cancel₀ _ hs.ne']; ring
  have h : 0 < R4 (1+s) (1+s*z) ∨
      slope (1+s) (1+s*z) < 0 ∧ 0 < L4 (1+s) (1+s*z) := by
    rcases lt_or_ge z (1/4) with h₀ | h₀
    · exact band0 hs hz h₀
    rcases lt_or_ge z (1/2) with h₁ | h₁
    · exact band1 hs h₀ h₁
    · exact band2 hs h₁ hz'
  rwa [et, ew] at h

private lemma clear_ref {d : ℝ} (hd : 0 < d) (G c b j : ℝ) :
    40*d*(G*(1-c/(d/2))+b-6/5*(1-1/(d/2))*j) =
    40*G*(d-2*c)+40*d*b-48*(d-2)*j := by
  field_simp
  ring

private lemma ref_scale (t w s : ℝ) :
    40*(1+w^4)*refLoss t w s =
    quad t w (10*s/9)-48*(w^4-1)*(refJ t w-(t-w)) := by
  unfold refLoss
  rw [clear_ref (show 0 < 1+w^4 by positivity)]
  unfold g quad A B C
  ring

private lemma ref_strict {t w s : ℝ} (hw : 1 ≤ w) (hwt : w < t)
    (hf : 9*(10*s/9) ≤ 10-(t^4-1)) : 0 < refLoss t w s := by
  have hw₀ := one_pos.trans_le hw
  have h₃ := pow_pos hw₀ 3
  have he : w^3*(refJ t w-(t-w)) = t^4-t*w^3 := by
    rw [refJ, if_pos ⟨hw,hwt.le⟩, mul_sub, mul_sub, mul_div_cancel₀ _ h₃.ne']
    ring
  have hs := strong hw hf (radial_tests hw hwt)
  apply pos_of_mul_pos_right _ (show 0 ≤ 40*(1+w^4) by positivity)
  rw [ref_scale]
  apply pos_of_mul_pos_right _ h₃.le
  rw [mul_sub, mul_left_comm (w^3) (48*(w^4-1)), he]
  unfold strongQuad C4 at hs
  unfold quad
  linarith only [hs]

lemma ref_pos {t w s : ℝ} (ht : 0 < t) (hw : 0 < w)
    (hf : 1 ≤ t → s ≤ 1-1/10*(t^4-1)) (hne : t ≠ 1 ∨ w ≠ 1 ∨ s ≠ 0) :
    0 < refLoss t w s := by
  have hcap : 1 ≤ t → 9*(10*s/9) ≤ 10-(t^4-1) := by
    intro h
    linarith only [hf h]
  by_cases h : 1 ≤ w ∧ w < t
  · exact ref_strict h.1 h.2 (hcap (h.1.trans h.2.le))
  have hj : refJ t w = t-w := by
    unfold refJ
    split
    next hw' =>
      have he : t = w := le_antisymm (le_of_not_gt (fun hlt => h ⟨hw'.1,hlt⟩)) hw'.2
      subst t
      rw [show w^4 = w^3*w by ring, mul_div_cancel_left₀ _ (pow_pos hw 3).ne']
    next => rfl
  apply pos_of_mul_pos_right _ (show 0 ≤ 40*(1+w^4) by positivity)
  rw [ref_scale, hj, sub_self, mul_zero, sub_zero]
  rcases lt_or_ge t 1 with hl | hu
  · exact ordinary (low_first ht hl hw)
  rcases lt_or_ge w 1 with hl' | hu'
  · exact ordinary (low_second hu hw hl')
  apply high hu hu' (hcap hu)
  rcases hne with ht' | hw' | hs'
  · exact Or.inl ht'
  · exact Or.inr (Or.inl hw')
  · exact Or.inr (Or.inr (fun hzero => hs' (by linarith only [hzero])))

#print axioms ref_pos
end ReducedModel.Quarter
