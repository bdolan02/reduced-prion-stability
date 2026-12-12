import QuarterPolys

/- Two tests for the quadratic in the filter coordinate.  The positive
scale d is either 1 or v³.  The upper face is written as 9*f ≤ u. -/
namespace ReducedModel.Quarter

private lemma by_square {a b c d f : ℝ} (ha : 0 < a) (hd : 0 < d)
    (hc : 0 < 4*a*c-d*b^2) : 0 < d*(a*f^2+b*f)+c := by
  have he : 4*a*(d*(a*f^2+b*f)+c) = 4*a*c-d*b^2 + d*(2*a*f+b)^2 := by ring
  apply pos_of_mul_pos_right _ (show 0 ≤ 4*a by positivity)
  rw [he]
  exact add_pos_of_pos_of_nonneg hc (mul_nonneg hd.le (sq_nonneg _))

private lemma by_face {a b c d f u : ℝ} (ha : 0 < a) (hd : 0 < d)
    (hf : 9*f ≤ u) (hs : 2*a*u+9*b < 0)
    (hc : 0 < 81*c+d*(9*b*u+a*u^2)) : 0 < d*(a*f^2+b*f)+c := by
  have he : 81*(d*(a*f^2+b*f)+c) = (81*c+d*(9*b*u+a*u^2)) +
      d*((u-9*f)*(-(2*a*u+9*b))+a*(u-9*f)^2) := by ring
  apply pos_of_mul_pos_right _ (show (0:ℝ) ≤ 81 by norm_num)
  rw [he]
  exact add_pos_of_pos_of_nonneg hc (mul_nonneg hd.le (add_nonneg
    (mul_nonneg (sub_nonneg.mpr hf) (neg_nonneg.mpr hs.le)) (mul_nonneg ha.le (sq_nonneg _))))

private lemma A_positive (t v : ℝ) : 0 < A t v := by
  unfold A
  linarith only [show 0 ≤ v^4 by positivity]

lemma ordinary {t v f : ℝ} (hc : 0 < P t v) : 0 < quad t v f := by
  have hp : 0 < 4*A t v*C t v-1*(B t v)^2 := by simpa only [P,one_mul] using hc
  simpa only [quad,one_mul] using by_square (f := f) (A_positive t v) one_pos hp

lemma strong {t v f : ℝ} (hv : 1 ≤ v) (hf : 9*f ≤ 10-(t^4-1))
    (hc : 0 < R4 t v ∨ slope t v < 0 ∧ 0 < L4 t v) : 0 < strongQuad t v f := by
  have h₃ := pow_pos (one_pos.trans_le hv) 3
  rcases hc with h | ⟨hs,h⟩
  · exact by_square (f := f) (b := B t v) (c := C4 t v) (A_positive t v) h₃ h
  · exact by_face (b := B t v) (c := C4 t v) (A_positive t v) h₃ hf hs h

private lemma fourth_lower_tangent {x : ℝ} (hx : 1 ≤ x) : 4*(x-1) ≤ x^4-1 := by
  have h : 0 ≤ x^2+2*x+3 := by linarith only [hx, sq_nonneg x]
  linarith only [mul_nonneg (sq_nonneg (x-1)) h]

private lemma tangent_fourth {t : ℝ} (ht : 1 ≤ t) : 0 ≤ 10*t^4-84*(t-1) := by
  have h : 0 ≤ 3*t^2+8*t+16 := by linarith only [ht, sq_nonneg t]
  have ht₄ : 0 ≤ t^4 := by positivity
  linarith only [mul_nonneg (sq_nonneg (3*t-4)) h, ht₄]

private lemma face_positive {t v : ℝ} (ht : 1 ≤ t) (hv : 1 ≤ v) : 0 < Q t v := by
  have hs := sub_nonneg.mpr ht
  have hr := sub_nonneg.mpr hv
  have hh : 0 ≤ v^4-1 := by linarith only [hr, fourth_lower_tangent hv]
  have h₁ : 0 < (t^4-1)^2-5*(t^4-1)+10 := by
    linarith only [sq_nonneg (2*(t^4-1)-5)]
  have h₂ : 0 ≤ 10*((t^4-1)-3)^2+(10*t^4-84*(t-1))+144*(v-1) :=
    add_nonneg (add_nonneg (by positivity) (tangent_fourth ht)) (mul_nonneg (by norm_num) hr)
  have he : Q t v = 27*(20*((t^4-1)^2-5*(t^4-1)+10)+120*(t-1) +
      (v^4-1)*(10*((t^4-1)-3)^2+(10*t^4-84*(t-1))+144*(v-1))) := by
    unfold Q A B C
    ring
  rw [he]
  exact mul_pos (by norm_num) (add_pos_of_pos_of_nonneg
    (add_pos_of_pos_of_nonneg (mul_pos (by norm_num) h₁) (mul_nonneg (by norm_num) hs))
    (mul_nonneg hh h₂))

/- The slope test supplies the lower bound on the coefficient of H. -/
private lemma multiplier {Y H s : ℝ} (hh : 0 ≤ H) (hs : 0 ≤ s)
    (hw : 0 ≤ 20*(H+2)+12*s-(11*H+10)*Y) :
    0 ≤ 52*(H+2)-(27*H+20)*Y+88*s := by
  have he : (11*H+10)*(52*(H+2)-(27*H+20)*Y+88*s) =
      (27*H+20)*(20*(H+2)+12*s-(11*H+10)*Y) +
      (32*H+120)*(H+2)+(644*H+640)*s := by ring
  apply nonneg_of_mul_nonneg_right _ (show 0 < 11*H+10 by positivity)
  rw [he]
  exact add_nonneg (add_nonneg (mul_nonneg (by positivity) hw) (by positivity)) (by positivity)

private lemma positive_terms {Y H s r : ℝ} (hs : 0 ≤ s) (hr : 0 ≤ r)
    (hy : 4*s ≤ Y) (hh : 4*r ≤ H) (hne : 0 < s ∨ 0 < r)
    (hw : 0 ≤ 20*(H+2)+12*s-(11*H+10)*Y) :
    0 < (272*s^2+192*H*(H+2)*r) + (20*Y^2+80*s*(Y-4*s)) +
      H*(Y*(52*(H+2)-(27*H+20)*Y+88*s)+28*(H+2)*(Y-4*s)) := by
  have hH : 0 ≤ H := (show 0 ≤ 4*r by positivity).trans hh
  have hY : 0 ≤ Y := (show 0 ≤ 4*s by positivity).trans hy
  have hd := sub_nonneg.mpr hy
  have h₀ : 0 < 272*s^2+192*H*(H+2)*r := by
    rcases hne with h | h
    · exact add_pos_of_pos_of_nonneg (mul_pos (by norm_num) (sq_pos_of_pos h)) (by positivity)
    · have hH' : 0 < H := (mul_pos (by norm_num : (0:ℝ) < 4) h).trans_le hh
      exact add_pos_of_nonneg_of_pos (by positivity)
        (mul_pos (mul_pos (mul_pos (by norm_num) hH') (by positivity)) h)
  have h₁ := mul_nonneg hY (multiplier hH hs hw)
  exact add_pos_of_pos_of_nonneg (add_pos_of_pos_of_nonneg h₀
    (add_nonneg (by positivity) (mul_nonneg (by positivity) hd)))
    (mul_nonneg hH (add_nonneg h₁ (mul_nonneg (by positivity) hd)))

private lemma interior_positive {t v : ℝ} (ht : 1 ≤ t) (hv : 1 ≤ v)
    (hne : 0 < t-1 ∨ 0 < v-1) (hw : 0 ≤ slope t v) : 0 < P t v := by
  let Y := t^4-1
  let H := v^4-1
  let s := t-1
  let r := v-1
  have he : slope t v = 27*(20*(H+2)+12*s-(11*H+10)*Y) := by
    unfold slope A B H s Y
    ring
  rw [he] at hw
  have h := positive_terms (sub_nonneg.mpr ht) (sub_nonneg.mpr hv)
    (fourth_lower_tangent ht) (fourth_lower_tangent hv) hne (nonneg_of_mul_nonneg_right hw (by norm_num))
  have hp : P t v = 27*((272*s^2+192*H*(H+2)*r) + (20*Y^2+80*s*(Y-4*s)) +
      H*(Y*(52*(H+2)-(27*H+20)*Y+88*s)+28*(H+2)*(Y-4*s))) := by
    unfold P A B C s r Y H
    ring
  rw [hp]
  exact mul_pos (by norm_num) h

lemma high {t v f : ℝ} (ht : 1 ≤ t) (hv : 1 ≤ v) (hf : 9*f ≤ 10-(t^4-1))
    (hne : t ≠ 1 ∨ v ≠ 1 ∨ f ≠ 0) : 0 < quad t v f := by
  by_cases he : t = 1 ∧ v = 1
  · rcases he with ⟨rfl,rfl⟩
    have hf₀ : f ≠ 0 := by simpa using hne
    rw [show quad 1 1 f = 54*f^2 by norm_num [quad,A,B,C]]
    exact mul_pos (by norm_num) (sq_pos_of_ne_zero hf₀)
  rcases lt_or_ge (slope t v) 0 with hw | hw
  · have hc : 0 < 81*C t v+1*(9*B t v*(10-(t^4-1))+A t v*(10-(t^4-1))^2) := by
      rw [one_mul]
      have hq := face_positive ht hv
      unfold Q at hq
      linarith only [hq]
    simpa only [quad,one_mul] using by_face (A_positive t v) one_pos hf hw hc
  · have hne' : 0 < t-1 ∨ 0 < v-1 := by
      by_contra! h
      exact he ⟨by linarith only [ht,h.1], by linarith only [hv,h.2]⟩
    exact ordinary (interior_positive ht hv hne' hw)

#print axioms ordinary
#print axioms strong
#print axioms high
end ReducedModel.Quarter
