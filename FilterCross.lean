import FilterDefs

/- An estimate on the sector f > y > 1. The same comparison applies
to both orderings of z and y, with a different reciprocal factor. -/
namespace ReducedModel.Recip
open Real

private lemma absorb_cross {d β y f g c h R₀ : ℝ}
    (hd : 0 < d) (hb : 0 < β) (hg : 0 ≤ g) (hh : 0 ≤ h)
    (hdf : d*(f-y) ≤ 1) (hr : h*g ≤ R₀)
    (hc : c*(f-1) ≤ (y-1)+β*h*(f-y)) :
    d*c*(f-1)*g ≤ d*(g*(y-1)) + β*R₀ := by
  have h₁ := mul_le_mul_of_nonneg_left hc (mul_nonneg hd.le hg)
  have h₂ := mul_le_mul_of_nonneg_right hdf (mul_nonneg (mul_nonneg hb.le hh) hg)
  have h₃ := mul_le_mul_of_nonneg_left hr hb.le
  linarith only [h₁, h₂, h₃]

private lemma coeff_cross {β σ p P W k h f y : ℝ}
    (hy : 1 < y) (hf : y < f) (hs : 0 ≤ σ) (hs' : σ ≤ 1)
    (hk : k*(f-y) ≤ p*(P*(f-1)) + (1-p)*(W*(f-1)))
    (hh : σ*(1-k) ≤ β*h) :
    σ*(p*(1-P)+(1-p)*(1-W))*(f-1) ≤ (y-1)+β*h*(f-y) := by
  have h₁ := mul_le_mul_of_nonneg_left hk hs
  have h₂ := mul_le_mul_of_nonneg_right hs' (sub_nonneg.mpr hy.le)
  have h₃ := mul_le_mul_of_nonneg_right hh (sub_nonneg.mpr hf.le)
  linarith only [h₁, h₂, h₃]

private lemma ratio_cross {x y f D₀ t : ℝ} (hf : y < f) (hd : 0 < D₀)
    (hdt : D₀ ≤ t) (hx : f-y ≤ x*(f-1)) :
    1/t*(f-y) ≤ x/D₀*(f-1) := by
  rw [div_mul_eq_mul_div, one_mul, div_mul_eq_mul_div]
  exact (div_le_div_of_nonneg_left (sub_nonneg.mpr hf.le) hd hdt).trans
    (div_le_div_of_nonneg_right hx hd.le)

private lemma tangent_cross {γ p x y z f D₀ : ℝ} (hg : 0 < γ)
    (hp : 0 ≤ p) (hp' : p ≤ 1) (hy : 1 < y) (hf : y < f) (hz : 0 < z)
    (hd : 0 < D₀) (hdy : D₀ ≤ y) (hzy : z ≤ y) (hx : f-y ≤ x*(f-1)) :
    (1/y)^p*(f-y) ≤ p*(x/D₀*(f-1)) + (1-p)*(y^γ/z^γ*(f-1)) := by
  have hy₀ := one_pos.trans hy
  have h₁ := ratio_cross hf hd hdy hx
  have hw : 1 ≤ y^γ/z^γ :=
    (one_le_div (rpow_pos_of_pos hz γ)).mpr (rpow_le_rpow hz.le hzy hg.le)
  have h₂ : f-y ≤ y^γ/z^γ*(f-1) := by
    linarith only [hy, mul_le_mul_of_nonneg_right hw (sub_nonneg.mpr (hy.trans hf).le)]
  have ht := rpow_one_add_le_one_add_mul_self
    (show -1 ≤ 1/y-1 by linarith only [one_div_pos.mpr hy₀]) hp hp'
  rw [show 1+(1/y-1) = 1/y by ring] at ht
  linarith only [mul_le_mul_of_nonneg_right ht (sub_nonneg.mpr hf.le),
    mul_le_mul_of_nonneg_left h₁ hp, mul_le_mul_of_nonneg_left h₂ (sub_nonneg.mpr hp')]

private lemma first_cross {β p y z : ℝ} (hb : 0 < β) (hy : 0 < y)
    (hD₁ : 0 < D₁ β p z) (hD : D₁ β p z ≤ D β p y z)
    (hr : z^(1-p) ≤ r p y z) :
    β*r p y z/D β p y z*(1-(1/y)^p) ≤ β*((r p y z-z^(1-p))/D₁ β p z) := by
  have h : r p y z * (1/y)^p = z^(1-p) := by
    unfold r
    rw [one_div, inv_rpow hy.le, mul_comm (y^p), mul_assoc,
      mul_inv_cancel₀ (rpow_pos_of_pos hy p).ne', mul_one]
  calc
    _ = β*((r p y z-z^(1-p))/D β p y z) := by
      rw [div_mul_eq_mul_div, mul_sub, mul_one, mul_assoc, h, ← mul_div_assoc, mul_sub]
    _ ≤ _ := mul_le_mul_of_nonneg_left
      (div_le_div_of_nonneg_left (sub_nonneg.mpr hr) hD₁ hD) hb.le

private lemma second_cross {β γ p y z : ℝ} (hg : 0 < γ)
    (hy : 1 < y) (hyz : y ≤ z) (hq : 0 ≤ 1-p)
    (hD : 0 < D β p y z) (hD₁ : 0 < D₁ β p z) :
    (r p y z-1) * G γ y ≤ R β γ p y z := by
  have hy₀ := one_pos.trans hy
  have hz₁ := hy.le.trans hyz
  have hG : G γ y ≤ G γ z :=
    sub_le_sub (rpow_le_rpow hy₀.le hyz hg.le) le_rfl
  have hfac := mul_nonneg (div_nonneg hD.le hD₁.le)
    (sub_nonneg.mpr (one_le_rpow hz₁ hq))
  unfold R
  refine le_trans (le_of_eq ?_) (add_le_add_right (mul_le_mul_of_nonneg_left hG hfac) _)
  field_simp
  unfold D D₁
  ring

lemma cross {d β γ p x y z f : ℝ} (hd : 0 < d) (hb : 0 < β) (hb' : β < 1)
    (hg : 0 < γ) (hp : 0 ≤ p) (hgp : γ ≤ 1-p) (hy : 1 < y) (hf : y < f)
    (hz : 0 < z) (hdf : d*(f-1) ≤ 1) (hx : 1-d*(y-1) ≤ x) :
    d*C β γ p x y z*(f-1)*G γ y ≤ d*A γ y + β*R β γ p y z := by
  have hy₀ := one_pos.trans hy
  have hG : 0 ≤ G γ y := sub_nonneg.mpr (one_le_rpow hy.le hg.le)
  have hq := (hg.trans_le hgp).le
  have hp' : p ≤ 1 := sub_nonneg.mp hq
  have hr₁ := rpow_pos_of_pos hz (1-p)
  have hr : z^(1-p) ≤ r p y z := by
    unfold r
    simpa only [one_mul] using mul_le_mul_of_nonneg_right (one_le_rpow hy.le hp) hr₁.le
  have hr₀ := hr₁.trans_le hr
  have hD₁ : 0 < D₁ β p z := add_pos (sub_pos.mpr hb') (mul_pos hb hr₁)
  have hD' : D₁ β p z ≤ D β p y z := by
    unfold D D₁
    linarith only [mul_le_mul_of_nonneg_left hr hb.le]
  have hD := hD₁.trans_le hD'
  have hs := (div_pos (mul_pos hb hr₀) hD).le
  have hs' : β*r p y z / D β p y z ≤ 1 := by
    apply (div_le_one hD).mpr
    unfold D
    linarith only [hb']
  have hΔ : d*(f-y) ≤ 1 := by
    linarith only [hdf, mul_pos hd (sub_pos.mpr hy)]
  have hX : f-y ≤ x*(f-1) := by
    linarith only [mul_le_mul_of_nonneg_right hx (sub_nonneg.mpr (hy.trans hf).le),
      mul_le_mul_of_nonneg_right hdf (sub_nonneg.mpr hy.le)]
  rcases le_total z y with hzy | hyz
  · have hDy : D β p y z ≤ y := by
      have hry : r p y z ≤ y := by
        calc
          _ ≤ y^p*y^(1-p) := mul_le_mul_of_nonneg_left (rpow_le_rpow hz.le hzy hq)
            (rpow_pos_of_pos hy₀ p).le
          _ = y := by rw [← rpow_add hy₀, show p+(1-p)=1 by ring, rpow_one]
      unfold D
      linarith only [mul_le_mul_of_nonneg_left hry hb.le,
        mul_nonneg (sub_nonneg.mpr hb'.le) (sub_nonneg.mpr hy.le)]
    have hzG : 0 ≤ (z^(1-p)-1)*G γ z := by
      rcases le_total 1 z with h | h
      · exact mul_nonneg (sub_nonneg.mpr (one_le_rpow h hq))
          (sub_nonneg.mpr (one_le_rpow h hg.le))
      · exact mul_nonneg_of_nonpos_of_nonpos
          (sub_nonpos.mpr (rpow_le_one hz.le h hq))
          (sub_nonpos.mpr (rpow_le_one hz.le h hg.le))
    have hR : (r p y z-z^(1-p))/D₁ β p z * G γ y ≤ R β γ p y z := by
      unfold R
      rw [div_mul_eq_mul_div, mul_assoc (D β p y z / D₁ β p z)]
      exact le_add_of_nonneg_right (mul_nonneg (div_nonneg hD.le hD₁.le) hzG)
    apply absorb_cross hd hb hG (div_nonneg (sub_nonneg.mpr hr) hD₁.le) hΔ hR
    exact coeff_cross hy hf hs hs' (tangent_cross hg hp hp' hy hf hz hD hDy hzy hX)
      (first_cross hb hy₀ hD₁ hD' hr)
  · have hz₁ := hy.le.trans hyz
    have hrz := (rpow_le_rpow_of_exponent_le hz₁ hgp).trans hr
    have hr' := (one_le_rpow hz₁ hg.le).trans hrz
    have hDr : D β p y z ≤ r p y z := by
      unfold D
      linarith only [mul_nonneg (sub_nonneg.mpr hb'.le) (sub_nonneg.mpr hr')]
    have hDlo : 1 ≤ D β p y z := by
      unfold D
      linarith only [mul_le_mul_of_nonneg_left hr' hb.le]
    have hW : 1/r p y z ≤ y^γ/z^γ :=
      (div_le_div_of_nonneg_left one_pos.le (rpow_pos_of_pos hz γ) hrz).trans
        (div_le_div_of_nonneg_right (one_le_rpow hy.le hg.le) (rpow_pos_of_pos hz γ).le)
    have hW' := mul_le_mul hW (show f-y ≤ f-1 by linarith only [hy])
      (sub_nonneg.mpr hf.le) (div_pos (rpow_pos_of_pos hy₀ γ) (rpow_pos_of_pos hz γ)).le
    have hk : 1/r p y z*(f-y) ≤ p*(x/D β p y z*(f-1)) + (1-p)*(y^γ/z^γ*(f-1)) := by
      linarith only [mul_le_mul_of_nonneg_left (ratio_cross hf hD hDr hX) hp,
        mul_le_mul_of_nonneg_left hW' hq]
    have hh : β*r p y z / D β p y z * (1-1/r p y z) ≤ β*(r p y z-1) := by
      rw [div_mul_eq_mul_div, mul_assoc, mul_sub, mul_one, mul_one_div,
        div_self hr₀.ne']
      exact div_le_self (mul_nonneg hb.le (sub_nonneg.mpr hr')) hDlo
    exact absorb_cross hd hb hG (sub_nonneg.mpr hr') hΔ (second_cross hg hy hyz hq hD hD₁)
      (coeff_cross hy hf hs hs' hk hh)

#print axioms cross
end ReducedModel.Recip
