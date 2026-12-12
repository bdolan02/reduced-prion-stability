import FilterGlobal

/- The secant of the power is controlled on the part of the state space
where the mixed term has the adverse sign. -/
namespace ReducedModel.Slower
open Real Recip

private lemma secant_budget {l g m h : ℝ} (hm₀ : 0 < m) (hm : m ≤ 1) (hh : 0 < h)
    (hlo : (m-l)^2 ≤ h*l) (hhi : (1-m)^2 ≤ h) (hl : l ≤ g) (hu : g ≤ 1) :
    (g-m)^2 ≤ h*g := by
  rcases le_total g m with hgm | hmg
  · have hp := mul_nonneg (sub_nonneg.mpr hl)
      (add_nonneg (sub_nonneg.mpr hgm) (sub_nonneg.mpr (hl.trans hgm)))
    linarith only [hp, hlo, mul_le_mul_of_nonneg_left hl hh.le]
  · have hsq : m^2 ≤ g := by
      linarith only [hmg, mul_le_mul_of_nonneg_left hm hm₀.le]
    have hp := mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr hsq)
    linarith only [hp, mul_le_mul_of_nonneg_right hhi (hm₀.le.trans hmg)]

private lemma power_tangent {γ y : ℝ} (hg : 0 < γ) (hg' : γ ≤ 1) (hy : 0 < y) :
    G γ y ≤ γ*(y-1) := by
  have h := rpow_one_add_le_one_add_mul_self
    (show -1 ≤ y-1 by linarith only [hy]) hg.le hg'
  rw [show 1+(y-1)=y by ring] at h
  unfold G
  linarith only [h]

private lemma power_secant {γ y : ℝ} (hg : 0 < γ) (hg' : γ ≤ 1) (hy : 1 < y) :
    γ/y*(y-1) ≤ G γ y := by
  have hy₀ := one_pos.trans hy
  have h := power_tangent hg hg' (inv_pos.mpr hy₀)
  unfold G at h ⊢
  rw [inv_rpow hy₀.le] at h
  refine le_trans (b := (y^γ-1)/y^γ) ?_
    (div_le_self (sub_nonneg.mpr (one_le_rpow hy.le hg.le)) (one_le_rpow hy.le hg.le))
  simp only [div_eq_mul_inv]
  have he := congrArg (fun t => γ*t) (mul_inv_cancel₀ hy₀.ne')
  linarith only [h, he, mul_inv_cancel₀ (rpow_pos_of_pos hy₀ γ).ne']

theorem slope {γ b m h y S : ℝ} (hg : 0 < γ) (hgm : γ ≤ m) (hm : m ≤ 1)
    (hb : 0 < b) (hh : 0 < h) (hlo : (m-γ*b/(1+b))^2 ≤ h*(γ*b/(1+b)))
    (hhi : (1-m)^2 ≤ h) (hy : 0 < y) (hs : b*(y-1) ≤ S+1) :
    S * (G γ y - m*(y-1)) ≤ 0 ∨ (G γ y - m*(y-1))^2 ≤ h * A γ y := by
  have hg' := hgm.trans hm
  have ht := power_tangent hg hg' hy
  have hb' : 0 < 1+b := by positivity
  by_cases h₀ : y = 1
  · left
    simp [h₀, G]
  rcases le_or_gt (S * (G γ y - m*(y-1))) 0 with hgood | hbad
  · exact Or.inl hgood
  right
  have hsec : γ*b/(1+b) ≤ G γ y / (y-1) ∧ G γ y / (y-1) ≤ 1 := by
    rcases lt_or_gt_of_ne h₀ with hlt | hgt
    · have hl : γ*b/(1+b) ≤ γ := (div_le_iff₀ hb').mpr (by linarith only [hg])
      have hu := rpow_le_rpow_of_exponent_ge hy hlt.le hg'
      rw [rpow_one] at hu
      refine ⟨hl.trans ((le_div_iff_of_neg (sub_neg.mpr hlt)).mpr ht), ?_⟩
      apply (div_le_iff_of_neg (sub_neg.mpr hlt)).mpr
      unfold G
      linarith only [hu]
    · have hY := sub_pos.mpr hgt
      have hS : S < 0 := by
        by_contra! h
        exact hbad.not_ge (mul_nonpos_of_nonneg_of_nonpos h
          (sub_nonpos.mpr (ht.trans (mul_le_mul_of_nonneg_right hgm hY.le))))
      have hby : b*y ≤ 1+b := by linarith only [hs, hS]
      have hl : γ*b/(1+b) ≤ γ/y := by
        rw [div_le_div_iff₀ hb' hy]
        linarith only [mul_le_mul_of_nonneg_left hby hg.le]
      exact ⟨hl.trans ((le_div_iff₀ hY).mpr (power_secant hg hg' hgt)),
        ((div_le_iff₀ hY).mpr ht).trans hg'⟩
  have hq := secant_budget (hg.trans_le hgm) hm hh hlo hhi hsec.1 hsec.2
  have he := div_mul_cancel₀ (G γ y) (sub_ne_zero.mpr h₀)
  calc
    _ = (G γ y / (y-1) - m)^2 * (y-1)^2 := by rw [← mul_pow, sub_mul, he]
    _ ≤ h * (G γ y / (y-1)) * (y-1)^2 := mul_le_mul_of_nonneg_right hq (sq_nonneg _)
    _ = h * A γ y := by rw [sq, ← mul_assoc, mul_assoc h, he, mul_assoc, A]

#print axioms slope
end ReducedModel.Slower
