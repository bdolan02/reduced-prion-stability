import Global

namespace ReducedModel.Band
open Real

/-- For bounded y, either the y term or the z term controls the square
of the deviation of y. No upper bound on z is required. -/
lemma coercive {α γ p y z M : ℝ} (ha : 0 < α) (ha' : α < 1)
    (hg : 0 < γ) (hg' : γ ≤ 1) (hp : 0 ≤ p) (hp' : γ ≤ 1-p)
    (hy : 0 < y) (hz : 0 < z) (hm : 2 ≤ M) (hy' : y ≤ M) :
    let D := α+(1-α)*(y^p*z^(1-p))
    let D₁ := α+(1-α)*z^(1-p)
    γ/(M^2)*(y-1)^2 ≤ (y^γ-1)*(y-1)/D ∨
      γ^2/(4*M^2)*(y-1)^2 ≤ (z^(1-p)-1)*(z^γ-1)/D₁ := by
  intro D D₁
  have hM : 0 < M := by linarith only [hm]
  have hM1 : 1 ≤ M := by linarith only [hm]
  have hβ := sub_pos.mpr ha'
  have hq := hg.trans_le hp'
  have ht {t : ℝ} (ht : 0 < t) : t^γ ≤ 1+γ*(t-1) := by
    have h := rpow_one_add_le_one_add_mul_self (show -1 ≤ t-1 by linarith only [ht]) hg.le hg'
    rwa [show 1+(t-1)=t by ring] at h
  have hsec {t : ℝ} (ht' : 0 < t) : γ/t*(t-1) ≤ (t^γ-1)/t^γ := by
    have h := ht (inv_pos.mpr ht')
    rw [inv_rpow ht'.le] at h
    simp only [div_eq_mul_inv]
    have he := mul_inv_cancel₀ ht'.ne'
    have he' := mul_inv_cancel₀ (rpow_pos_of_pos ht' γ).ne'
    linarith only [h, congrArg (fun u => γ*u) he, he']
  rcases le_total z M with hzm|hmz
  · left
    have hD : 0 < D := add_pos ha (mul_pos hβ
      (mul_pos (rpow_pos_of_pos hy p) (rpow_pos_of_pos hz (1-p))))
    have hr : y^p*z^(1-p) ≤ M := by
      calc
        _ ≤ M^p*M^(1-p) := mul_le_mul (rpow_le_rpow hy.le hy' hp)
          (rpow_le_rpow hz.le hzm hq.le) (rpow_pos_of_pos hz _).le (rpow_pos_of_pos hM _).le
        _ = M := by rw [← rpow_add hM, show p+(1-p)=1 by ring, rpow_one]
    have hDM : D ≤ M := by
      unfold D
      linarith only [mul_le_mul_of_nonneg_left hr hβ.le, mul_le_mul_of_nonneg_left hM1 ha.le]
    have hs : γ/M*(y-1)^2 ≤ (y^γ-1)*(y-1) := by
      rw [sq, ← mul_assoc]
      rcases le_total y 1 with h|h
      · apply mul_le_mul_of_nonpos_right _ (sub_nonpos.mpr h)
        have hgm : γ/M ≤ γ := (div_le_iff₀ hM).mpr (by
          simpa only [mul_one] using mul_le_mul_of_nonneg_left hM1 hg.le)
        exact (show y^γ-1 ≤ γ*(y-1) by linarith only [ht hy]).trans
          (mul_le_mul_of_nonpos_right hgm (sub_nonpos.mpr h))
      · apply mul_le_mul_of_nonneg_right _ (sub_nonneg.mpr h)
        have hY := one_le_rpow h hg.le
        calc
          _ ≤ γ/y*(y-1) := mul_le_mul_of_nonneg_right
            (div_le_div_of_nonneg_left hg.le hy hy') (sub_nonneg.mpr h)
          _ ≤ (y^γ-1)/y^γ := hsec hy
          _ ≤ y^γ-1 := div_le_self (sub_nonneg.mpr hY) hY
    calc
      _ = (γ/M*(y-1)^2)/M := by ring
      _ ≤ (γ/M*(y-1)^2)/D := div_le_div_of_nonneg_left (by positivity) hD hDM
      _ ≤ _ := div_le_div_of_nonneg_right hs hD.le
  · right
    have hz1 := hM1.trans hmz
    have hZ := one_le_rpow hz1 hg.le
    have hzq := rpow_le_rpow_of_exponent_le hz1 hp'
    have hQ := hZ.trans hzq
    have hD₁ : 0 < D₁ := add_pos ha (mul_pos hβ (rpow_pos_of_pos hz _))
    have hd : D₁ ≤ z^(1-p) := by
      unfold D₁
      linarith only [mul_le_mul_of_nonneg_left hQ ha.le]
    have hhalf : γ/2 ≤ (z^γ-1)/z^γ := by
      refine le_trans ?_ (hsec hz)
      field_simp
      linarith only [hm,hmz]
    have hqhalf : γ/2 ≤ (z^(1-p)-1)/D₁ := by
      calc
        _ ≤ (z^γ-1)/z^γ := hhalf
        _ ≤ (z^(1-p)-1)/z^(1-p) := by
          rw [div_le_div_iff₀ (rpow_pos_of_pos hz γ) (rpow_pos_of_pos hz (1-p))]
          linarith only [hzq]
        _ ≤ _ := div_le_div_of_nonneg_left (sub_nonneg.mpr hQ) hD₁ hd
    have hyM : (y-1)^2 ≤ M^2 := by
      have h₁ : 0 ≤ M-(y-1) := by linarith only [hy']
      have h₂ : 0 ≤ M+(y-1) := by linarith only [hm,hy]
      linarith only [mul_nonneg h₁ h₂]
    calc
      _ ≤ γ^2/(4*M^2)*M^2 := mul_le_mul_of_nonneg_left hyM (by positivity)
      _ = γ/2*(γ/2) := by field_simp; norm_num
      _ ≤ (z^(1-p)-1)/D₁*(z^γ-1) := mul_le_mul hqhalf
        (hhalf.trans (div_le_self (sub_nonneg.mpr hZ) hZ)) (by positivity)
        (div_nonneg (sub_nonneg.mpr hQ) hD₁.le)
      _ = _ := by ring

#print axioms coercive
end ReducedModel.Band
