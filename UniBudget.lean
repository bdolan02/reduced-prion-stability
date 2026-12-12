import UniDefs

/- The tangent at y treats both signs of y-1 in one comparison. -/
namespace ReducedModel.Uniform
open Real Recip

lemma tangent {γ y : ℝ} (hg : 0 < γ) (hu : γ ≤ 1) (hy : 0 < y) :
    G γ y ≤ γ*(y-1) := by
  have h := rpow_one_add_le_one_add_mul_self
    (show -1 ≤ y-1 by linarith only [hy]) hg.le hu
  rw [show 1+(y-1)=y by ring] at h
  unfold G
  linarith only [h]

lemma tangent_at {γ y f : ℝ} (hg : 0 < γ) (hu : γ ≤ 1) (hy : 0 < y) (hf : 0 < f) :
    y*G γ f ≤ y*G γ y+γ*y^γ*(f-y) := by
  have ht := tangent hg hu (div_pos hf hy)
  unfold G at ht ⊢
  rw [Real.div_rpow hf.le hy.le] at ht
  have hp := rpow_pos_of_pos hy γ
  field_simp at ht
  linarith only [ht]

lemma positive_branch {γ k y F : ℝ} (hg : 0 < γ) (hu : γ ≤ 1)
    (hk : 0 < k) (hk₁ : 1 ≤ k*γ) (hy : 0 < y) (hf : 0 < F) (ha : 0 ≤ A γ y) :
    0 ≤ cost γ k y F 1 := by
  have hq : 0 < 1+F := by positivity
  have ht := tangent_at hg hu hy hq
  have ht' := tangent hg hu hy
  have h₁ : 0 ≤ (γ-1/k)*H γ (1+F) :=
    mul_nonneg (sub_nonneg.mpr ((div_le_iff₀ hk).mpr (by linarith only [hk₁]))) (H_nonneg hg hq)
  have h₂ := mul_nonneg (sub_nonneg.mpr hk₁) ha
  have hi : (1+γ)*H γ (1+F) = (1+F)*G γ (1+F)-γ*F := by
    unfold H
    rw [mul_div_cancel₀ _ (show 1+γ ≠ 0 by positivity)]
    ring
  have he : γ * cost γ k y F 1 =
      (k*γ-1)*A γ y + γ*A γ y + (γ*(y-1)-G γ y) +
      (y*G γ y+γ*y^γ*(1+F-y)-y*G γ (1+F)) + (γ-1/k)*H γ (1+F) := by
    simp only [cost,j,J,if_neg (not_le.mpr hf)]
    have hG : y^γ = G γ y+1 := by unfold G; ring
    rw [hG]
    unfold A
    simp only [mul_sub, mul_add] at hi ⊢
    simp only [div_eq_mul_inv] at hi ⊢
    have he₀ : γ * γ⁻¹ = 1 := mul_inv_cancel₀ hg.ne'
    linear_combination -hi + ((F-(y-1))*G γ (1+F)-(1+k⁻¹)*H γ (1+F))*he₀
  apply nonneg_of_mul_nonneg_right _ hg
  rw [he]
  exact add_nonneg (add_nonneg (add_nonneg (add_nonneg h₂ (mul_nonneg hg.le ha))
    (sub_nonneg.mpr ht')) (sub_nonneg.mpr ht)) h₁

lemma strict_cost {γ k y F c : ℝ} (hg : 0 < γ) (hu : γ ≤ 1)
    (hk : 0 < k) (hk₁ : 1 ≤ k*γ) (hy : 0 < y) (hc : c < 1) (hn : y ≠ 1 ∨ F ≠ 0) :
    0 < cost γ k y F c := by
  by_cases hf : F = 0
  · have hy' := hn.resolve_right (not_not.mpr hf)
    simpa [cost,hf,J_zero,j_zero] using mul_pos hk (Slower.power_gap hy hg hy')
  have ha : 0 ≤ A γ y := by
    by_cases h : y = 1
    · simp [A,h]
    · exact (Slower.power_gap hy hg h).le
  have h : 0 ≤ cost γ k y F 1 := by
    rcases lt_or_gt_of_ne hf with h | h
    · have hk' : 1 ≤ k := hk₁.trans (mul_le_of_le_one_right hk.le hu)
      have hk'' : 1/k ≤ 1 := (div_le_one hk).mpr hk'
      have h₁ := mul_le_mul_of_nonpos_left (tangent hg hu hy) h.le
      have h₂ := mul_nonneg (sub_nonneg.mpr hk'') (mul_nonneg hg.le (sq_nonneg F))
      simp only [cost,J,j,if_pos h.le]
      linarith only [mul_nonneg hk.le ha,h₁,h₂]
    · exact positive_branch hg hu hk hk₁ hy h ha
  have he := mul_lt_mul_of_pos_right hc (mul_pos (show 0 < 1+1/k by positivity) (J_pos hg hf))
  unfold cost at h ⊢
  linarith only [h,he]

#print axioms positive_branch
#print axioms strict_cost
end ReducedModel.Uniform
