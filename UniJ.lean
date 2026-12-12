import SlowGlobal

/-! A continuously differentiable penalty for the signed filter deviation. -/
namespace ReducedModel.Uniform
open Real Recip Set
noncomputable section

def J (γ F : ℝ) := if F ≤ 0 then γ*F^2/2 else H γ (1+F)/γ

def j (γ F : ℝ) := if F ≤ 0 then γ*F else G γ (1+F)/γ

lemma J_zero (γ : ℝ) : J γ 0 = 0 := by
  simp [J]

lemma j_zero (γ : ℝ) : j γ 0 = 0 := by
  simp [j]

lemma J_pos {γ F : ℝ} (hg : 0 < γ) (hn : F ≠ 0) : 0 < J γ F := by
  unfold J
  split
  · exact div_pos (mul_pos hg (sq_pos_of_ne_zero hn)) (by norm_num)
  · rename_i h
    have hp := lt_of_not_ge h
    exact div_pos (H_pos hg (add_pos one_pos hp) (lt_add_of_pos_right 1 hp).ne') hg

private lemma left_deriv {γ F : ℝ} (hf : F ≤ 0) :
    HasDerivWithinAt (J γ) (j γ F) (Iic 0) F := by
  have hd : HasDerivAt (fun u : ℝ => γ*u^2/2) (γ*F) F := by
    apply ((((hasDerivAt_id' F).pow 2).const_mul γ).div_const 2).congr_deriv
    norm_num
    ring
  rw [j, if_pos hf]
  refine hd.hasDerivWithinAt.congr_of_mem ?_ hf
  intro u hu
  rw [J, if_pos (show u ≤ 0 from hu)]

private lemma right_deriv {γ F : ℝ} (hg : 0 < γ) (hf : 0 ≤ F) :
    HasDerivWithinAt (J γ) (j γ F) (Ici 0) F := by
  have hd : HasDerivAt (fun u : ℝ => H γ (1+u)) (G γ (1+F)) F := by
    simpa only [mul_one, Function.comp_def] using
      (H_deriv hg (add_pos_of_pos_of_nonneg one_pos hf)).comp F ((hasDerivAt_id' F).const_add 1)
  have hj : j γ F = G γ (1+F)/γ := by
    rcases hf.eq_or_lt with rfl | hp
    · simp [j, G]
    · rw [j, if_neg hp.not_ge]
  rw [hj]
  refine (hd.div_const γ).hasDerivWithinAt.congr_of_mem ?_ hf
  intro u hu
  rcases (show 0 ≤ u from hu).eq_or_lt with rfl | hp
  · simp [J, H, G]
  · rw [J, if_neg hp.not_ge]

lemma J_deriv {γ : ℝ} (hg : 0 < γ) (F : ℝ) : HasDerivAt (J γ) (j γ F) F := by
  rcases lt_trichotomy F 0 with hf | rfl | hf
  · exact (left_deriv hf.le).hasDerivAt (Iic_mem_nhds hf)
  · have hd := (left_deriv (γ := γ) (F := 0) le_rfl).union (right_deriv hg le_rfl)
    rw [Iic_union_Ici] at hd
    exact hasDerivWithinAt_univ.mp hd
  · exact (right_deriv hg hf.le).hasDerivAt (Ici_mem_nhds hf)

lemma j_cont {γ : ℝ} (hg : 0 < γ) : Continuous (j γ) := by
  have hl : Continuous (fun F : ℝ => γ*F) := continuous_id'.const_mul γ
  have hr : Continuous (fun F : ℝ => G γ (1+F)/γ) := by
    have hc : Continuous (fun F : ℝ => 1+F) := continuous_const.add continuous_id'
    exact ((hc.rpow_const (fun _ => Or.inr hg.le)).sub (continuous_const (y := (1:ℝ)))).div_const γ
  refine hl.if_le hr continuous_id' (continuous_const (y := (0 : ℝ))) ?_
  intro F h
  change F = 0 at h
  subst F
  simp [G]

#print axioms J_deriv
#print axioms j_cont
#print axioms J_pos
#print axioms J_zero
#print axioms j_zero

end
end ReducedModel.Uniform
