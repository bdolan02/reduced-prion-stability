import UniGlobal

/- Only the denominator slope on the eventual region needs to be bounded. -/
namespace ReducedModel.Box
open Real Recip _root_.ReducedModel.Uniform

structure Hyp (a b β γ p k T L N M : ℝ) : Prop where
  ha : a < 1
  ha₀ : 0 < a
  hb : 0 < b
  hβ : 0 < β
  hβ' : β < 1
  hg : 0 < γ
  hp : 0 ≤ p
  hexp : γ ≤ 1-p
  hk : 0 < k
  hk₁ : 1-γ ≤ k*γ
  hka : k*(1-a) = a
  hN : 1 < N
  hNM : N < M
  hT : 1 < T
  hn : a+b < a*L
  hR : L < (1-β)*T^γ
  hL : L < 1-β+(b+β/T)*N
  hcap : β*M ≤ a*(1+γ)*(1-β+β*M)

lemma cap {a b β γ p k T L N M x y z : ℝ} (w : Hyp a b β γ p k T L N M)
    (hx : 0 ≤ x) (hy : 0 < y) (hz : 0 < z) (hym : y ≤ M) (hzm : z ≤ M) :
    C β γ p x y z * (1+1/k) < 1+γ := by
  have hd := dpos w.hβ w.hβ' p hy hz
  have hp' := w.hg.trans_le w.hexp
  have hm := hy.trans_le hym
  have hr : 0 < r p y z := mul_pos (rpow_pos_of_pos hy _) (rpow_pos_of_pos hz _)
  have hrm : r p y z ≤ M := by
    unfold r
    refine (mul_le_mul (rpow_le_rpow hy.le hym w.hp) (rpow_le_rpow hz.le hzm hp'.le)
      (rpow_pos_of_pos hz _).le (rpow_pos_of_pos hm _).le).trans_eq ?_
    rw [← rpow_add hm,show p+(1-p)=1 by ring, rpow_one]
  have hα := sub_pos.mpr w.hβ'
  have ht := add_pos hα (mul_pos w.hβ hm)
  have hs : β*r p y z / D β p y z ≤ a*(1+γ) := by
    apply le_trans _ ((div_le_iff₀ ht).mpr w.hcap)
    rw [div_le_div_iff₀ hd ht]
    unfold D
    linarith only [mul_nonneg (mul_pos w.hβ hα).le (sub_nonneg.mpr hrm)]
  have hw := div_pos (rpow_pos_of_pos hy γ) (rpow_pos_of_pos hz γ)
  have h : p*(1-x/D β p y z)+(1-p)*(1-y^γ/z^γ) < 1 := by
    linarith only [mul_nonneg w.hp (div_nonneg hx hd.le), mul_pos hp' hw]
  have H : C β γ p x y z < a*(1+γ) :=
    (mul_lt_of_lt_one_right (div_pos (mul_pos w.hβ hr) hd) h).trans_le hs
  have hi : 1+1/k = 1/a := by
    have ha := w.ha₀
    have hk := w.hk
    field_simp
    linarith only [w.hka]
  rw [hi,← mul_div_assoc, mul_one]
  exact (div_lt_iff₀ w.ha₀).mpr (by linarith only [H])

lemma dissipation {γ k y F c : ℝ} (hg : 0 < γ) (hu : γ ≤ 1)
    (hk₁ : 1-γ ≤ k*γ) (hk : 0 < k) (hy : 0 < y) (hc : c*(1+1/k) < 1+γ)
    (hn : y ≠ 1 ∨ F ≠ 0) : 0 < cost γ k y F c := by
  by_cases hf : F = 0
  · have hy' := hn.resolve_right (not_not.mpr hf)
    simpa [cost,hf,J_zero,j_zero] using mul_pos hk (Slower.power_gap hy hg hy')
  have ha : 0 ≤ A γ y := by
    by_cases h : y = 1
    · simp [A,h]
    · exact (Slower.power_gap hy hg h).le
  have ht := tangent hg hu hy
  rcases lt_or_gt_of_ne hf with h | h
  · have h₁ := mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr ht) h.le
    have h₂ := mul_pos (sub_pos.mpr (show c*(1+1/k)<2 by linarith only [hc,hu]))
      (mul_pos hg (sq_pos_of_ne_zero hf))
    simp only [cost,J,j,if_pos h.le]
    linarith only [mul_nonneg hk.le ha,h₁,h₂]
  have hq : 0 < 1+F := by positivity
  have ht' := tangent_at hg hu hy hq
  have h₁ := mul_pos (sub_pos.mpr hc) (H_pos hg hq (lt_add_of_pos_right 1 h).ne')
  have h₂ := mul_nonneg (sub_nonneg.mpr hk₁) ha
  have hi : (1+γ)*H γ (1+F) = (1+F)*G γ (1+F)-γ*F := by
    unfold H
    rw [mul_div_cancel₀ _ (show 1+γ ≠ 0 by positivity)]
    ring
  have he : γ * cost γ k y F c =
      (k*γ-(1-γ))*A γ y + (γ*(y-1)-G γ y) +
      (y*G γ y+γ*y^γ*(1+F-y)-y*G γ (1+F)) + (1+γ-c*(1+1/k))*H γ (1+F) := by
    simp only [cost,j,J,if_neg (not_le.mpr h)]
    have hG : y^γ = G γ y+1 := by unfold G; ring
    rw [hG]
    unfold A
    simp only [mul_sub, mul_add] at hi ⊢
    simp only [div_eq_mul_inv] at hi ⊢
    have he₀ : γ * γ⁻¹ = 1 := mul_inv_cancel₀ hg.ne'
    linear_combination -hi + ((F-(y-1))*G γ (1+F)-c*(1+k⁻¹)*H γ (1+F))*he₀
  apply pos_of_mul_pos_right _ hg.le
  rw [he]
  exact add_pos_of_nonneg_of_pos (add_nonneg (add_nonneg h₂ (sub_nonneg.mpr ht))
    (sub_nonneg.mpr ht')) h₁

#print axioms cap
#print axioms dissipation
end ReducedModel.Box
