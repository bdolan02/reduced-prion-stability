import HighContinuous
import HighSign

/- Compactness and the sign on the locus where the primary derivative vanishes. -/
namespace ReducedModel.High
open Real Set
noncomputable section

variable {a b β γ p : ℝ} {v : Triple}

lemma y_positive (γ : ℝ) (hv : v ∈ orthant) : 0 < y γ v :=
  mul_pos hv.2.2 (rpow_pos_of_pos hv.2.1 _)

lemma speed_positive (hβ : 0 ≤ β) (hβ' : β < 1) (γ p : ℝ) (hv : v ∈ orthant) :
    0 < speedX β γ p v := div_pos hv.1 (d_positive hβ hβ' γ p hv)

lemma power_w (hγ : 0 < γ) (hp : 1 ≤ p) (hv : v ∈ orthant) :
    (r γ p v / v.2.2) ^ (γ/p) = v.2.1 := by
  have hp' : 0 < p := by linarith
  rw [r, mul_div_cancel_left₀ _ hv.2.2.ne', ← rpow_mul hv.2.1.le,
    show p/γ*(γ/p) = 1 by field_simp, rpow_one]

/-- Inverse of v ↦ (P,y,1/w). These are the three arguments of the
relative entropies with strictly positive coefficients. -/
def unpack (β γ p : ℝ) (q : Triple) : Triple :=
  let w := 1 / q.2.2
  let z := q.2.1 / w ^ (1/γ)
  (q.1 * Above.D β (z * w ^ (p/γ)), w, z)

lemma unpack_cont (β γ p : ℝ) : ContinuousOn (unpack β γ p) orthant := by
  intro q hq
  have h₁ : ContinuousAt (fun v : Triple => v.1) q := continuous_fst.continuousAt
  have h₂ : ContinuousAt (fun v : Triple => v.2.1) q := continuous_snd.fst.continuousAt
  have h₃ : ContinuousAt (fun v : Triple => v.2.2) q := continuous_snd.snd.continuousAt
  have hw := (continuousAt_const (y := (1:ℝ))).div h₃ hq.2.2.ne'
  have h : 0 < 1/q.2.2 := one_div_pos.mpr hq.2.2
  have hz := h₂.div (hw.rpow_const (p := 1/γ) (Or.inl h.ne')) (rpow_pos_of_pos h _).ne'
  have hr := hz.mul (hw.rpow_const (p := p/γ) (Or.inl h.ne'))
  have hd := ((hr.sub_const 1).const_mul β).const_add 1
  exact ((h₁.mul hd).prodMk (hw.prodMk hz)).continuousWithinAt

lemma unpack_positive (hβ : 0 ≤ β) (hβ' : β < 1) (γ p : ℝ)
    (hv : v ∈ orthant) : unpack β γ p v ∈ orthant := by
  have hw := one_div_pos.mpr hv.2.2
  have hz := div_pos hv.2.1 (rpow_pos_of_pos hw (1/γ))
  have hr := mul_pos hz (rpow_pos_of_pos hw (p/γ))
  refine ⟨mul_pos hv.1 ?_,hw,hz⟩
  unfold Above.D
  linarith only [hβ', mul_nonneg hβ hr.le]

lemma unpack_left (hβ : 0 ≤ β) (hβ' : β < 1) (γ p : ℝ) (hv : v ∈ orthant) :
    unpack β γ p (speedX β γ p v, y γ v, 1/v.2.1) = v := by
  have hd := d_positive hβ hβ' γ p hv
  simp only [unpack, one_div, inv_inv, y, mul_div_cancel_right₀ _
    (rpow_pos_of_pos hv.2.1 γ⁻¹).ne']
  change (v.1 / d β γ p v * d β γ p v, v.2.1, v.2.2) = v
  rw [div_mul_cancel₀ _ hd.ne']

lemma high_lower (ha : 0 < a) (hβ : 0 ≤ β) (hβ' : β < 1)
    (hγ : 0 < γ) (hp : 1 ≤ p) (hv : v ∈ orthant) :
    (1-β) * L (speedX β γ p v) + b * L (y γ v) + (a+b)/(2*γ)*L (1/v.2.1) ≤
      cost a b β γ p v := by
  have hp' : 0 < p := by linarith
  have hr := r_positive γ p hv
  have hl : 1-β ≤ d β γ p v := by
    unfold d Above.D
    linarith only [mul_nonneg hβ hr.le]
  have hmain := mul_le_mul_of_nonneg_right hl (L_nonneg (speed_positive hβ hβ' γ p hv))
  have second := mul_nonneg (div_nonneg (mul_nonneg ha.le hβ) hp'.le)
    (add_nonneg (L_nonneg hr) (mul_nonneg (sub_nonneg.mpr hp) (L_nonneg hv.2.2)))
  have last := mul_nonneg hβ (mul_nonneg hv.2.2.le
    (Above.J_nonneg hp (div_pos hγ hp') (div_pos hr hv.2.2)))
  change _ ≤ d β γ p v * L (speedX β γ p v) + b*L (y γ v) +
    a*β/p*(L (r γ p v)+(p-1)*L v.2.2) +
    β*(v.2.2 * Above.J p (γ/p) (r γ p v / v.2.2)) + (a+b)/(2*γ)*L (1/v.2.1)
  linarith only [hmain, second, last]

lemma high_pos (ha : 0 < a) (hb : 0 < b) (hβ : 0 ≤ β) (hβ' : β < 1)
    (hγ : 0 < γ) (hp : 1 ≤ p) (hv : v ∈ orthant) (hn : v ≠ unitState) :
    0 < cost a b β γ p v := by
  have hP := speed_positive hβ hβ' γ p hv
  have hy := y_positive γ hv
  have hi := one_div_pos.mpr hv.2.1
  have hc : 0 < (a+b)/(2*γ) := by positivity
  have h₁ := mul_nonneg (sub_nonneg.mpr hβ'.le) (L_nonneg hP)
  have h₂ := mul_nonneg hb.le (L_nonneg hy)
  have h₃ := mul_nonneg hc.le (L_nonneg hi)
  apply lt_of_lt_of_le _ (high_lower ha hβ hβ' hγ hp hv)
  by_contra! hh
  have e₁ : speedX β γ p v = 1 := by
    by_contra he
    linarith only [hh,h₂,h₃,mul_pos (sub_pos.mpr hβ') (L_pos hP he)]
  have e₂ : y γ v = 1 := by
    by_contra he
    linarith only [hh,h₁,h₃,mul_pos hb (L_pos hy he)]
  have e₃ : 1/v.2.1 = 1 := by
    by_contra he
    linarith only [hh,h₁,h₂,mul_pos hc (L_pos hi he)]
  apply hn
  have he := unpack_left hβ hβ' γ p hv
  rw [e₁,e₂,e₃] at he
  simpa [unpack, unitState, Above.D] using he.symm

lemma high_trap (ha : 0 < a) (hb : 0 < b) (hβ : 0 ≤ β) (hβ' : β < 1)
    (hγ : 0 < γ) (hp : 1 ≤ p) (C : ℝ) :
    ∃ K : Set Triple, IsCompact K ∧ K ⊆ orthant ∧
      ∀ v ∈ orthant, cost a b β γ p v ≤ C → v ∈ K := by
  have hc : 0 < (a+b)/(2*γ) := by positivity
  let A : Set Triple := box (C/(1-β)) ×ˢ box (C/b) ×ˢ box (C/((a+b)/(2*γ)))
  have hA : IsCompact A := isCompact_Icc.prod (isCompact_Icc.prod isCompact_Icc)
  have hin : A ⊆ orthant := by
    intro q hq
    exact ⟨(exp_pos _).trans_le hq.1.1, (exp_pos _).trans_le hq.2.1.1,
      (exp_pos _).trans_le hq.2.2.1⟩
  refine ⟨unpack β γ p '' A, hA.image_of_continuousOn ((unpack_cont β γ p).mono hin), ?_, ?_⟩
  · rintro _ ⟨v,hv,rfl⟩
    exact unpack_positive hβ hβ' γ p (hin hv)
  · intro q hq hC
    have hP := speed_positive hβ hβ' γ p hq
    have hy := y_positive γ hq
    have hi := one_div_pos.mpr hq.2.1
    have h₁ := mul_nonneg (sub_nonneg.mpr hβ'.le) (L_nonneg hP)
    have h₂ := mul_nonneg hb.le (L_nonneg hy)
    have h₃ := mul_nonneg hc.le (L_nonneg hi)
    have hsum := (high_lower ha hβ hβ' hγ hp hq).trans hC
    refine ⟨(speedX β γ p q, y γ q, 1/q.2.1), ⟨?_, ?_, ?_⟩, unpack_left hβ hβ' γ p hq⟩
    · exact L_box hP ((le_div_iff₀ (sub_pos.mpr hβ')).mpr (by linarith only [hsum,h₂,h₃]))
    · exact L_box hy ((le_div_iff₀ hb).mpr (by linarith only [hsum,h₁,h₃]))
    · exact L_box hi ((le_div_iff₀ hc).mpr (by linarith only [hsum,h₁,h₂]))

#print axioms high_pos
#print axioms high_trap
end
end ReducedModel.High
