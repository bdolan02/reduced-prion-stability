import HighDefs

/-! Derivatives for the two high-power state functions along scaled forward solutions. -/
namespace ReducedModel.High
open Real Set
noncomputable section

lemma power_rate {u γ P : ℝ} {w z : ℝ → ℝ} (q : ℝ) (hw : 0 < w u)
    (dw : HasDerivAt w (γ * w u * (P - w u)) u)
    (dz : HasDerivAt z (z u * (w u - 1)) u) :
    HasDerivAt (fun v => z v * w v ^ q)
      (z u * w u ^ q * ((w u - 1) + q * γ * (P - w u))) u := by
  apply (dz.mul (dw.rpow_const (p := q) (Or.inl hw.ne'))).congr_deriv
  rw [rpow_sub_one hw.ne']
  field_simp

lemma reciprocal_rate {u γ P : ℝ} {w : ℝ → ℝ} (a b : ℝ) (hγ : 0 < γ)
    (hw : 0 < w u) (dw : HasDerivAt w (γ * w u * (P - w u)) u) :
    HasDerivAt (fun v => (a+b)/(2*γ) * Above.L (1/w v))
      ((a+b)/2*((w u-1)/w u*(P-w u))) u := by
  have dinv : HasDerivAt (fun v => 1 / w v)
      (-(γ * w u * (P - w u)) / (w u)^2) u := by
    simpa only [zero_mul, one_mul, zero_sub] using
      (hasDerivAt_const u (1 : ℝ)).fun_div dw hw.ne'
  have dL := Above.derivL (u := fun v => 1 / w v) (t := u) (one_div_pos.mpr hw) dinv
  apply (dL.const_mul ((a+b)/(2*γ))).congr_deriv
  field_simp
  ring

lemma high_from_rates {a b α γ p u : ℝ} {v : ℝ → Triple}
    (hγ : 0 < γ) (hp : 1 ≤ p) (hα : 0 < α) (hα' : α ≤ 1)
    (hv : v u ∈ orthant)
    (rates : bridgeRates a b α ((1-p)/γ) (p/γ) u
      (fun t => (v t).1) (fun t => coord ((1-p)/γ) (p/γ) (v t))
      (fun t => (v t).2.1) (fun t => (v t).2.2)) :
    HasDerivAt (fun t => cost a b (1-α) γ p (v t)) (change a b (1-α) γ p (v u)) u ∧
    HasDerivAt (fun t => aux (1-α) γ p (v t)) (auxRate a b (1-α) γ p (v u)) u := by
  let β := 1-α
  let s := (1-p)/γ
  let t := p/γ
  let X := fun i => (v i).1
  let W := fun i => (v i).2.1
  let Z := fun i => (v i).2.2
  let Y := fun i => y γ (v i)
  let R := fun i => r γ p (v i)
  let P := X u / Above.D β (R u)
  have hx : 0 < X u := hv.1
  have hw : 0 < W u := hv.2.1
  have hz : 0 < Z u := hv.2.2
  have hy : 0 < Y u := mul_pos hz (rpow_pos_of_pos hw (1/γ))
  have hr : 0 < R u := mul_pos hz (rpow_pos_of_pos hw (p/γ))
  have hp' : 0 < p := lt_of_lt_of_le one_pos hp
  have hst : s+t = 1/γ := by unfold s t; ring
  have he : coord s t (v u) = Y u := by
    change Z u * W u ^ t * W u ^ s = Z u * W u ^ (1/γ)
    rw [mul_assoc, ← rpow_add hw, add_comm t s, hst]
  have hd : α+(1-α)*(Z u * W u ^ t) = Above.D β (R u) := by
    change α+(1-α)*R u = 1+(1-α)*(R u-1)
    ring
  have hd' : 0 < Above.D β (R u) := by
    rw [← hd]
    exact add_pos_of_pos_of_nonneg hα (mul_nonneg (sub_nonneg.mpr hα') hr.le)
  have hs : speed α t (X u) (W u) (Z u) = P := by
    unfold speed P
    rw [hd]
  have hpow : (R u / Z u) ^ (γ/p) = W u := by
    change (Z u * W u ^ (p/γ) / Z u) ^ (γ/p) = W u
    rw [mul_div_cancel_left₀ _ hz.ne', ← rpow_mul hw.le,
      show p/γ*(γ/p) = 1 by field_simp, rpow_one]
  obtain ⟨dx, _, dw, dz⟩ := rates
  have dx' : HasDerivAt X (Above.xRate a b β P (Y u) (R u)) u := by
    apply dx.congr_deriv
    change a*(1-X u)+b*(1-X u*coord s t (v u)/(α+(1-α)*(Z u*W u^t))) = _
    rw [he, hd]
    unfold Above.xRate P
    field_simp
    ring
  have dw' : HasDerivAt W (γ * W u * (P - W u)) u := by
    apply dw.congr_deriv
    change W u * ((speed α t (X u) (W u) (Z u)-W u)/(s+t)) = _
    rw [hs, hst]
    field_simp
  have dz' : HasDerivAt Z (Z u * ((R u / Z u) ^ (γ/p)-1)) u := by
    rw [hpow]
    exact dz
  have dy' : HasDerivAt Y (Y u * (P-1)) u := by
    apply (power_rate (1/γ) hw dw' (z := Z) dz).congr_deriv
    change Y u * ((W u-1)+1/γ*γ*(P-W u)) = _
    rw [one_div_mul_cancel hγ.ne']
    ring
  have dr : HasDerivAt R (Above.rRate p (γ/p) P (R u) (Z u)) u := by
    apply (power_rate (p/γ) hw dw' (z := Z) dz).congr_deriv
    change R u * ((W u-1)+p/γ*γ*(P-W u)) = _
    unfold Above.rRate Above.V
    rw [hpow, div_mul_cancel₀ _ hγ.ne']
    field_simp
    ring
  have dE := Above.derivative (k := γ/p) hp hx hy hr hz hd' dx' dy' dr dz'
  have dd : HasDerivAt (fun i => d β γ p (v i))
      (β * Above.rRate p (γ/p) P (R u) (Z u)) u :=
    ((dr.sub_const 1).const_mul β).const_add 1
  exact ⟨dE.add (reciprocal_rate a b hγ hw dw'), (dx'.sub dd).mul (dy'.sub_const 1)⟩

variable {l δ μ τ h γ p V₀ Q₀ : ℝ} {x : ℝ → Triple}

theorem high_derivative (hx : Forward l δ μ τ h γ p x)
    (hγ : 0 < γ) (hμ : 0 < μ) (hv : 0 < V₀) (hq : 0 < Q₀) (hh : 0 ≤ h)
    (hp : 1 ≤ p) (he₁ : l = δ*V₀ + μ*Q₀) (he₂ : τ*V₀ = μ*(1+h*Q₀))
    {u : ℝ} (hu : 0 < u) :
    let β := 1-1/(1+h*Q₀)
    let v := scaled μ V₀ Q₀ x
    HasDerivAt (fun t => cost (δ/μ) (Q₀/V₀) β γ p (v t))
      (change (δ/μ) (Q₀/V₀) β γ p (v u)) u ∧
    HasDerivAt (fun t => aux β γ p (v t))
      (auxRate (δ/μ) (Q₀/V₀) β γ p (v u)) u := by
  have ht := div_pos hu hμ
  have H := hx.2 (u/μ) ht.le
  have ext := (hx.1 (u/μ) ht.le).hasDerivAt (Ici_mem_nhds ht)
  have e₁ : HasDerivAt (fun t => (x t).1) (originalField l δ μ τ h γ p (x (u/μ))).1 (u/μ) := by
    simpa using ext.hasFDerivAt.fst.hasDerivAt
  have e₂ : HasDerivAt (fun t => (x t).2.1) (originalField l δ μ τ h γ p (x (u/μ))).2.1 (u/μ) := by
    simpa using ext.hasFDerivAt.snd.fst.hasDerivAt
  have e₃ : HasDerivAt (fun t => (x t).2.2) (originalField l δ μ τ h γ p (x (u/μ))).2.2 (u/μ) := by
    simpa using ext.hasFDerivAt.snd.snd.hasDerivAt
  have hα : 0 < 1/(1+h*Q₀) := by positivity
  have hα' : 1/(1+h*Q₀) ≤ 1 :=
    (div_le_one (by positivity)).mpr (le_add_of_nonneg_right (mul_nonneg hh hq.le))
  have hpt : scaled μ V₀ Q₀ x u ∈ orthant :=
    ⟨div_pos H.1 hv, H.2.1, div_pos H.2.2 hq⟩
  have rates := bridge_rates (u := u) (V := fun t => (x t).1) (W := fun t => (x t).2.1)
    (Q := fun t => (x t).2.2) (p := p) hγ hμ hv hq hh H.2.1 H.2.2 he₁ he₂ e₁ e₂ e₃
  exact high_from_rates (a := δ/μ) (b := Q₀/V₀) hγ hp hα hα' hpt rates

#print axioms high_derivative
end
end ReducedModel.High
