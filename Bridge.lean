import Below

/-! Normalize the positive V, W, Q equations in the proposed reduced-model statement.
The new time u corresponds to original time u / μ. The parameter h is ω times Mp. -/
namespace ReducedModel
open Real
noncomputable section

def bridgeV (l δ μ τ h : ℝ) := (μ + l*h) / (τ + δ*h)
def bridgeQ (l δ μ τ h : ℝ) := (l*τ/(δ*μ)-1) / (τ/δ+h)

theorem bridge_equilibrium {l δ μ τ h : ℝ}
    (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ) (hτ : 0 < τ) (hh : 0 ≤ h)
    (hr : 1 < l*τ/(δ*μ)) :
    0 < bridgeV l δ μ τ h ∧ 0 < bridgeQ l δ μ τ h ∧
    l = δ * bridgeV l δ μ τ h + μ * bridgeQ l δ μ τ h ∧
    τ * bridgeV l δ μ τ h = μ * (1 + h * bridgeQ l δ μ τ h) := by
  have hd : 0 < τ + δ*h := by positivity
  have hd' : 0 < τ/δ + h := by positivity
  have hq : bridgeQ l δ μ τ h = (l*τ - δ*μ) / (μ*(τ+δ*h)) := by
    unfold bridgeQ
    field_simp
  refine ⟨?_, div_pos (sub_pos.mpr hr) hd', ?_, ?_⟩
  · unfold bridgeV
    positivity
  · rw [hq]
    unfold bridgeV
    field_simp
    ring
  · rw [hq]
    unfold bridgeV
    field_simp
    ring

def nx (μ V₀ : ℝ) (V : ℝ → ℝ) (u : ℝ) := V (u/μ) / V₀
def nw (μ : ℝ) (W : ℝ → ℝ) (u : ℝ) := W (u/μ)
def nz (μ Q₀ : ℝ) (Q : ℝ → ℝ) (u : ℝ) := Q (u/μ) / Q₀
def ny (μ Q₀ s t : ℝ) (W Q : ℝ → ℝ) (u : ℝ) :=
  nz μ Q₀ Q u * nw μ W u ^ t * nw μ W u ^ s

theorem bridge_positive {μ V₀ Q₀ u : ℝ} (s t : ℝ) {V W Q : ℝ → ℝ}
    (hV₀ : 0 < V₀) (hQ₀ : 0 < Q₀)
    (hV : 0 < V (u/μ)) (hW : 0 < W (u/μ)) (hQ : 0 < Q (u/μ)) :
    0 < nx μ V₀ V u ∧ 0 < ny μ Q₀ s t W Q u ∧
    0 < nw μ W u ∧ 0 < nz μ Q₀ Q u := by
  exact ⟨div_pos hV hV₀,
    mul_pos (mul_pos (div_pos hQ hQ₀) (rpow_pos_of_pos hW t)) (rpow_pos_of_pos hW s),
    hW, div_pos hQ hQ₀⟩

lemma bridge_scale {μ u c : ℝ} {f : ℝ → ℝ}
    (df : HasDerivAt f c (u/μ)) :
    HasDerivAt (fun v => f (v/μ)) (c/μ) u := by
  have h : HasDerivAt (fun v : ℝ => v/μ) (1/μ) u := (hasDerivAt_id' u).div_const μ
  exact (df.comp u h).congr_deriv (by ring)

lemma bridge_force {μ τ h V₀ Q₀ V w Q t : ℝ}
    (hV₀ : 0 < V₀) (hQ₀ : 0 < Q₀) (hh : 0 ≤ h)
    (hw : 0 < w) (hQ : 0 < Q)
    (he : τ * V₀ = μ * (1 + h * Q₀)) :
    τ / (1 + h*(w^t*Q)) * V =
    μ * speed (1/(1+h*Q₀)) t (V/V₀) w (Q/Q₀) := by
  have h₀ : 0 < 1 + h*Q₀ := by positivity
  have h₁ : 0 < 1 + h*(w^t*Q) := by positivity
  have hd : 1/(1+h*Q₀)+(1-1/(1+h*Q₀))*(Q/Q₀*w^t) =
      (1+h*(w^t*Q))/(1+h*Q₀) := by
    field_simp
    ring
  unfold speed
  rw [hd]
  calc
    _ = (τ*V₀)*V/((1+h*(w^t*Q))*V₀) := by field_simp
    _ = _ := by rw [he]; field_simp

lemma bridge_first {l δ μ V₀ Q₀ V Q F P U : ℝ}
    (hμ : 0 < μ) (hV₀ : 0 < V₀) (hQ₀ : 0 < Q₀)
    (he : l = δ*V₀ + μ*Q₀) (hf : F*V = μ*P) :
    (l - V*(δ + F*U*Q))/μ/V₀ =
    δ/μ*(1 - V/V₀) + Q₀/V₀*(1 - P*(Q/Q₀*U)) := by
  rw [he, show V*(δ + F*U*Q) = V*δ + (F*V)*U*Q by ring, hf]
  field_simp
  ring

lemma bridge_aux {u s t P : ℝ} {w z : ℝ → ℝ}
    (hw : 0 < w u) (hst : 0 < s+t)
    (dw : HasDerivAt w (w u * ((P - w u)/(s+t))) u)
    (dz : HasDerivAt z (z u * (w u - 1)) u) :
    HasDerivAt (fun v => z v * w v ^ t * w v ^ s)
      (z u * w u ^ t * w u ^ s * (P - 1)) u := by
  apply ((dz.mul (dw.rpow_const (p := t) (Or.inl hw.ne'))).mul
    (dw.rpow_const (p := s) (Or.inl hw.ne'))).congr_deriv
  simp only [Pi.mul_apply]
  rw [rpow_sub_one hw.ne', rpow_sub_one hw.ne']
  field_simp
  ring

/-- The four rate hypotheses of ReducedModel.derivative at time u. -/
def bridgeRates (a b α s t u : ℝ) (x y w z : ℝ → ℝ) : Prop :=
  HasDerivAt x (a*(1-x u)+b*(1-x u*y u/(α+(1-α)*(z u*w u^t)))) u ∧
  HasDerivAt y (y u * (speed α t (x u) (w u) (z u) - 1)) u ∧
  HasDerivAt w (w u * ((speed α t (x u) (w u) (z u) - w u)/(s+t))) u ∧
  HasDerivAt z (z u * (w u - 1)) u

/-- At every positive scaled time u the scalar rate hypotheses follow from the
original equations at u / μ. The statement also applies at any point where
the original curves have these two-sided derivatives. -/
theorem bridge_rates {l δ μ τ h γ p V₀ Q₀ u : ℝ} {V W Q : ℝ → ℝ}
    (hγ : 0 < γ) (hμ : 0 < μ) (hV₀ : 0 < V₀) (hQ₀ : 0 < Q₀) (hh : 0 ≤ h)
    (hW : 0 < W (u/μ)) (hQ : 0 < Q (u/μ))
    (he₁ : l = δ*V₀ + μ*Q₀) (he₂ : τ*V₀ = μ*(1+h*Q₀))
    (dV : HasDerivAt V (l - V (u/μ) * (δ +
      τ / (1 + h*(W (u/μ)^(p/γ)*Q (u/μ))) * W (u/μ)^(1/γ)*Q (u/μ))) (u/μ))
    (dW : HasDerivAt W (γ * W (u/μ) *
      (τ / (1 + h*(W (u/μ)^(p/γ)*Q (u/μ))) * V (u/μ) - μ*W (u/μ))) (u/μ))
    (dQ : HasDerivAt Q (μ * Q (u/μ) * (W (u/μ) - 1)) (u/μ)) :
    bridgeRates (δ/μ) (Q₀/V₀) (1/(1+h*Q₀)) ((1-p)/γ) (p/γ) u
      (nx μ V₀ V) (ny μ Q₀ ((1-p)/γ) (p/γ) W Q) (nw μ W) (nz μ Q₀ Q) := by
  let s := (1-p)/γ
  let t := p/γ
  let α := 1/(1+h*Q₀)
  let x := nx μ V₀ V
  let y := ny μ Q₀ s t W Q
  let w := nw μ W
  let z := nz μ Q₀ Q
  let P := speed α t (x u) (w u) (z u)
  have hst : s+t = 1/γ := by unfold s t; ring
  have hs : 0 < s+t := hst.symm ▸ one_div_pos.mpr hγ
  have hw : 0 < w u := hW
  have hf : τ / (1 + h*(W (u/μ)^(p/γ)*Q (u/μ))) * V (u/μ) = μ*P :=
    bridge_force hV₀ hQ₀ hh hW hQ he₂
  have hw' : HasDerivAt w (w u * ((P - w u)/(s+t))) u := by
    apply (bridge_scale dW).congr_deriv
    rw [hf, hst]
    unfold w nw
    field_simp
  have hz' : HasDerivAt z (z u * (w u - 1)) u := by
    apply ((bridge_scale dQ).div_const Q₀).congr_deriv
    unfold w z nw nz
    field_simp
  have hy : y u = Q (u/μ)/Q₀ * W (u/μ)^(1/γ) := by
    change z u * w u ^ t * w u ^ s = z u * w u ^ (1/γ)
    rw [mul_assoc, ← rpow_add hw, add_comm t s, hst]
  refine ⟨?_, bridge_aux hw hs hw' hz', hw', hz'⟩
  change HasDerivAt x (δ/μ*(1-x u)+Q₀/V₀*(1-x u*y u/(α+(1-α)*(z u*w u^t)))) u
  apply ((bridge_scale dV).div_const V₀).congr_deriv
  refine (bridge_first hμ hV₀ hQ₀ he₁ hf).trans ?_
  rw [← hy]
  change δ/μ*(1-x u)+Q₀/V₀*(1-P*y u) = _
  unfold P speed
  ring

#print axioms bridge_equilibrium
#print axioms bridge_positive
#print axioms bridge_rates

end
end ReducedModel
