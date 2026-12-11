import EqualDefs

/- Continuity and derivative of the energy for both equal and unequal rates.
The sum deviation S evolves by S' = -S + (a-1)(b(y-1)-S). -/
namespace ReducedModel.Equal
open Real Set
noncomputable section
variable {α γ p b : ℝ} {v : Triple}

lemma y_at (γ : ℝ) (hv : v ∈ domain) : ContinuousAt (y γ) v :=
  continuousAt_snd.snd.mul (continuousAt_snd.fst.rpow_const (Or.inl hv.1.ne'))

lemma y_pos (γ : ℝ) (hv : v ∈ domain) : 0 < y γ v :=
  mul_pos hv.2 (rpow_pos_of_pos hv.1 _)

lemma S_at (b γ : ℝ) (hv : v ∈ domain) : ContinuousAt (S b γ) v :=
  (continuousAt_fst.sub_const 1).add (((y_at γ hv).sub_const 1).const_mul b)

lemma Y_at (γ : ℝ) (hv : v ∈ domain) : ContinuousAt (Y γ) v :=
  (y_at γ hv).rpow_const (Or.inl (y_pos γ hv).ne')

lemma Z_at (γ : ℝ) (hv : v ∈ domain) : ContinuousAt (Z γ) v :=
  continuousAt_snd.snd.rpow_const (Or.inl hv.2.ne')

lemma energy_cont (b γ p : ℝ) (hα : 0 < α) (hα' : α < 1) :
    ContinuousOn (energy b α γ p) domain := by
  intro v hv
  have hY : 0 < Y γ v := rpow_pos_of_pos (y_pos γ hv) _
  have hZ : 0 < Z γ v := rpow_pos_of_pos hv.2 _
  have cl : ∀ {t : ℝ}, 0 < t → ContinuousAt L t :=
    fun {_} ht => (continuousAt_id.sub_const 1).sub (continuousAt_log ht.ne')
  have cY := (cl hY).comp (Y_at γ hv)
  have cZ := (cl hZ).comp (Z_at γ hv)
  have cS := (S_at b γ hv).pow 2
  have cI := (primitive_deriv (s := (1-p)/γ) hα hα' hZ).continuousAt.comp (Z_at γ hv)
  exact ((((cY.div_const γ).add (cS.div_const (2*b*α))).add
    (cI.const_mul ((1-α)/γ))).add (cZ.const_mul (b/(4*γ)))).continuousWithinAt

lemma rate_cont (b γ p : ℝ) (hα : 0 < α) (hα' : α < 1) :
    ContinuousOn (rate b α γ p) domain := by
  intro v hv
  have hZ : 0 < Z γ v := rpow_pos_of_pos hv.2 _
  have cr₁ : ContinuousAt (fun t : Triple => t.2.2 ^ (1-p)) v :=
    continuousAt_snd.snd.rpow_const (Or.inl hv.2.ne')
  have cr := ((y_at γ hv).rpow_const (p := p) (Or.inl (y_pos γ hv).ne')).mul cr₁
  have hD := add_pos hα (mul_pos (sub_pos.mpr hα')
    (mul_pos (rpow_pos_of_pos (y_pos γ hv) p) (rpow_pos_of_pos hv.2 (1-p))))
  have cP := (((S_at b γ hv).sub (((y_at γ hv).sub_const 1).const_mul b)).sub
    ((cr.sub_const 1).const_mul (1-α))).div ((cr.const_mul (1-α)).const_add α) hD.ne'
  have cR := (cr₁.sub_const 1).div ((cr₁.const_mul (1-α)).const_add α)
    (kernel_den_pos hα hα' (1-p) hv.2).ne'
  have cY := Y_at γ hv
  have cZ := Z_at γ hv
  have first := ((cY.sub_const 1).mul cP).sub (((S_at b γ hv).pow 2).div_const (b*α))
  apply ContinuousAt.continuousWithinAt
  exact ((first.add ((cR.const_mul (1-α)).mul (cY.sub cZ))).add
    ((((cZ.sub_const 1).div cZ hZ.ne').mul (cY.sub cZ)).const_mul (b/4)))

lemma eq_coord (γ p : ℝ) (hv : v ∈ domain) :
    coord ((1-p)/γ) (p/γ) v = y γ v := by
  unfold coord y
  rw [mul_assoc, ← rpow_add hv.1, show p/γ+(1-p)/γ=1/γ by ring]

lemma eq_y (hγ : 0 < γ) (hv : v ∈ domain) : Y γ v = Z γ v * v.2.1 := by
  unfold Y Z y
  rw [mul_rpow hv.2.le (rpow_pos_of_pos hv.1 _).le, ← rpow_mul hv.1.le,
    one_div, inv_mul_cancel₀ hγ.ne', rpow_one]

lemma eq_r (γ p : ℝ) (hv : v ∈ domain) :
    y γ v ^ p * v.2.2 ^ (1-p) = v.2.2 * v.2.1 ^ (p/γ) := by
  unfold y
  rw [mul_rpow hv.2.le (rpow_pos_of_pos hv.1 _).le, ← rpow_mul hv.1.le,
    show 1/γ*p=p/γ by ring, mul_right_comm, ← rpow_add hv.2,
    show p+(1-p)=1 by ring, rpow_one]

def rate_general (a b α γ p : ℝ) (v : Triple) :=
  rate b α γ p v + (a-1)*S b γ v*(b*(y γ v-1)-S b γ v)/(b*α)

def positiveDomain : Set Triple := {v | 0 ≤ v.1 ∧ v ∈ domain}

variable {a : ℝ}

lemma general_cont (a b γ p : ℝ) (hα : 0 < α) (hα' : α < 1) :
    ContinuousOn (rate_general a b α γ p) domain := by
  intro v hv
  have cS := S_at b γ hv
  have cY := y_at γ hv
  have corr := ((cS.const_mul (a-1)).mul (((cY.sub_const 1).const_mul b).sub cS)).div_const (b*α)
  exact (rate_cont b γ p hα hα' v hv).add corr.continuousWithinAt

lemma rates_general {u : ℝ} {q : ℝ → Triple}
    (hγ : 0 < γ) (hα : 0 < α) (hα' : α < 1) (hv : q u ∈ domain)
    (hr : bridgeRates a b α ((1-p)/γ) (p/γ) u
      (fun t => (q t).1) (fun t => coord ((1-p)/γ) (p/γ) (q t))
      (fun t => (q t).2.1) (fun t => (q t).2.2)) :
    HasDerivAt (fun t => energy b α γ p (q t)) (rate_general a b α γ p (q u)) u := by
  let P := speed α (p/γ) (q u).1 (q u).2.1 (q u).2.2
  have hz : 0 < (q u).2.2 := hv.2
  have hy := y_pos γ hv
  have hY : 0 < Y γ (q u) := rpow_pos_of_pos hy _
  have hZ : 0 < Z γ (q u) := rpow_pos_of_pos hz _
  have hD := add_pos hα (mul_pos (sub_pos.mpr hα')
    (mul_pos hz (rpow_pos_of_pos hv.1 (p/γ))))
  obtain ⟨dx,_,dw,dz⟩ := hr
  have dw' : HasDerivAt (fun t => (q t).2.1) (γ*(q u).2.1*(P-(q u).2.1)) u := by
    apply dw.congr_deriv
    change (q u).2.1 * ((P-(q u).2.1)/((1-p)/γ+p/γ)) = _
    rw [show (1-p)/γ+p/γ=1/γ by ring, one_div, div_inv_eq_mul]
    ring
  have dy : HasDerivAt (fun t => y γ (q t)) (y γ (q u) * (P-1)) u := by
    apply (High.power_rate (1/γ) hv.1 dw' dz).congr_deriv
    change y γ (q u) * (((q u).2.1-1)+1/γ*γ*(P-(q u).2.1)) = _
    rw [div_mul_cancel₀ _ hγ.ne']
    ring
  have dS : HasDerivAt (fun t => S b γ (q t))
      (-S b γ (q u) + (a-1)*(b*(y γ (q u)-1)-S b γ (q u))) u := by
    apply ((dx.sub_const 1).add ((dy.sub_const 1).const_mul b)).congr_deriv
    change a*(1-(q u).1)+b*(1-(q u).1*coord ((1-p)/γ) (p/γ) (q u) /
      (α+(1-α)*((q u).2.2*(q u).2.1^(p/γ)))) + b*(y γ (q u)*(P-1)) = _
    rw [eq_coord γ p hv]
    unfold S P speed
    ring
  have dY : HasDerivAt (fun t => Y γ (q t)) (γ*Y γ (q u)*(P-1)) u := by
    apply (dy.rpow_const (p := γ) (Or.inl hy.ne')).congr_deriv
    rw [rpow_sub_one hy.ne']
    unfold Y
    field_simp
  have dZ : HasDerivAt (fun t => Z γ (q t)) (γ*(Y γ (q u)-Z γ (q u))) u := by
    apply (dz.rpow_const (p := γ) (Or.inl hz.ne')).congr_deriv
    rw [rpow_sub_one hz.ne', eq_y hγ hv]
    unfold Z
    field_simp
  have d₁ : HasDerivAt (fun t => L (Y γ (q t))/γ)
      ((Y γ (q u)-1)*(P-1)) u := by
    apply ((Above.derivL (u := fun t => Y γ (q t)) (t := u) hY dY).div_const γ).congr_deriv
    field_simp
  have d₂ : HasDerivAt (fun t => S b γ (q t)^2/(2*b*α))
      (-(S b γ (q u))^2/(b*α) +
        (a-1)*S b γ (q u)*(b*(y γ (q u)-1)-S b γ (q u))/(b*α)) u := by
    apply ((dS.pow 2).div_const (2*b*α)).congr_deriv
    norm_num
    ring
  have d₃ : HasDerivAt (fun t => (1-α)/γ * primitive α ((1-p)/γ) (Z γ (q t)))
      ((1-α)*(((q u).2.2^(1-p)-1)/(α+(1-α)*(q u).2.2^(1-p)))*(Y γ (q u)-Z γ (q u))) u := by
    apply (((primitive_deriv (s := (1-p)/γ) hα hα' hZ).comp u dZ).const_mul
      ((1-α)/γ)).congr_deriv
    have he : Z γ (q u) ^ ((1-p)/γ) = (q u).2.2^(1-p) := by
      unfold Z
      rw [← rpow_mul hz.le, mul_div_cancel₀ _ hγ.ne']
    unfold kernel
    rw [he]
    ring_nf
    field_simp
  have d₄ : HasDerivAt (fun t => b/(4*γ)*L (Z γ (q t)))
      (b/4*((Z γ (q u)-1)/Z γ (q u)*(Y γ (q u)-Z γ (q u)))) u := by
    apply ((Above.derivL (u := fun t => Z γ (q t)) (t := u) hZ dZ).const_mul (b/(4*γ))).congr_deriv
    field_simp
  have he : (S b γ (q u)-b*(y γ (q u)-1)-(1-α)*(y γ (q u)^p*(q u).2.2^(1-p)-1)) /
      (α+(1-α)*(y γ (q u)^p*(q u).2.2^(1-p))) = P-1 := by
    rw [eq_r γ p hv]
    unfold S P speed
    symm
    apply (eq_div_iff hD.ne').mpr
    rw [sub_mul, div_mul_cancel₀ _ hD.ne']
    ring
  apply (((d₁.add d₂).add d₃).add d₄).congr_deriv
  unfold rate_general rate
  dsimp only
  rw [he]
  ring

variable {l δ μ τ h V₀ Q₀ : ℝ} {x : ℝ → Triple}
theorem path_general (hx : Forward l δ μ τ h γ p x)
    (hγ : 0 < γ) (hμ : 0 < μ) (hv : 0 < V₀) (hq : 0 < Q₀) (hh : 0 < h)
    (he₁ : l = δ*V₀ + μ*Q₀) (he₂ : τ*V₀ = μ*(1+h*Q₀)) :
    let α := 1/(1+h*Q₀)
    StrictEnergy.Path positiveDomain (energy (Q₀/V₀) α γ p) (rate_general (δ/μ) (Q₀/V₀) α γ p)
      (scaled μ V₀ Q₀ x) := by
  have hα : 0 < 1/(1+h*Q₀) := by positivity
  have hα' : 1/(1+h*Q₀) < 1 :=
    (div_lt_one (by positivity)).mpr (lt_add_of_pos_right _ (mul_pos hh hq))
  have hdom : MapsTo (scaled μ V₀ Q₀ x) (Ici 0) positiveDomain := by
    intro t ht
    have H := hx.2 _ (show t/μ ∈ Ici (0 : ℝ) from div_nonneg ht hμ.le)
    exact ⟨(div_pos H.1 hv).le, H.2.1, div_pos H.2.2 hq⟩
  have hc : ContinuousOn x (Ici 0) := fun t ht => (hx.1 t ht).continuousWithinAt
  have hc' : ContinuousOn (fun t : ℝ => x (t/μ)) (Ici 0) :=
    hc.comp (continuousOn_id.div_const μ) (fun _ ht => div_nonneg ht hμ.le)
  have hy : ContinuousOn (scaled μ V₀ Q₀ x) (Ici 0) :=
    (normalize_cont V₀ Q₀).continuousOn.comp hc' (mapsTo_univ _ _)
  have hmem : MapsTo (scaled μ V₀ Q₀ x) (Ici 0) domain := fun _ ht => (hdom ht).2
  refine ⟨fun _ ht => hdom ht, (energy_cont _ _ _ hα hα').comp hy hmem, ?_⟩
  intro u hu
  have ht := div_pos hu hμ
  have H := hx.2 (u/μ) ht.le
  have ext := (hx.1 (u/μ) ht.le).hasDerivAt (Ici_mem_nhds ht)
  have e₁ : HasDerivAt (fun t => (x t).1) (originalField l δ μ τ h γ p (x (u/μ))).1 (u/μ) := by
    simpa using ext.hasFDerivAt.fst.hasDerivAt
  have e₂ : HasDerivAt (fun t => (x t).2.1) (originalField l δ μ τ h γ p (x (u/μ))).2.1 (u/μ) := by
    simpa using ext.hasFDerivAt.snd.fst.hasDerivAt
  have e₃ : HasDerivAt (fun t => (x t).2.2) (originalField l δ μ τ h γ p (x (u/μ))).2.2 (u/μ) := by
    simpa using ext.hasFDerivAt.snd.snd.hasDerivAt
  have hr := bridge_rates (u := u) (V := fun t => (x t).1) (W := fun t => (x t).2.1)
    (Q := fun t => (x t).2.2) (p := p) hγ hμ hv hq hh.le H.2.1 H.2.2 he₁ he₂ e₁ e₂ e₃
  exact rates_general (q := scaled μ V₀ Q₀ x) hγ hα hα' (hmem hu.le) hr

#print axioms general_cont
#print axioms rates_general
#print axioms path_general
end
end ReducedModel.Equal
