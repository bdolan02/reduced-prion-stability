import FilterState

/- Positive normalized forward curves in coordinates (x,w,z).
The functions y and z have log derivatives P-1 and y^γ/z^γ-1. -/
namespace ReducedModel.Recip
open Real Set
noncomputable section

def speed (β γ p : ℝ) (v : Triple) := v.1 / D β p (Equal.y γ v) v.2.2

structure Orbit (a b β γ p : ℝ) (q : ℝ → Triple) : Prop where
  cont : ContinuousOn q (Ici 0)
  pos : ∀ t ≥ 0, q t ∈ orthant
  dx : ∀ t > 0, HasDerivAt (fun u => (q u).1)
    (a*(1-(q t).1)+b*(1-Equal.y γ (q t)*speed β γ p (q t))) t
  dy : ∀ t > 0, HasDerivAt (fun u => Equal.y γ (q u))
    (Equal.y γ (q t)*(speed β γ p (q t)-1)) t
  dz : ∀ t > 0, HasDerivAt (fun u => (q u).2.2)
    ((q t).2.2*(Equal.Y γ (q t)/Equal.Z γ (q t)-1)) t

variable {a b β γ p t : ℝ} {q : ℝ → Triple}

lemma Orbit.shift (o : Orbit a b β γ p q) {T : ℝ} (hT : 0 ≤ T) :
    Orbit a b β γ p (fun t => q (T+t)) := by
  refine ⟨o.cont.comp (continuousOn_const.add continuousOn_id)
    (fun _ ht => add_nonneg hT ht), fun _ ht => o.pos _ (add_nonneg hT ht), ?_, ?_, ?_⟩
  · intro u hu
    simpa only [mul_one, Function.comp_def] using
      (o.dx _ (add_pos_of_nonneg_of_pos hT hu)).comp u ((hasDerivAt_id' u).const_add T)
  · intro u hu
    simpa only [mul_one, Function.comp_def] using
      (o.dy _ (add_pos_of_nonneg_of_pos hT hu)).comp u ((hasDerivAt_id' u).const_add T)
  · intro u hu
    simpa only [mul_one, Function.comp_def] using
      (o.dz _ (add_pos_of_nonneg_of_pos hT hu)).comp u ((hasDerivAt_id' u).const_add T)

lemma Orbit.df (o : Orbit a b β γ p q) (ha : 1 < a) (hb : 0 < b) (ht : 0 < t) :
    HasDerivAt (fun u => filt a b γ (q u))
      (a*(Equal.y γ (q t)-filt a b γ (q t))) t := by
  have ha' := one_pos.trans ha
  have ha₁ := sub_pos.mpr ha
  apply (((((o.dx t ht).sub_const 1).add (((o.dy t ht).sub_const 1).const_mul b)).div_const
    ((a-1)*(b/a))).const_add 1).congr_deriv
  unfold filt Equal.S
  field_simp
  ring

lemma Orbit.dZ (o : Orbit a b β γ p q) (ht : 0 < t) :
    HasDerivAt (fun u => Equal.Z γ (q u)) (γ*(Equal.Y γ (q t)-Equal.Z γ (q t))) t := by
  have hz := (o.pos t ht.le).2.2
  have hZ := rpow_pos_of_pos hz γ
  apply ((o.dz t ht).rpow_const (p := γ) (Or.inl hz.ne')).congr_deriv
  rw [rpow_sub_one hz.ne']
  unfold Equal.Z
  field_simp

lemma from_rates (hγ : 0 < γ) (hv : q t ∈ orthant)
    (hr : bridgeRates a b (1-β) ((1-p)/γ) (p/γ) t
      (fun u => (q u).1) (fun u => coord ((1-p)/γ) (p/γ) (q u))
      (fun u => (q u).2.1) (fun u => (q u).2.2)) :
    HasDerivAt (fun u => (q u).1)
      (a*(1-(q t).1)+b*(1-Equal.y γ (q t)*speed β γ p (q t))) t ∧
    HasDerivAt (fun u => Equal.y γ (q u)) (Equal.y γ (q t)*(speed β γ p (q t)-1)) t ∧
    HasDerivAt (fun u => (q u).2.2) ((q t).2.2*(Equal.Y γ (q t)/Equal.Z γ (q t)-1)) t := by
  let P := speed β γ p (q t)
  have he := Equal.eq_coord (v := q t) γ p hv.2
  have hD : 1-β+(1-(1-β))*((q t).2.2*(q t).2.1^(p/γ)) =
      D β p (Equal.y γ (q t)) (q t).2.2 := by
    unfold D r
    rw [Equal.eq_r (v := q t) γ p hv.2, sub_sub_cancel]
  have hs : ReducedModel.speed (1-β) (p/γ) (q t).1 (q t).2.1 (q t).2.2 = P := by
    unfold ReducedModel.speed P speed
    rw [hD]
  obtain ⟨dx,_,dw,dz⟩ := hr
  have dw' : HasDerivAt (fun u => (q u).2.1) (γ*(q t).2.1*(P-(q t).2.1)) t := by
    apply dw.congr_deriv
    rw [hs, show (1-p)/γ+p/γ=1/γ by ring, one_div, div_inv_eq_mul]
    ring
  refine ⟨?_,?_,?_⟩
  · apply dx.congr_deriv
    dsimp only
    rw [he, hD]
    unfold speed
    ring
  · apply (High.power_rate (1/γ) hv.2.1 dw' dz).congr_deriv
    rw [div_mul_cancel₀ _ hγ.ne']
    unfold Equal.y P
    ring
  · apply dz.congr_deriv
    have hZ : 0 < Equal.Z γ (q t) := rpow_pos_of_pos hv.2.2 _
    rw [Equal.eq_y (v := q t) hγ hv.2, mul_div_cancel_left₀ _ hZ.ne']

variable {l δ μ τ h V₀ Q₀ : ℝ} {x : ℝ → Triple}

theorem scaled_orbit (hx : Forward l δ μ τ h γ p x)
    (hγ : 0 < γ) (hμ : 0 < μ) (hv : 0 < V₀) (hq : 0 < Q₀) (hh : 0 ≤ h)
    (he₁ : l = δ*V₀ + μ*Q₀) (he₂ : τ*V₀ = μ*(1+h*Q₀)) :
    Orbit (δ/μ) (Q₀/V₀) (1-1/(1+h*Q₀)) γ p (scaled μ V₀ Q₀ x) := by
  have hdom : MapsTo (scaled μ V₀ Q₀ x) (Ici 0) orthant := by
    intro t ht
    have H := hx.2 _ (show t/μ ∈ Ici (0 : ℝ) from div_nonneg ht hμ.le)
    exact ⟨div_pos H.1 hv, H.2.1, div_pos H.2.2 hq⟩
  have hc : ContinuousOn x (Ici 0) := fun t ht => (hx.1 t ht).continuousWithinAt
  have hc' : ContinuousOn (fun t : ℝ => x (t/μ)) (Ici 0) :=
    hc.comp (continuousOn_id.div_const μ) (fun _ ht => div_nonneg ht hμ.le)
  have hy : ContinuousOn (scaled μ V₀ Q₀ x) (Ici 0) :=
    (normalize_cont V₀ Q₀).continuousOn.comp hc' (mapsTo_univ _ _)
  have rates : ∀ u > 0, bridgeRates (δ/μ) (Q₀/V₀) (1-(1-1/(1+h*Q₀)))
      ((1-p)/γ) (p/γ) u (fun t => (scaled μ V₀ Q₀ x t).1)
      (fun t => coord ((1-p)/γ) (p/γ) (scaled μ V₀ Q₀ x t))
      (fun t => (scaled μ V₀ Q₀ x t).2.1) (fun t => (scaled μ V₀ Q₀ x t).2.2) := by
    intro u hu
    rw [sub_sub_cancel]
    have ht := div_pos hu hμ
    have H := hx.2 (u/μ) ht.le
    have ext := (hx.1 (u/μ) ht.le).hasDerivAt (Ici_mem_nhds ht)
    have e₁ : HasDerivAt (fun t => (x t).1) (originalField l δ μ τ h γ p (x (u/μ))).1 (u/μ) := by
      simpa using ext.hasFDerivAt.fst.hasDerivAt
    have e₂ : HasDerivAt (fun t => (x t).2.1) (originalField l δ μ τ h γ p (x (u/μ))).2.1 (u/μ) := by
      simpa using ext.hasFDerivAt.snd.fst.hasDerivAt
    have e₃ : HasDerivAt (fun t => (x t).2.2) (originalField l δ μ τ h γ p (x (u/μ))).2.2 (u/μ) := by
      simpa using ext.hasFDerivAt.snd.snd.hasDerivAt
    exact bridge_rates (u := u) (V := fun t => (x t).1) (W := fun t => (x t).2.1)
      (Q := fun t => (x t).2.2) (p := p) hγ hμ hv hq hh H.2.1 H.2.2 he₁ he₂ e₁ e₂ e₃
  have H := fun u hu => from_rates (β := 1-1/(1+h*Q₀)) (q := scaled μ V₀ Q₀ x)
    hγ (hdom (show u ∈ Ici (0:ℝ) from le_of_lt hu)) (rates u hu)
  exact ⟨hy,fun _ ht => hdom ht, fun u hu => (H u hu).1, fun u hu => (H u hu).2.1,
    fun u hu => (H u hu).2.2⟩

#print axioms Orbit.df
#print axioms Orbit.dZ
#print axioms scaled_orbit
end
end ReducedModel.Recip
