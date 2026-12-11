import EqualBounds
import EqualSign
import EqualRates

/- Global asymptotic stability in three parameter regimes.
For the equal-rate case the whole argument uses forward solutions, including
the transient before the sum coordinate reaches its limiting value. -/
namespace ReducedModel
open Set
noncomputable section

namespace Equal
variable {b α γ p : ℝ}

theorem certificate (hb : 0 < b) (hα : 0 < α) (hα' : α < 1)
    (hγ : 0 < γ) (hγ' : γ ≤ 1) (hp : 0 ≤ p) (hp' : p < 1) :
    StrictEnergy.Certificate domain unitState (energy b α γ p) (rate b α γ p) := by
  refine ⟨⟨one_pos,one_pos⟩, energy_cont b γ p hα hα', rate_cont b γ p hα hα', ?_, ?_,
    fun _ hv => energy_pos hb hα hα' hγ hp' hv, ?_, trap hb hα hα' hγ hp'⟩
  · simp [unitState,energy,Y,Z,S,y,L,primitive_one]
  · simp [unitState,rate,Y,Z,S,y]
  · intro v hv hn
    apply sign hb hα hα' hγ hγ' hp hp' (y_pos γ hv) hv.2
    by_contra! h
    have he := unpack_state b hγ hv
    rw [h.1, Y, h.2.1, Z, h.2.2] at he
    apply hn
    simpa [unpack,unitState] using he.symm

variable {l μ τ h V₀ Q₀ : ℝ} {x : ℝ → Triple}
theorem path (hx : Forward l μ μ τ h γ p x)
    (hγ : 0 < γ) (hμ : 0 < μ) (hv : 0 < V₀) (hq : 0 < Q₀) (hh : 0 < h)
    (he₁ : l = μ*V₀ + μ*Q₀) (he₂ : τ*V₀ = μ*(1+h*Q₀)) :
    let α := 1/(1+h*Q₀)
    StrictEnergy.Path domain (energy (Q₀/V₀) α γ p) (rate (Q₀/V₀) α γ p)
      (scaled μ V₀ Q₀ x) := by
  have hα : 0 < 1/(1+h*Q₀) := by positivity
  have hα' : 1/(1+h*Q₀) < 1 :=
    (div_lt_one (by positivity)).mpr (lt_add_of_pos_right _ (mul_pos hh hq))
  have hdom : MapsTo (scaled μ V₀ Q₀ x) (Ici 0) domain := by
    intro t ht
    have H := hx.2 _ (show t/μ ∈ Ici (0 : ℝ) from div_nonneg ht hμ.le)
    exact ⟨H.2.1, div_pos H.2.2 hq⟩
  have hc : ContinuousOn x (Ici 0) := fun t ht => (hx.1 t ht).continuousWithinAt
  have hc' : ContinuousOn (fun t : ℝ => x (t/μ)) (Ici 0) :=
    hc.comp (continuousOn_id.div_const μ) (fun _ ht => div_nonneg ht hμ.le)
  have hy : ContinuousOn (scaled μ V₀ Q₀ x) (Ici 0) :=
    (normalize_cont V₀ Q₀).continuousOn.comp hc' (mapsTo_univ _ _)
  refine ⟨fun _ ht => hdom ht, (energy_cont _ _ _ hα hα').comp hy hdom, ?_⟩
  intro u hu
  have ht := div_pos hu hμ
  have H := hx.2 (u/μ) ht.le
  have ext := (hx.1 (u/μ) ht.le).hasDerivAt (Ici_mem_nhds ht)
  have e₁ : HasDerivAt (fun t => (x t).1) (originalField l μ μ τ h γ p (x (u/μ))).1 (u/μ) := by
    simpa using ext.hasFDerivAt.fst.hasDerivAt
  have e₂ : HasDerivAt (fun t => (x t).2.1) (originalField l μ μ τ h γ p (x (u/μ))).2.1 (u/μ) := by
    simpa using ext.hasFDerivAt.snd.fst.hasDerivAt
  have e₃ : HasDerivAt (fun t => (x t).2.2) (originalField l μ μ τ h γ p (x (u/μ))).2.2 (u/μ) := by
    simpa using ext.hasFDerivAt.snd.snd.hasDerivAt
  have hr := bridge_rates (u := u) (V := fun t => (x t).1) (W := fun t => (x t).2.1)
    (Q := fun t => (x t).2.2) (p := p) hγ hμ hv hq hh.le H.2.1 H.2.2 he₁ he₂ e₁ e₂ e₃
  rw [div_self hμ.ne'] at hr
  exact rates (q := scaled μ V₀ Q₀ x) hγ hα hα' (hdom hu.le) hr

end Equal

variable {l δ μ τ h γ p : ℝ}

/-- In the equal-rate case the extra entropy in Z controls the boundary. -/
theorem global_equal_rates (hl : 0 < l) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 < h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(μ*μ)) (hp' : p < 1) (hγ' : γ ≤ 1) :
    Stable (Forward l μ μ τ h γ p) (center l μ μ τ h) ∧
    Attracts (Forward l μ μ τ h γ p) (center l μ μ τ h) := by
  obtain ⟨hv,hq,he₁,he₂⟩ := bridge_equilibrium hl hμ hμ hτ hh.le hr
  have hα : 0 < 1/(1+h*bridgeQ l μ μ τ h) := by positivity
  have hα' : 1/(1+h*bridgeQ l μ μ τ h) < 1 :=
    (div_lt_one (by positivity)).mpr (lt_add_of_pos_right _ (mul_pos hh hq))
  have cert := Equal.certificate (div_pos hq hv) hα hα' hγ hγ' hp hp'
  refine transfer_by_path hμ hv hq cert.barrier
    (fun _ hx => Equal.path hx hγ hμ hv hq hh he₁ he₂) ?_
  exact fun _ hx => cert.attracts (Equal.path hx hγ hμ hv hq hh he₁ he₂)

/-- Stability and global attraction under one additional disjunctive condition.
The unresolved parameters in this formalization have p + γ < 1, h > 0 and δ ≠ μ. -/
theorem stability (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 ≤ h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ)) (hc : 1 ≤ p+γ ∨ h = 0 ∨ δ = μ) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  by_cases hdone : 1 ≤ p+γ ∨ h = 0
  · exact global_stability hl hδ hμ hτ hh hγ hp hr hdone
  have he := (hc.resolve_left (fun h => hdone (Or.inl h))).resolve_left (fun h => hdone (Or.inr h))
  subst δ
  push Not at hdone
  exact global_equal_rates hl hμ hτ (lt_of_le_of_ne hh (Ne.symm hdone.2)) hγ hp hr
    (by linarith only [hdone.1, hγ]) (by linarith only [hdone.1, hp])

#print axioms global_equal_rates
#check stability
#print axioms stability
end
end ReducedModel
