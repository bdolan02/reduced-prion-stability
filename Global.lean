import HighBridge
import HighBounds

/- Lyapunov stability and global attraction for the original forward solutions
when p + γ ≥ 1 or the saturation coefficient vanishes. -/
namespace ReducedModel
open Set
noncomputable section

namespace High
variable {a b β γ p : ℝ}

theorem high_barrier (ha : 0 < a) (hb : 0 < b) (hβ : 0 ≤ β) (hβ' : β < 1)
    (hγ : 0 < γ) (hp : 1 ≤ p) :
    StrictEnergy.Barrier orthant unitState (cost a b β γ p) (change a b β γ p) := by
  refine ⟨⟨one_pos, one_pos, one_pos⟩, cost_cont a b hβ hβ' γ hp,
    change_cont a b hβ hβ' γ hp, ?_, fun _ hv => high_pos ha hb hβ hβ' hγ hp hv,
    ?_, high_trap ha hb hβ hβ' hγ hp⟩
  · simp [unitState, cost, Above.energy, y, r, Above.D, Above.J, Above.L]
  · intro v hv
    have key := Above.high_sign ha hb hβ hp (div_pos hγ (lt_of_lt_of_le one_pos hp))
      (speed_positive hβ hβ' γ p hv) (r_positive γ p hv) hv.2.2 hv.2.1 (power_w hγ hp hv)
    unfold change
    linarith only [key]

/-- On the zero-rate set the auxiliary function has derivative
−(aβ+b)(z−1)². This handles β = 0 and p = 1 as well. -/
theorem high_aux (ha : 0 < a) (hb : 0 < b) (hβ : 0 ≤ β) (hβ' : β < 1)
    (hγ : 0 < γ) (hp : 1 ≤ p) (v : Triple) (hv : v ∈ orthant) (hne : v ≠ unitState)
    (hz : change a b β γ p v = 0) : auxRate a b β γ p v < 0 := by
  have hp' : 0 < p := lt_of_lt_of_le one_pos hp
  unfold change at hz
  obtain ⟨hP,hw⟩ := Above.high_eq_zero ha hb hβ hp (div_pos hγ hp')
    (speed_positive hβ hβ' γ p hv) (r_positive γ p hv) hv.2.2 hv.2.1 (power_w hγ hp hv)
    (by linarith only [hz])
  have hx : v.1 = d β γ p v := (div_eq_one_iff_eq (d_positive hβ hβ' γ p hv).ne').mp hP
  have hyr : y γ v = v.2.2 := by simp [y,hw]
  have hrv : r γ p v = v.2.2 := by simp [r,hw]
  have hnz : v.2.2 ≠ 1 := by
    intro he
    apply hne
    refine Prod.ext ?_ (Prod.ext hw he)
    change v.1 = 1
    rw [hx]
    simp [d,hrv,he,Above.D]
  have hR : Above.rRate p (γ/p) 1 (r γ p v) v.2.2 = 0 := by
    unfold Above.rRate Above.V
    rw [power_w hγ hp hv, hw, mul_one, show 1+(p-1)=p by ring, div_self hp'.ne']
    ring
  have expr : auxRate a b β γ p v = -(a*β+b)*(v.2.2-1)^2 := by
    unfold auxRate
    dsimp only
    rw [hP,hR,hyr,hrv,hx]
    unfold Above.xRate Above.D
    ring
  rw [expr]
  exact mul_neg_of_neg_of_pos (neg_lt_zero.mpr (by positivity))
    (sq_pos_of_ne_zero (sub_ne_zero.mpr hnz))

variable {l δ μ τ h V₀ Q₀ : ℝ} {x : ℝ → Triple}
theorem high_paths (hx : Forward l δ μ τ h γ p x)
    (hγ : 0 < γ) (hμ : 0 < μ) (hv : 0 < V₀) (hq : 0 < Q₀) (hh : 0 ≤ h)
    (hp : 1 ≤ p) (he₁ : l = δ*V₀ + μ*Q₀) (he₂ : τ*V₀ = μ*(1+h*Q₀)) :
    let β := 1-1/(1+h*Q₀)
    let v := scaled μ V₀ Q₀ x
    StrictEnergy.Path orthant (cost (δ/μ) (Q₀/V₀) β γ p)
      (change (δ/μ) (Q₀/V₀) β γ p) v ∧
    StrictEnergy.Path orthant (aux β γ p) (auxRate (δ/μ) (Q₀/V₀) β γ p) v := by
  have hdom : MapsTo (scaled μ V₀ Q₀ x) (Ici 0) orthant := by
    intro t ht
    have H := hx.2 _ (show t/μ ∈ Ici (0 : ℝ) from div_nonneg ht hμ.le)
    exact ⟨div_pos H.1 hv, H.2.1, div_pos H.2.2 hq⟩
  have hc : ContinuousOn x (Ici 0) := fun t ht => (hx.1 t ht).continuousWithinAt
  have hc' : ContinuousOn (fun t : ℝ => x (t/μ)) (Ici 0) :=
    hc.comp (continuousOn_id.div_const μ) (fun _ ht => div_nonneg ht hμ.le)
  have hy : ContinuousOn (scaled μ V₀ Q₀ x) (Ici 0) :=
    (normalize_cont V₀ Q₀).continuousOn.comp hc' (mapsTo_univ _ _)
  have hβ : 0 ≤ 1-1/(1+h*Q₀) := sub_nonneg.mpr
    ((div_le_one (by positivity)).mpr (le_add_of_nonneg_right (mul_nonneg hh hq.le)))
  have hβ' : 1-1/(1+h*Q₀) < 1 := sub_lt_self _ (by positivity)
  refine ⟨⟨fun _ ht => hdom ht, (cost_cont _ _ hβ hβ' γ hp).comp hy hdom, ?_⟩,
    ⟨fun _ ht => hdom ht, (aux_cont _ _ _).comp hy hdom, ?_⟩⟩
  · exact fun _ hu => (high_derivative hx hγ hμ hv hq hh hp he₁ he₂ hu).1
  · exact fun _ hu => (high_derivative hx hγ hμ hv hq hh hp he₁ he₂ hu).2

end High

open High
variable {l δ μ τ h γ p : ℝ}
theorem global_high_power (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 ≤ h) (hγ : 0 < γ) (hr : 1 < l*τ/(δ*μ)) (hp : 1 ≤ p) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  obtain ⟨hv,hq,he₁,he₂⟩ := bridge_equilibrium hl hδ hμ hτ hh hr
  have hβ : 0 ≤ 1-1/(1+h*bridgeQ l δ μ τ h) := sub_nonneg.mpr
    ((div_le_one (by positivity)).mpr (le_add_of_nonneg_right (mul_nonneg hh hq.le)))
  have hβ' : 1-1/(1+h*bridgeQ l δ μ τ h) < 1 := sub_lt_self _ (by positivity)
  have ha := div_pos hδ hμ
  have hb := div_pos hq hv
  have hc := high_barrier ha hb hβ hβ' hγ hp
  refine transfer_by_path hμ hv hq hc
    (fun _ hx => (high_paths hx hγ hμ hv hq hh hp he₁ he₂).1) ?_
  intro x hx
  obtain ⟨h1,h2⟩ := high_paths hx hγ hμ hv hq hh hp he₁ he₂
  exact hc.attracts h1 h2 (aux_cont _ _ _) (auxRate_cont _ _ hβ hβ' _ _)
    (high_aux ha hb hβ hβ' hγ hp)

/-- For R₀ > 1, the equilibrium is Lyapunov stable and attracts all positive
forward solutions when p + γ ≥ 1 or h = 0. No condition on δ/μ is required. -/
theorem global_stability (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 ≤ h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ)) (hc : 1 ≤ p+γ ∨ h = 0) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  rcases hh.eq_or_lt with h0 | hh
  · subst h
    have hf : Forward l δ μ τ 0 γ p = Forward l δ μ τ 0 γ 1 := by
      unfold Forward originalField
      simp
    rw [hf]
    exact global_high_power hl hδ hμ hτ le_rfl hγ hr le_rfl
  rcases lt_or_ge p 1 with hp'|hp'
  · exact global_low_power hl hδ hμ hτ hh hγ hp hr hp' (hc.resolve_right hh.ne')
  · exact global_high_power hl hδ hμ hτ hh.le hγ hr hp'

#print axioms global_high_power
#check global_stability
#print axioms global_stability
end
end ReducedModel
