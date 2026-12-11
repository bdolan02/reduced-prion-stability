import Stability
import BandPower
import BandBudget

/- A strict energy for an interval of unequal rates on either side of δ = μ.
Only forward solutions are used. No bound on a complete trajectory is assumed. -/
namespace ReducedModel
open Set
noncomputable section
namespace Band
open Equal

def coeff (b α γ : ℝ) :=
  let M := 2 + 2/b
  min (b/4*(γ/M^2)) ((1-α)*(γ^2/(4*M^2)))

def condition (a b α γ : ℝ) : Prop :=
  |a-1| ≤ 1/8 ∧ 8*b*(a-1)^2 ≤ α * coeff b α γ

variable {a b α γ p : ℝ}

lemma positive (hb : 0 < b) (hα' : α < 1) (hγ : 0 < γ) : 0 < coeff b α γ := by
  have := sub_pos.mpr hα'
  unfold coeff
  exact lt_min (by positivity) (by positivity)

lemma includes_equal (hb : 0 < b) (hα : 0 < α) (hα' : α < 1) (hγ : 0 < γ) :
    condition 1 b α γ := by
  have hc := positive hb hα' hγ
  unfold condition
  norm_num
  positivity

theorem rate_neg (hb : 0 < b) (hα : 0 < α) (hα' : α < 1) (hγ : 0 < γ)
    (hp : 0 ≤ p) (hexp : γ ≤ 1-p) (hband : condition a b α γ)
    (v : Triple) (hv : v ∈ positiveDomain) (hn : v ≠ unitState) :
    rate_general a b α γ p v < 0 := by
  have hγ' : γ ≤ 1 := by linarith only [hp,hexp]
  have hp' : p < 1 := by linarith only [hγ,hexp]
  have hy := y_pos γ hv.2
  have hz := hv.2.2
  have hne : S b γ v ≠ 0 ∨ Equal.y γ v ≠ 1 ∨ v.2.2 ≠ 1 := by
    by_contra! h
    have he := unpack_state b hγ hv.2
    rw [h.1, Y, h.2.1, Z, h.2.2] at he
    apply hn
    simpa [unpack,unitState] using he.symm
  obtain ⟨hA,hB,hs,hmargin⟩ := Equal.margin hb hα hα' hγ hγ' hp hp' hy hz hne
  have hx : b*(Equal.y γ v - 1) ≤ S b γ v + 1 := by
    unfold S
    linarith only [hv.1]
  let M := 2+2/b
  have hM : 2 ≤ M := le_add_of_nonneg_right (by positivity)
  have h := budget (M := M) hb hα (positive hb hα' hγ) rfl hx hband.1 hband.2 hA hB hs
  have hfinal : (a-1)*S b γ v*(b*(Equal.y γ v-1)-S b γ v)/(b*α) <
      -Equal.rate b α γ p v := by
    refine lt_of_lt_of_le (h ?_) (le_neg.mpr hmargin)
    intro hym
    rcases coercive hα hα' hγ hγ' hp hexp hy hz hM hym with h₁|h₂
    · apply le_add_of_le_of_nonneg _ hB
      apply le_trans (mul_le_mul_of_nonneg_right (show coeff b α γ ≤ b/4*(γ/M^2)
        from min_le_left _ _) (sq_nonneg _))
      rw [mul_assoc]
      exact mul_le_mul_of_nonneg_left h₁ (by positivity)
    · apply le_add_of_nonneg_of_le hA
      apply le_trans (mul_le_mul_of_nonneg_right
        (show coeff b α γ ≤ (1-α)*(γ^2/(4*M^2)) from min_le_right _ _) (sq_nonneg _))
      rw [mul_assoc]
      exact mul_le_mul_of_nonneg_left h₂ (sub_nonneg.mpr hα'.le)
  unfold rate_general
  linarith only [hfinal]

theorem certificate (hb : 0 < b) (hα : 0 < α) (hα' : α < 1) (hγ : 0 < γ)
    (hp : 0 ≤ p) (hexp : γ ≤ 1-p) (hband : condition a b α γ) :
    StrictEnergy.Certificate positiveDomain unitState
      (Equal.energy b α γ p) (rate_general a b α γ p) := by
  have hp' : p < 1 := by linarith only [hγ,hexp]
  have hi : positiveDomain ⊆ domain := fun _ hv => hv.2
  refine ⟨⟨zero_le_one,one_pos,one_pos⟩, (energy_cont b γ p hα hα').mono hi,
    (general_cont a b γ p hα hα').mono hi, ?_, ?_,
    fun _ hv => energy_pos hb hα hα' hγ hp' hv.2, rate_neg hb hα hα' hγ hp hexp hband, ?_⟩
  · simp [unitState,Equal.energy,Y,Z,S,Equal.y,L,primitive_one]
  · simp [unitState,rate_general,Equal.rate,Y,Z,S,Equal.y]
  · intro C
    obtain ⟨K,hK,hsub,htrap⟩ := trap hb hα hα' hγ hp' C
    refine ⟨K ∩ {v | 0 ≤ v.1}, hK.inter_right (isClosed_le continuous_const continuous_fst),
      fun _ hv => ⟨hv.2,hsub hv.1⟩, ?_⟩
    exact fun v hv hc => ⟨htrap v hv.2 hc,hv.1⟩

end Band

variable {l δ μ τ h γ p : ℝ}

def inBand (l δ μ τ h γ : ℝ) : Prop :=
  Band.condition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
    (1/(1+h*bridgeQ l δ μ τ h)) γ

/-- Includes all exponents at every fixed rate ratio satisfying the explicit band
condition for the given normalized b, α and γ. -/
theorem stability_band (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 ≤ h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ)) (hc : 1 ≤ p+γ ∨ h = 0 ∨ inBand l δ μ τ h γ) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  by_cases hdone : 1 ≤ p+γ ∨ h = 0
  · exact global_stability hl hδ hμ hτ hh hγ hp hr hdone
  have he := (hc.resolve_left (fun h => hdone (Or.inl h))).resolve_left (fun h => hdone (Or.inr h))
  push Not at hdone
  have hh' := lt_of_le_of_ne hh (Ne.symm hdone.2)
  obtain ⟨hv,hq,he₁,he₂⟩ := bridge_equilibrium hl hδ hμ hτ hh hr
  have hα : 0 < 1/(1+h*bridgeQ l δ μ τ h) := by positivity
  have hα' : 1/(1+h*bridgeQ l δ μ τ h) < 1 :=
    (div_lt_one (by positivity)).mpr (lt_add_of_pos_right _ (mul_pos hh' hq))
  have cert := Band.certificate (div_pos hq hv) hα hα' hγ hp (by linarith only [hdone.1]) he
  refine transfer_by_path hμ hv hq cert.barrier
    (fun _ hx => Equal.path_general hx hγ hμ hv hq hh' he₁ he₂) ?_
  exact fun _ hx => cert.attracts (Equal.path_general hx hγ hμ hv hq hh' he₁ he₂)

#print axioms Band.includes_equal
#print axioms Band.rate_neg
#check stability_band
#print axioms stability_band
end
end ReducedModel
