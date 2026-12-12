import SlowGlobal

/- A closed-form choice of the two witnesses. -/
namespace ReducedModel
open Real
noncomputable section
namespace Slower

def lower (b γ : ℝ) := γ*b/(1+b)
def weight (b γ : ℝ) := max γ (√(lower b γ))
def cutoff (b γ : ℝ) := (weight b γ ^ 2 + lower b γ ^ 2) / (weight b γ + lower b γ)^2

lemma facts {b γ : ℝ} (hb : 0 < b) (hg : 0 < γ) (hu : γ ≤ 1) :
    0 < lower b γ ∧ lower b γ < γ ∧ γ ≤ weight b γ ∧ weight b γ ≤ 1 ∧
    lower b γ ≤ weight b γ ^ 2 := by
  have ht : 0 < lower b γ := by unfold lower; positivity
  have ht' : lower b γ < γ := (div_lt_iff₀ (by positivity)).mpr (by linarith only [hg])
  have hs : √(lower b γ) ≤ 1 := Real.sqrt_le_one.mpr (ht'.le.trans hu)
  have he := Real.sq_sqrt ht.le
  exact ⟨ht,ht',le_max_left _ _,max_le hu hs,
    he.ge.trans (pow_le_pow_left₀ (Real.sqrt_nonneg _) (le_max_right _ _) 2)⟩

theorem chosen {a b γ : ℝ} (hb : 0 < b) (hg : 0 < γ) (hu : γ ≤ 1)
    (ha : a < 1) (hc : cutoff b γ ≤ a) :
    Bound a b γ (weight b γ) ((weight b γ-lower b γ)^2/lower b γ) := by
  obtain ⟨ht,htg,hgm,hm,htm⟩ := facts hb hg hu
  have hmt := htg.trans_le hgm
  have ht₁ := htg.trans_le hu
  have hmp := hg.trans_le hgm
  refine ⟨ha,hgm,hm,div_pos (sq_pos_of_pos (sub_pos.mpr hmt)) ht,?_,?_,?_⟩
  · change (weight b γ - lower b γ)^2 ≤ _ * lower b γ
    rw [div_mul_cancel₀ _ ht.ne']
  · rw [le_div_iff₀ ht]
    linarith only [mul_nonneg (sub_nonneg.mpr ht₁.le) (sub_nonneg.mpr htm)]
  · have he := (div_le_iff₀ (sq_pos_of_pos (add_pos hmp ht))).mp hc
    rw [div_mul_eq_mul_div,div_le_iff₀ ht]
    linarith only [he]

lemma cutoff_lt_one {b γ : ℝ} (hb : 0 < b) (hg : 0 < γ) :
    cutoff b γ < 1 := by
  have ht : 0 < lower b γ := by unfold lower; positivity
  have hm : 0 < weight b γ := hg.trans_le (le_max_left _ _)
  apply (div_lt_iff₀ (sq_pos_of_pos (add_pos hm ht))).mpr
  linarith only [mul_pos ht hm]

#print axioms chosen
#print axioms cutoff_lt_one
end Slower

/-- A single explicit rate threshold for all exponents and all saturation strengths.
The ratio b is evaluated at the endemic equilibrium. -/
theorem stability_threshold {l δ μ τ h γ p : ℝ}
    (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 ≤ h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ)) (hc : 1 ≤ p+γ ∨ h = 0 ∨
      Slower.cutoff (bridgeQ l δ μ τ h / bridgeV l δ μ τ h) γ ≤ δ/μ) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  apply stability_signed hl hδ hμ hτ hh hγ hp hr
  by_cases hd : 1 ≤ p+γ ∨ h = 0 ∨ μ ≤ δ
  · tauto
  have he : γ ≤ 1 := by
    have hp' : ¬1 ≤ p+γ := fun e => hd (Or.inl e)
    linarith only [hp,hp']
  have ha : δ/μ < 1 := (div_lt_one hμ).mpr (lt_of_not_ge (fun e => hd (Or.inr (Or.inr e))))
  obtain ⟨hv,hq,_⟩ := bridge_equilibrium hl hδ hμ hτ hh hr
  have ht : Slower.cutoff (bridgeQ l δ μ τ h / bridgeV l δ μ τ h) γ ≤ δ/μ := by tauto
  exact Or.inr (Or.inr (Or.inr (Or.inr ⟨_,_,Slower.chosen (div_pos hq hv) hγ he ha ht⟩)))

#check stability_threshold
#print axioms stability_threshold
end
end ReducedModel
