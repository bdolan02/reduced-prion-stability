import QuarterCompact

/- The quarter-power criterion combined with the previous sufficient conditions. -/
namespace ReducedModel
open Real Set Filter Topology
noncomputable section

namespace Quarter.Hyp
open Recip
variable {a b β γ p : ℝ}
variable (w : Hyp a b β γ p)
include w

lemma start_mem : start a b β γ p (1/2) (2+b) ∈ 𝓝 unitState := by
  have he : unitState ∈ Equal.domain := ⟨one_pos,one_pos⟩
  have h₁ : ContinuousAt (fun v : Triple => v.1) unitState := continuousAt_fst
  have h₂ : ContinuousAt (fun v : Triple => v.2.1) unitState := continuousAt_snd.fst
  have h₃ : ContinuousAt (fun v : Triple => v.2.2) unitState := continuousAt_snd.snd
  have h₀ : {v : Triple | 0 ≤ v.1} ∈ 𝓝 unitState := by
    exact h₁.preimage_mem_nhds (Ici_mem_nhds (show 0 < unitState.1 from one_pos))
  have hr : Slower.region ∈ 𝓝 unitState := inter_mem h₀
    (inter_mem (h₂.eventually (lt_mem_nhds one_pos)) (h₃.eventually (lt_mem_nhds one_pos)))
  have cV := (w.value_cont _ (mem_of_mem_nhds hr)).continuousAt hr
  have cN := h₁.add ((Equal.y_at γ he).const_mul b)
  have cZ := Equal.Z_at γ he
  have hv : value a b β γ p unitState < 2+b := by rw [value_zero]; linarith only [w.hb]
  have hn : unitState.1+b*Equal.y γ unitState < 2+b := by norm_num [Equal.y,unitState]
  have hz : 1/2 < Equal.Z γ unitState := by norm_num [Equal.Z,unitState]
  have hz' : Equal.Z γ unitState < 2+b := by
    simp only [Equal.Z,unitState,one_rpow]
    linarith only [w.hb]
  exact inter_mem (cV.eventually (gt_mem_nhds hv)) (inter_mem (cN.eventually (gt_mem_nhds hn))
    (inter_mem (cZ.eventually (lt_mem_nhds hz)) (cZ.eventually (gt_mem_nhds hz'))))

theorem stable : Stable (Orbit a b β γ p) unitState := by
  intro ε hε
  obtain ⟨K,hK,ht⟩ := w.trapped (l := 1/2) (u := 2+b) (by norm_num)
  obtain ⟨d,hd,hst⟩ := hK.stable ε hε
  obtain ⟨r,hr,hs⟩ := Metric.mem_nhds_iff.mp w.start_mem
  refine ⟨min d r,lt_min hd hr,?_⟩
  intro q o hi t ht'
  exact hst q (ht q o (hs (Metric.mem_ball.mpr (lt_min_iff.mp hi).2))) (lt_min_iff.mp hi).1 t ht'

theorem attracts : Attracts (Orbit a b β γ p) unitState := by
  intro q o
  have hz : 0 < Equal.Z γ (q 0) := rpow_pos_of_pos (o.pos 0 le_rfl).2.2 _
  let u := max (value a b β γ p (q 0)) (max ((q 0).1+b*Equal.y γ (q 0)) (Equal.Z γ (q 0))) + 1
  have hi : q 0 ∈ start a b β γ p (Equal.Z γ (q 0)/2) u := by
    refine ⟨(le_max_left _ _).trans_lt (lt_add_one _), ?_,half_lt_self hz, ?_⟩
    · exact ((le_max_left _ _).trans (le_max_right _ _)).trans_lt (lt_add_one _)
    · exact ((le_max_right _ _).trans (le_max_right _ _)).trans_lt (lt_add_one _)
  obtain ⟨K,hK,ht⟩ := w.trapped (u := u) (half_pos hz)
  exact hK.attracts (ht _ o hi)

#print axioms stable
#print axioms attracts
end Quarter.Hyp

variable {l δ μ τ h γ p : ℝ}

def quarterCondition (a b β γ : ℝ) : Prop :=
  1/4 ≤ γ ∧ β ≤ 1/2 ∧ 1/10 ≤ b ∧ b/(b+9/10) ≤ a

theorem global_quarter (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 < h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ)) (ha : δ/μ < 1)
    (hbound : quarterCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
      (1-1/(1+h*bridgeQ l δ μ τ h)) γ) (hexp : γ ≤ 1-p) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  obtain ⟨hv,hq,he₁,he₂⟩ := bridge_equilibrium hl hδ hμ hτ hh.le hr
  let v := bridgeV l δ μ τ h
  let z := bridgeQ l δ μ τ h
  have hz : 0 < z := hq
  have hα : 0 < 1/(1+h*z) := by positivity
  have hα' : 1/(1+h*z) < 1 :=
    (div_lt_one (by positivity)).mpr (lt_add_of_pos_right _ (mul_pos hh hz))
  let a := δ/μ
  let b := z/v
  have ha₀ : 0 < a := div_pos hδ hμ
  have ha' : a < 1 := ha
  have hb : 0 < b := div_pos hz hv
  change quarterCondition a b (1-1/(1+h*z)) γ at hbound
  obtain ⟨hg₀,hβ₀,hb₀,hcap⟩ := hbound
  have he : 0 < Quarter.ell a b := div_pos (mul_pos hb (sub_pos.mpr ha')) ha₀
  have he' : Quarter.ell a b ≤ 9/10 := by
    have ht := (div_le_iff₀ (show 0 < b+9/10 by positivity)).mp hcap
    unfold Quarter.ell
    rw [div_le_iff₀ ha₀]
    linarith only [ht]
  have H : Quarter.Hyp a b (1-1/(1+h*z)) γ p :=
    ⟨ha',ha₀,hb,hb₀,sub_pos.mpr hα',sub_lt_self _ hα,hβ₀,hγ,hg₀,
      by linarith only [hp,hexp],hp,by linarith only [hγ,hexp],he,he'⟩
  have hu : recover v z unitState = (v,1,z) := by simp [recover,unitState]
  have hn : normalize v z (v,1,z) = unitState := by
    simp [normalize,unitState,show v ≠ 0 from hv.ne',hz.ne']
  constructor
  · intro ε hε
    obtain ⟨η,hη,hrec⟩ := Metric.continuousAt_iff.mp
      ((recover_cont v z).continuousAt (x := unitState)) ε hε
    obtain ⟨d,hd,hstable⟩ := H.stable η hη
    obtain ⟨d',hd',hnorm⟩ := Metric.continuousAt_iff.mp
      ((normalize_cont v z).continuousAt (x := (v,1,z))) d hd
    refine ⟨d',hd',?_⟩
    intro x hx hi t ht
    change dist (x 0) (v,1,z) < d' at hi
    have h₀ : dist (scaled μ v z x 0) unitState < d := by
      simpa only [scaled, zero_div, hn] using hnorm hi
    have h₁ := hstable _ (Recip.scaled_orbit hx hγ hμ hv hq hh.le he₁ he₂) h₀ (μ*t)
      (mul_nonneg hμ.le ht)
    have hv' : 0 < v := hv
    change dist (x t) (v,1,z) < ε
    change dist (scaled μ v z x (μ*t)) unitState < η at h₁
    simpa only [hu, recover_scaled hμ hv' hz] using hrec h₁
  · intro x hx
    have ht : Tendsto (fun t : ℝ => μ*t) atTop atTop := tendsto_id.const_mul_atTop hμ
    have h₁ := (H.attracts _ (Recip.scaled_orbit hx hγ hμ hv hq hh.le he₁ he₂)).comp ht
    have h₂ := (recover_cont v z).continuousAt.tendsto.comp h₁
    have hv' : 0 < v := hv
    change Tendsto x atTop (𝓝 (v,1,z))
    change Tendsto (fun t => recover v z (scaled μ v z x (μ*t))) atTop
      (𝓝 (recover v z unitState)) at h₂
    simpa only [hu, recover_scaled hμ hv' hz] using h₂

theorem stability_quarter (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 ≤ h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ)) (hc : 1 ≤ p+γ ∨ h = 0 ∨
      min (1/(1+γ)) (Slower.cutoff (bridgeQ l δ μ τ h / bridgeV l δ μ τ h) γ) ≤ δ/μ ∨
      boxCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h)) γ ∨
      quarterCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h)) γ) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  by_cases hd : 1 ≤ p+γ ∨ h = 0 ∨
      min (1/(1+γ)) (Slower.cutoff (bridgeQ l δ μ τ h / bridgeV l δ μ τ h) γ) ≤ δ/μ ∨
      boxCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h)) γ
  · exact stability_box hl hδ hμ hτ hh hγ hp hr hd
  by_cases ha : μ ≤ δ
  · exact stability_filter hl hδ hμ hτ hh hγ hp hr (Or.inr (Or.inr (Or.inl ha)))
  have hn : p+γ < 1 := lt_of_not_ge (fun h => hd (Or.inl h))
  have hh' : 0 < h := lt_of_le_of_ne hh (fun h => hd (Or.inr (Or.inl h.symm)))
  exact global_quarter hl hδ hμ hτ hh' hγ hp hr ((div_lt_one hμ).mpr (lt_of_not_ge ha))
    (by tauto) (by linarith only [hn])

#print axioms global_quarter
#check stability_quarter
#print axioms stability_quarter
end
end ReducedModel
