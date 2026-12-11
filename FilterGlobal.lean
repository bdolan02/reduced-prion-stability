import FilterCompact

/- A strict Lyapunov function after entry into an invariant region.
For stability there is a single compact set valid for a neighborhood of the
equilibrium. For attraction the compact set can depend on the solution. -/
namespace ReducedModel
open Real Set Filter Topology
noncomputable section

namespace Recip.Hyp
variable {a b β γ p : ℝ}
variable (h : Hyp a b β γ p)
include h

lemma start_mem : start a b β γ p (1/2) 2 ∈ 𝓝 unitState := by
  have hi := inner_mem h.ha h.hb γ
  have hm : region a b γ ∈ 𝓝 unitState := mem_of_superset hi (inner_region h.ha h.hb γ)
  have hu := unit_region h.ha h.hb γ
  have cV := (value_cont a b γ p h.hβ h.hβ' _ hu).continuousAt hm
  have cf := filt_at a b γ hu.2.1
  have cZ := Equal.Z_at γ hu.2.1
  have hv : value a b β γ p unitState < 2 := by rw [value_zero]; norm_num
  have hf : 1/2 < filt a b γ unitState := by norm_num [filt,Equal.S,Equal.y,unitState]
  have hz : 1/2 < Equal.Z γ unitState := by norm_num [Equal.Z,unitState]
  have hz' : Equal.Z γ unitState < 2 := by norm_num [Equal.Z,unitState]
  exact inter_mem hi (inter_mem (cV.eventually (gt_mem_nhds hv))
    (inter_mem (cf.eventually (lt_mem_nhds hf))
      (inter_mem (cZ.eventually (lt_mem_nhds hz)) (cZ.eventually (gt_mem_nhds hz')))))

theorem stable : Stable (Orbit a b β γ p) unitState := by
  intro ε hε
  obtain ⟨K,hK,ht⟩ := h.trapped (l := 1/2) (u := 2) (by norm_num) (by norm_num)
  obtain ⟨d,hd,hst⟩ := hK.stable ε hε
  obtain ⟨r,hr,hs⟩ := Metric.mem_nhds_iff.mp h.start_mem
  refine ⟨min d r,lt_min hd hr,?_⟩
  intro q o hi t ht'
  exact hst q (ht q o (hs (Metric.mem_ball.mpr (lt_min_iff.mp hi).2))) (lt_min_iff.mp hi).1 t ht'

theorem attracts : Attracts (Orbit a b β γ p) unitState := by
  intro q o
  obtain ⟨T,hT,hin⟩ := o.enter h.ha h.hb h.hβ h.hβ'
  have hv := inner_region h.ha h.hb γ hin
  have hf := hv.2.2.1
  have hz : 0 < Equal.Z γ (q T) := rpow_pos_of_pos hv.2.1.2 _
  let l := min (filt a b γ (q T)) (Equal.Z γ (q T)) / 2
  let u := max (value a b β γ p (q T)) (Equal.Z γ (q T)) + 1
  have hl : 0 < l := half_pos (lt_min hf hz)
  have hzl : l < Equal.Z γ (q T) := (half_lt_self (lt_min hf hz)).trans_le (min_le_right _ _)
  have hfl : l < filt a b γ (q T) := (half_lt_self (lt_min hf hz)).trans_le (min_le_left _ _)
  have hzu : Equal.Z γ (q T) < u := (le_max_right _ _).trans_lt (lt_add_one _)
  have hvu : value a b β γ p (q T) < u := (le_max_left _ _).trans_lt (lt_add_one _)
  have hi : q (T+0) ∈ start a b β γ p l u := by
    rw [add_zero]
    exact ⟨hin,hvu,hfl,hzl,hzu⟩
  obtain ⟨K,hK,ht⟩ := h.trapped hl (hz.trans hzu)
  have hc := hK.attracts (ht _ (o.shift hT) hi)
  apply Metric.tendsto_atTop.mpr
  intro ε hε
  obtain ⟨r,hr⟩ := Metric.tendsto_atTop.mp hc ε hε
  refine ⟨T+r,fun t htime => ?_⟩
  have h₁ := hr (t-T) (by linarith only [htime])
  simpa only [add_sub_cancel] using h₁

#print axioms stable
#print axioms attracts
end Recip.Hyp

variable {l δ μ τ h γ p : ℝ}

/-- For δ > μ in the low-power case, neither a positive lower bound on
the saturation parameter nor a comparison between p and 1/2 is needed. -/
theorem global_faster (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 < h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ)) (hgt : μ < δ) (hexp : γ ≤ 1-p) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  obtain ⟨hv,hq,he₁,he₂⟩ := bridge_equilibrium hl hδ hμ hτ hh.le hr
  let v := bridgeV l δ μ τ h
  let z := bridgeQ l δ μ τ h
  have hz : 0 < z := hq
  have hα : 0 < 1/(1+h*z) := by positivity
  have hα' : 1/(1+h*z) < 1 :=
    (div_lt_one (by positivity)).mpr (lt_add_of_pos_right _ (mul_pos hh hz))
  have H : Recip.Hyp (δ/μ) (z/v) (1-1/(1+h*z)) γ p :=
    ⟨(one_lt_div hμ).mpr hgt, div_pos hq hv,sub_pos.mpr hα',sub_lt_self _ hα,hγ,hp,hexp⟩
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

/-- Stability and global attraction with the original positive forward-solution
hypotheses. The additional interval in the last disjunct reaches below δ = μ. -/
theorem stability_filter (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 ≤ h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ)) (hc : 1 ≤ p+γ ∨ h = 0 ∨ μ ≤ δ ∨ inBand l δ μ τ h γ) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  by_cases hdone : 1 ≤ p+γ ∨ h = 0 ∨ inBand l δ μ τ h γ
  · exact stability_band hl hδ hμ hτ hh hγ hp hr hdone
  have hle : μ ≤ δ := by tauto
  rcases hle.eq_or_lt with he|he
  · exact stability hl hδ hμ hτ hh hγ hp hr (Or.inr (Or.inr he.symm))
  have hn : p+γ < 1 := lt_of_not_ge (fun h => hdone (Or.inl h))
  have hh' : 0 < h := lt_of_le_of_ne hh (fun h => hdone (Or.inr (Or.inl h.symm)))
  exact global_faster hl hδ hμ hτ hh' hγ hp hr he (by linarith only [hn])

#print axioms global_faster
#check stability_filter
#print axioms stability_filter
end
end ReducedModel
