import BoxCompact

/- Use the smaller slope bound after a forward time shift. -/
namespace ReducedModel
open Real Set Filter Topology
noncomputable section

namespace Box.Hyp
open Recip (Orbit)
variable {a b β γ p k T L N M : ℝ}
variable (w : Hyp a b β γ p k T L N M)
include w

lemma start_mem : start a b β γ p k T L N M (1/2) (2+b) ∈ 𝓝 unitState := by
  have he : unitState ∈ Equal.domain := ⟨one_pos,one_pos⟩
  have h₁ : ContinuousAt (fun v : Triple => v.1) unitState := continuousAt_fst
  have h₂ : ContinuousAt (fun v : Triple => v.2.1) unitState := continuousAt_snd.fst
  have h₃ : ContinuousAt (fun v : Triple => v.2.2) unitState := continuousAt_snd.snd
  have h₀ : {v : Triple | 0 ≤ v.1} ∈ 𝓝 unitState := by
    exact h₁.preimage_mem_nhds (Ici_mem_nhds (show 0 < unitState.1 from one_pos))
  have hr : Slower.region ∈ 𝓝 unitState := inter_mem h₀
    (inter_mem (h₂.eventually (lt_mem_nhds one_pos)) (h₃.eventually (lt_mem_nhds one_pos)))
  have cV := (Uniform.value_cont a b γ p k w.hβ w.hβ' w.hg _ (mem_of_mem_nhds hr)).continuousAt hr
  have cN := h₁.add ((Equal.y_at γ he).const_mul b)
  have cZ := Equal.Z_at γ he
  have hv : Uniform.value a b β γ p k unitState < 2+b := by rw [Uniform.value_zero]; linarith only [w.hb]
  have hn : unitState.1+b*Equal.y γ unitState < 2+b := by norm_num [Equal.y,unitState]
  have hz : 1/2 < Equal.Z γ unitState := by norm_num [Equal.Z,unitState]
  have hz' : Equal.Z γ unitState < 2+b := by
    simp only [Equal.Z,unitState,one_rpow]
    linarith only [w.hb]
  have hs : unitState.1+b*Equal.y γ unitState < L := by
    have ht : a*(1+b) < a*L := by
      linarith only [w.hn,mul_pos w.hb (sub_pos.mpr w.ha)]
    simpa only [Equal.y,unitState,one_rpow,one_mul,mul_one] using
      (lt_of_mul_lt_mul_left ht w.ha₀.le)
  have hzm : Equal.Z γ unitState < M^γ := by
    simpa only [Equal.Z,unitState,one_rpow] using one_lt_rpow (w.hN.trans w.hNM) w.hg
  have hr' : ratio γ unitState < T^γ := by
    simpa only [ratio,Equal.Y,Equal.y,Equal.Z,unitState,one_rpow,one_mul,div_one] using one_lt_rpow w.hT w.hg
  have hy' : Equal.y γ unitState < N := by
    simpa only [Equal.y,unitState,one_rpow,one_mul] using w.hN
  have hi : {v | Box.Inside b γ T L N M v} ∈ 𝓝 unitState :=
    inter_mem (cN.eventually (gt_mem_nhds hs))
      (inter_mem ((ratio_at γ he).eventually (gt_mem_nhds hr'))
        (inter_mem ((Equal.y_at γ he).eventually (gt_mem_nhds hy')) (cZ.eventually (gt_mem_nhds hzm))))
  apply inter_mem hi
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
  obtain ⟨t₀,hT,hin⟩ := w.enter o
  have hz : 0 < Equal.Z γ (q t₀) := rpow_pos_of_pos (o.pos t₀ hT).2.2 _
  let u := max (Uniform.value a b β γ p k (q t₀)) (max ((q t₀).1+b*Equal.y γ (q t₀)) (Equal.Z γ (q t₀))) + 1
  have hi : q (t₀+0) ∈ start a b β γ p k T L N M (Equal.Z γ (q t₀)/2) u := by
    rw [add_zero]
    refine ⟨hin,(le_max_left _ _).trans_lt (lt_add_one _), ?_,half_lt_self hz, ?_⟩
    · exact ((le_max_left _ _).trans (le_max_right _ _)).trans_lt (lt_add_one _)
    · exact ((le_max_right _ _).trans (le_max_right _ _)).trans_lt (lt_add_one _)
  obtain ⟨K,hK,ht⟩ := w.trapped (u := u) (half_pos hz)
  have hc := hK.attracts (ht _ (o.shift hT) hi)
  apply Metric.tendsto_atTop.mpr
  intro ε hε
  obtain ⟨r,hr⟩ := Metric.tendsto_atTop.mp hc ε hε
  refine ⟨t₀+r,fun t htime => ?_⟩
  have h₁ := hr (t-t₀) (by linarith only [htime])
  simpa only [add_sub_cancel] using h₁

#print axioms stable
#print axioms attracts
end Box.Hyp

variable {l δ μ τ h γ p : ℝ}

def boxCondition (a b β γ : ℝ) : Prop :=
  1-γ ≤ a ∧ ∃ T L N M : ℝ, 1 < T ∧ 1 < N ∧ N < M ∧
    a+b < a*L ∧ L < (1-β)*T^γ ∧ L < 1-β+(b+β/T)*N ∧
    β*M ≤ a*(1+γ)*(1-β+β*M)

theorem global_box (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 < h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ)) (ha : δ/μ < 1) (hbound : boxCondition (δ/μ)
      (bridgeQ l δ μ τ h / bridgeV l δ μ τ h) (1-1/(1+h*bridgeQ l δ μ τ h)) γ) (hexp : γ ≤ 1-p) :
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
  let k := a/(1-a)
  have ha₀ : 0 < a := div_pos hδ hμ
  have ha' : a < 1 := ha
  have hk : 0 < k := div_pos ha₀ (sub_pos.mpr ha')
  have he : k*(1-a) = a := div_mul_cancel₀ _ (sub_pos.mpr ha').ne'
  obtain ⟨hg₀,T,L,N,M,hT,hN,hNM,hn,hR,hL,hcap⟩ := hbound
  have hk₁ : 1-γ ≤ k*γ := by
    change 1-γ ≤ a/(1-a)*γ
    rw [div_mul_eq_mul_div, le_div_iff₀ (sub_pos.mpr ha')]
    change 1-γ ≤ a at hg₀
    linarith only [hg₀]
  let b := z/v
  have hb : 0 < b := div_pos hz hv
  have H : Box.Hyp a b (1-1/(1+h*z)) γ p k T L N M :=
    ⟨ha',ha₀,hb,sub_pos.mpr hα',sub_lt_self _ hα,hγ,hp,hexp,hk,hk₁,he,hN,hNM,hT,hn,hR,hL,hcap⟩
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

theorem stability_box (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 ≤ h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ)) (hc : 1 ≤ p+γ ∨ h = 0 ∨
      min (1/(1+γ)) (Slower.cutoff (bridgeQ l δ μ τ h / bridgeV l δ μ τ h) γ) ≤ δ/μ ∨
      boxCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h)) γ) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  by_cases hd : 1 ≤ p+γ ∨ h = 0 ∨
      min (1/(1+γ)) (Slower.cutoff (bridgeQ l δ μ τ h / bridgeV l δ μ τ h) γ) ≤ δ/μ
  · exact stability_uniform hl hδ hμ hτ hh hγ hp hr hd
  by_cases ha : μ ≤ δ
  · exact stability_filter hl hδ hμ hτ hh hγ hp hr (Or.inr (Or.inr (Or.inl ha)))
  have hn : p+γ < 1 := lt_of_not_ge (fun h => hd (Or.inl h))
  have hh' : 0 < h := lt_of_le_of_ne hh (fun h => hd (Or.inr (Or.inl h.symm)))
  exact global_box hl hδ hμ hτ hh' hγ hp hr ((div_lt_one hμ).mpr (lt_of_not_ge ha))
    (by tauto) (by linarith only [hn])

#print axioms global_box
#check stability_box
#print axioms stability_box
end
end ReducedModel
