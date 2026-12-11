import LowPower
import Bridge
import Mathlib.Analysis.ODE.Basic
import Mathlib.Analysis.Calculus.FDeriv.Prod

/-!
Forward-solution formulation based on theopavlove's proposed biology statement
https://github.com/lefttosolve-bio/left-to-solve-biology/pull/32
The effective saturation coefficient h is ω * Mp. Time zero uses a right derivative.
The theorem below concerns the autonomous system only.
-/
namespace ReducedModel
open Real Filter Set Topology
noncomputable section

/-- Original variables in the order (V,W,Q). -/
def originalField (l δ μ τ h γ p : ℝ) (v : Triple) : Triple :=
  let f := τ / (1 + h * (v.2.1 ^ (p/γ) * v.2.2))
  (l - v.1 * (δ + f * v.2.1 ^ (1/γ) * v.2.2),
   γ * v.2.1 * (f * v.1 - μ * v.2.1),
   μ * v.2.2 * (v.2.1 - 1))

def Forward (l δ μ τ h γ p : ℝ) (x : ℝ → Triple) : Prop :=
  IsIntegralCurveOn x (fun _ : ℝ => originalField l δ μ τ h γ p) (Ici 0) ∧
    ∀ t ∈ Ici (0 : ℝ), x t ∈ orthant

def center (l δ μ τ h : ℝ) : Triple :=
  (bridgeV l δ μ τ h, 1, bridgeQ l δ μ τ h)

def Stable (sol : (ℝ → Triple) → Prop) (e : Triple) : Prop :=
  ∀ ε : ℝ, 0 < ε → ∃ d : ℝ, 0 < d ∧
    ∀ x : ℝ → Triple, sol x → dist (x 0) e < d → ∀ t ∈ Ici (0 : ℝ), dist (x t) e < ε

def Attracts (sol : (ℝ → Triple) → Prop) (e : Triple) : Prop :=
  ∀ x : ℝ → Triple, sol x → Tendsto x atTop (𝓝 e)

def normalize (V₀ Q₀ : ℝ) (v : Triple) : Triple := (v.1/V₀,v.2.1,v.2.2/Q₀)
def recover (V₀ Q₀ : ℝ) (q : Triple) : Triple := (q.1*V₀,q.2.1,q.2.2*Q₀)
def scaled (μ V₀ Q₀ : ℝ) (x : ℝ → Triple) (u : ℝ) := normalize V₀ Q₀ (x (u/μ))

lemma normalize_cont (V₀ Q₀ : ℝ) : Continuous (normalize V₀ Q₀) :=
  (continuous_fst.div_const V₀).prodMk
    (continuous_snd.fst.prodMk (continuous_snd.snd.div_const Q₀))

lemma recover_cont (V₀ Q₀ : ℝ) : Continuous (recover V₀ Q₀) :=
  (continuous_fst.mul_const V₀).prodMk
    (continuous_snd.fst.prodMk (continuous_snd.snd.mul_const Q₀))

variable {l δ μ τ h γ p V₀ Q₀ : ℝ} {x : ℝ → Triple}

lemma recover_scaled (hμ : 0 < μ) (hv : 0 < V₀) (hq : 0 < Q₀) (x : ℝ → Triple) (t : ℝ) :
    recover V₀ Q₀ (scaled μ V₀ Q₀ x (μ*t)) = x t := by
  simp [recover, scaled, normalize, mul_div_cancel_left₀ _ hμ.ne', hv.ne', hq.ne']

/-- Use the integral curve on its prescribed domain. The derivative at the
boundary is needed only for continuity. All differentiations are at u > 0. -/
theorem scaled_path (hx : Forward l δ μ τ h γ p x)
    (hγ : 0 < γ) (hμ : 0 < μ) (hv : 0 < V₀) (hq : 0 < Q₀) (hh : 0 ≤ h)
    (hp : 0 ≤ p) (hp' : p < 1)
    (he₁ : l = δ * V₀ + μ * Q₀) (he₂ : τ * V₀ = μ * (1 + h * Q₀)) :
    StrictEnergy.Path orthant
      (value (Q₀/V₀) (1/(1+h*Q₀)) ((1-p)/γ) (p/γ))
      (rate (δ/μ) (Q₀/V₀) (1/(1+h*Q₀)) ((1-p)/γ) (p/γ))
      (scaled μ V₀ Q₀ x) := by
  have hdom : MapsTo (scaled μ V₀ Q₀ x) (Ici 0) orthant := by
    intro t ht
    have H := hx.2 _ (show t/μ ∈ Ici (0 : ℝ) from div_nonneg ht hμ.le)
    exact ⟨div_pos H.1 hv, H.2.1, div_pos H.2.2 hq⟩
  refine ⟨fun _ ht => hdom ht, ?_, ?_⟩
  · have hc : ContinuousOn x (Ici 0) := fun t ht => (hx.1 t ht).continuousWithinAt
    have hc' : ContinuousOn (fun t : ℝ => x (t/μ)) (Ici 0) :=
      hc.comp (continuousOn_id.div_const μ) (fun _ ht => div_nonneg ht hμ.le)
    have hy : ContinuousOn (scaled μ V₀ Q₀ x) (Ici 0) :=
      (normalize_cont V₀ Q₀).continuousOn.comp hc' (mapsTo_univ _ _)
    exact (value_continuous _ _ _ _).comp hy hdom
  · intro u hu
    have htime := div_pos hu hμ
    have H := hx.2 (u/μ) htime.le
    have ext := (hx.1 (u/μ) htime.le).hasDerivAt (Ici_mem_nhds htime)
    have e₁ : HasDerivAt (fun t => (x t).1) (originalField l δ μ τ h γ p (x (u/μ))).1 (u/μ) := by
      simpa using ext.hasFDerivAt.fst.hasDerivAt
    have e₂ : HasDerivAt (fun t => (x t).2.1) (originalField l δ μ τ h γ p (x (u/μ))).2.1 (u/μ) := by
      simpa using ext.hasFDerivAt.snd.fst.hasDerivAt
    have e₃ : HasDerivAt (fun t => (x t).2.2) (originalField l δ μ τ h γ p (x (u/μ))).2.2 (u/μ) := by
      simpa using ext.hasFDerivAt.snd.snd.hasDerivAt
    let V := fun t => (x t).1
    let W := fun t => (x t).2.1
    let Q := fun t => (x t).2.2
    have hs := div_pos (sub_pos.mpr hp') hγ
    have ht := div_nonneg hp hγ.le
    obtain ⟨dV,dY,dW,dQ⟩ := bridge_rates (u := u) (V := V) (W := W) (Q := Q) (p := p)
      hγ hμ hv hq hh H.2.1 H.2.2 he₁ he₂ e₁ e₂ e₃
    obtain ⟨hV,hY,hW,hQ⟩ := bridge_positive (μ := μ) (u := u) (V := V) (W := W) (Q := Q)
      ((1-p)/γ) (p/γ) hv hq H.1 H.2.1 H.2.2
    exact derivative hs ht hV hY hW hQ rfl dV dY dW dQ

/-- Transfer stability and attraction from normalized time and state variables.
The closeness threshold is uniform in the choice of forward solution. -/
theorem transfer_by_path {domain : Set Triple} {sol : (ℝ → Triple) → Prop} {V D : Triple → ℝ}
    (hμ : 0 < μ) (hv : 0 < V₀) (hq : 0 < Q₀)
    (hc : StrictEnergy.Barrier domain unitState V D)
    (path : ∀ x, sol x → StrictEnergy.Path domain V D (scaled μ V₀ Q₀ x))
    (conv : ∀ x, sol x → Tendsto (scaled μ V₀ Q₀ x) atTop (𝓝 unitState)) :
    Stable sol (V₀,1,Q₀) ∧ Attracts sol (V₀,1,Q₀) := by
  have hu : recover V₀ Q₀ unitState = (V₀,1,Q₀) := by simp [recover, unitState]
  have hn : normalize V₀ Q₀ (V₀,1,Q₀) = unitState := by
    simp [normalize, unitState, hv.ne', hq.ne']
  constructor
  · intro ε hε
    obtain ⟨η, hη, hrec⟩ := Metric.continuousAt_iff.mp
      ((recover_cont V₀ Q₀).continuousAt (x := unitState)) ε hε
    obtain ⟨d, hd, hstable⟩ := hc.stable η hη
    obtain ⟨d', hd', hnorm⟩ := Metric.continuousAt_iff.mp
      ((normalize_cont V₀ Q₀).continuousAt (x := (V₀,1,Q₀))) d hd
    refine ⟨d', hd', ?_⟩
    intro x hx hi t ht
    have h₀ : dist (scaled μ V₀ Q₀ x 0) unitState < d := by
      simpa only [scaled, zero_div, hn] using hnorm hi
    have h₁ := hstable _ (path x hx) h₀ (μ*t) (mul_nonneg hμ.le ht)
    simpa only [hu, recover_scaled hμ hv hq] using hrec h₁
  · intro x hx
    have ht : Tendsto (fun t : ℝ => μ*t) atTop atTop := tendsto_id.const_mul_atTop hμ
    have h₁ := (conv x hx).comp ht
    have h₂ := (recover_cont V₀ Q₀).continuousAt.tendsto.comp h₁
    simpa only [Function.comp_def, hu, recover_scaled hμ hv hq] using h₂

theorem transfer {sol : (ℝ → Triple) → Prop} {V D : Triple → ℝ}
    (hμ : 0 < μ) (hv : 0 < V₀) (hq : 0 < Q₀)
    (hc : StrictEnergy.Certificate orthant unitState V D)
    (path : ∀ x, sol x → StrictEnergy.Path orthant V D (scaled μ V₀ Q₀ x)) :
    Stable sol (V₀,1,Q₀) ∧ Attracts sol (V₀,1,Q₀) :=
  transfer_by_path hμ hv hq hc.barrier path (fun x hx => hc.attracts (path x hx))

/-- For the original autonomous vector field with h > 0, R₀ > 1 and
0 ≤ p < 1 ≤ p + γ, the endemic state is stable and attracts every
positive forward solution. No inequality between δ and μ is needed. -/
theorem global_low_power (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 < h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ)) (hp' : p < 1) (hg : 1 ≤ p+γ) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  obtain ⟨hv,hq,he₁,he₂⟩ := bridge_equilibrium hl hδ hμ hτ hh.le hr
  have hden := mul_pos hh hq
  have hα : 0 < 1 / (1 + h * bridgeQ l δ μ τ h) := by positivity
  have hα' : 1 / (1 + h * bridgeQ l δ μ τ h) < 1 :=
    (div_lt_one (by positivity)).mpr (by linarith only [hden])
  have hc := low_certificate (div_pos hδ hμ) (div_pos hq hv) hα hα'
    (div_pos (sub_pos.mpr hp') hγ) ((div_le_one hγ).mpr (by linarith only [hg]))
    (div_nonneg hp hγ.le)
  exact transfer hμ hv hq hc fun _ hx => scaled_path hx hγ hμ hv hq hh.le hp hp' he₁ he₂

#print axioms scaled_path
#print axioms transfer
#check global_low_power
#print axioms global_low_power
end
end ReducedModel
