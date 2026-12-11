import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Topology.Order.Compact
import Mathlib.Tactic.Linarith

/- Lyapunov criteria with strict or weak dissipation on a metric domain.
Only forward trajectories are used. No flow or extension to negative time is required. -/
open Set Filter Topology
noncomputable section
namespace StrictEnergy

variable {X : Type*} [MetricSpace X] {S : Set X} {e : X} {V D : X → ℝ}

/-- D is the signed rate of change of V. Bounded energy must trap states
in a compact subset of the domain, possibly larger than the given sublevel. -/
structure Certificate (S : Set X) (e : X) (V D : X → ℝ) : Prop where
  inside : e ∈ S
  cont : ContinuousOn V S
  rateCont : ContinuousOn D S
  zero : V e = 0
  rest : D e = 0
  pos : ∀ x ∈ S, x ≠ e → 0 < V x
  neg : ∀ x ∈ S, x ≠ e → D x < 0
  trap : ∀ C : ℝ, ∃ K : Set X, IsCompact K ∧ K ⊆ S ∧ ∀ x ∈ S, V x ≤ C → x ∈ K

/-- Weak dissipation suffices for stability. For attraction we will also
use a second function decreasing on the zero-rate set away from e. -/
structure Barrier (S : Set X) (e : X) (V D : X → ℝ) : Prop where
  inside : e ∈ S
  cont : ContinuousOn V S
  rateCont : ContinuousOn D S
  zero : V e = 0
  pos : ∀ x ∈ S, x ≠ e → 0 < V x
  nonpos : ∀ x ∈ S, D x ≤ 0
  trap : ∀ C : ℝ, ∃ K : Set X, IsCompact K ∧ K ⊆ S ∧ ∀ x ∈ S, V x ≤ C → x ∈ K

theorem Certificate.barrier (H : Certificate S e V D) : Barrier S e V D :=
  ⟨H.inside, H.cont, H.rateCont, H.zero, H.pos, fun x hx => by
    by_cases h : x = e
    · rw [h, H.rest]
    · exact (H.neg _ hx h).le, H.trap⟩

structure Path (S : Set X) (V D : X → ℝ) (x : ℝ → X) : Prop where
  domain : ∀ t ≥ 0, x t ∈ S
  cont : ContinuousOn (fun t => V (x t)) (Ici 0)
  change : ∀ t > 0, HasDerivAt (fun r => V (x r)) (D (x t)) t

theorem margin {K : Set X} {F : X → ℝ} (hK : IsCompact K) (hKS : K ⊆ S)
    (hc : ContinuousOn F S) (hp : ∀ x ∈ S, x ≠ e → 0 < F x)
    {ε : ℝ} (hε : 0 < ε) :
    ∃ c : ℝ, 0 < c ∧ ∀ x ∈ K, ε ≤ dist x e → c ≤ F x := by
  let A := K ∩ {x | ε ≤ dist x e}
  have hA : IsCompact A := hK.inter_right (isClosed_le continuous_const
    (continuous_id.dist continuous_const))
  by_cases ne : A.Nonempty
  · obtain ⟨x, hx, hx'⟩ := hA.exists_isMinOn ne (hc.mono fun _ h => hKS h.1)
    have hxe : x ≠ e := by
      intro he
      have : ε ≤ dist x e := hx.2
      rw [he, dist_self] at this
      exact (not_lt.mpr this) hε
    exact ⟨F x, hp x (hKS hx.1) hxe, fun y hy hd => hx' (show y ∈ A from ⟨hy, hd⟩)⟩
  · exact ⟨1, one_pos, fun y hy hd => (ne ⟨y, hy, hd⟩).elim⟩

namespace Barrier

variable (H : Barrier S e V D) {x : ℝ → X}
include H

theorem nonneg {q : X} (hq : q ∈ S) : 0 ≤ V q := by
  by_cases h : q = e
  · rw [h, H.zero]
  · exact (H.pos q hq h).le

theorem decreases (h : Path S V D x) :
    AntitoneOn (fun t => V (x t)) (Ici 0) := by
  apply antitoneOn_of_hasDerivWithinAt_nonpos (f' := fun t => D (x t)) (convex_Ici _) h.cont
  · intro t ht
    rw [interior_Ici] at ht
    exact (h.change t ht).hasDerivWithinAt
  · intro t ht
    rw [interior_Ici] at ht
    exact H.nonpos _ (h.domain t (le_of_lt (mem_Ioi.mp ht)))

/-- Uniform stability over all forward paths certified by the same energy. -/
theorem stable (ε : ℝ) (hε : 0 < ε) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ x : ℝ → X, Path S V D x → dist (x 0) e < δ →
      ∀ t ≥ 0, dist (x t) e < ε := by
  obtain ⟨K, hK, hKS, hsub⟩ := H.trap 1
  obtain ⟨c, hc, hm⟩ := margin hK hKS H.cont H.pos hε
  obtain ⟨δ, hδ, ht⟩ := Metric.continuousWithinAt_iff.mp (H.cont e H.inside)
    (min c 1) (lt_min hc one_pos)
  refine ⟨δ, hδ, ?_⟩
  intro y hy hdist t htime
  have hi := ht (hy.domain 0 le_rfl) hdist
  rw [H.zero, Real.dist_eq, sub_zero, abs_of_nonneg (H.nonneg (hy.domain 0 le_rfl))] at hi
  have hle : V (y t) < min c 1 :=
    lt_of_le_of_lt (H.decreases hy (mem_Ici.mpr le_rfl) (mem_Ici.mpr htime) htime) hi
  have hk := hsub _ (hy.domain t htime) (hle.le.trans (min_le_right _ _))
  exact lt_of_not_ge fun he => (not_lt.mpr (hm (y t) hk he)) (lt_of_lt_of_le hle (min_le_left _ _))

/-- A compactness argument supplies one fixed linear combination on any
trapped set outside a ball. Its derivative is uniformly negative there. -/
theorem combination {K : Set X} {B : X → ℝ}
    (hK : IsCompact K) (hKS : K ⊆ S) (hne : K.Nonempty)
    (hb : ContinuousOn B S) (hz : ∀ q ∈ S, q ≠ e → D q = 0 → B q < 0)
    {δ : ℝ} (hd : 0 < δ) :
    ∃ m c : ℝ, 0 ≤ m ∧ 0 < c ∧ ∀ q ∈ K, δ ≤ dist q e → m * D q + B q ≤ -c := by
  have hf : ContinuousOn (fun q => -D q + max (-B q) 0) S :=
    H.rateCont.neg.add (hb.neg.sup continuousOn_const)
  have hp : ∀ q ∈ S, q ≠ e → 0 < -D q + max (-B q) 0 := by
    intro q hq hne'
    rcases (H.nonpos q hq).lt_or_eq with h|h
    · exact add_pos_of_pos_of_nonneg (neg_pos.mpr h) (le_max_right _ _)
    · exact add_pos_of_nonneg_of_pos (neg_nonneg.mpr h.le)
        (lt_of_lt_of_le (neg_pos.mpr (hz q hq hne' h)) (le_max_left _ _))
  obtain ⟨c, hc, hmin⟩ := margin hK hKS hf hp hd
  obtain ⟨u, _, hmax⟩ := hK.exists_isMaxOn hne (hb.mono hKS)
  let M := max (B u) 0
  have hM : 0 ≤ M := le_max_right _ _
  have hmc := div_nonneg hM hc.le
  refine ⟨1+M/c, c, by linarith, hc, ?_⟩
  intro q hq hdist
  have h₁ : c ≤ -D q + max (-B q) 0 := hmin q hq hdist
  rcases le_total (B q) 0 with h|h
  · rw [max_eq_left (neg_nonneg.mpr h)] at h₁
    linarith only [h₁, mul_nonpos_of_nonneg_of_nonpos hmc (H.nonpos q (hKS hq))]
  · rw [max_eq_right (neg_nonpos.mpr h), add_zero] at h₁
    have h₂ : B q ≤ M := (show B q ≤ B u from hmax hq).trans (le_max_left _ _)
    have h₃ := mul_le_mul_of_nonneg_left h₁ hmc
    rw [div_mul_cancel₀ _ hc.ne'] at h₃
    linarith only [h₁,h₂,h₃]

/- Uniformly negative change of a bounded-below function on the whole
positive time axis is impossible. -/
omit H in
lemma no_descent {g d : ℝ → ℝ} {c l : ℝ} (hc : 0 < c)
    (hg : ContinuousOn g (Ici 0)) (hd : ∀ t > 0, HasDerivAt g (d t) t)
    (hn : ∀ t > 0, d t ≤ -c) (hl : ∀ t ≥ 0, l ≤ g t) : False := by
  have hanti : AntitoneOn (fun t => g t + c*t) (Ici 0) := by
    apply antitoneOn_of_hasDerivWithinAt_nonpos (f' := fun t => d t + c) (convex_Ici _)
      (hg.add (continuousOn_const.mul continuousOn_id))
    · intro t ht
      rw [interior_Ici] at ht
      exact ((hd t ht).add (hasDerivAt_id' t |>.const_mul c |>.congr_deriv
        (by simp : c * (1 : ℝ) = c))).hasDerivWithinAt
    · intro t ht
      rw [interior_Ici] at ht
      linarith only [hn t ht]
  let t := (g 0 - l + 1) / c
  have ht : 0 ≤ t := div_nonneg (by linarith [hl 0 le_rfl]) hc.le
  have hb : g t + c*t ≤ g 0 + c*0 := hanti (mem_Ici.mpr le_rfl) ht ht
  have he : c*t = g 0 - l + 1 := mul_div_cancel₀ _ hc.ne'
  linarith [hl t ht]

theorem attracts {J B : X → ℝ} (h : Path S V D x) (hj : Path S J B x)
    (hJ : ContinuousOn J S) (hB : ContinuousOn B S)
    (hz : ∀ q ∈ S, q ≠ e → D q = 0 → B q < 0) : Tendsto x atTop (𝓝 e) := by
  apply Metric.tendsto_atTop.mpr
  intro ε hε
  obtain ⟨K, hK, hKS, hsub⟩ := H.trap (V (x 0))
  have inK : ∀ t ≥ 0, x t ∈ K := fun t ht =>
    hsub _ (h.domain t ht) (H.decreases h (mem_Ici.mpr le_rfl) ht ht)
  have hne : K.Nonempty := ⟨x 0, inK _ le_rfl⟩
  obtain ⟨c, hc, hm⟩ := margin hK hKS H.cont H.pos hε
  obtain ⟨δ, hδ, he⟩ := Metric.continuousWithinAt_iff.mp (H.cont e H.inside) c hc
  have enter : ∃ t : ℝ, 0 ≤ t ∧ dist (x t) e < δ := by
    by_contra! never
    obtain ⟨m,k,hmp,hkp,hcomb⟩ := H.combination hK hKS hne hB hz hδ
    obtain ⟨v,_,hv⟩ := hK.exists_isMinOn hne (hJ.mono hKS)
    refine no_descent (g := fun t => m*V (x t)+J (x t)) (d := fun t => m*D (x t)+B (x t))
      (l := J v) hkp ((continuousOn_const.mul h.cont).add hj.cont)
      (fun t ht => ((h.change t ht).const_mul m).add (hj.change t ht))
      (fun t ht => hcomb _ (inK t ht.le) (never t ht.le)) ?_
    intro t ht
    exact (show J v ≤ J (x t) from hv (inK t ht)).trans
      (le_add_of_nonneg_left (mul_nonneg hmp (H.nonneg (h.domain t ht))))
  obtain ⟨r, hr, hd⟩ := enter
  have hi := he (h.domain r hr) hd
  rw [H.zero, Real.dist_eq, sub_zero, abs_of_nonneg (H.nonneg (h.domain r hr))] at hi
  refine ⟨r, ?_⟩
  intro t ht
  have ht0 := hr.trans ht
  have hK' := hsub _ (h.domain t ht0) (H.decreases h (mem_Ici.mpr le_rfl) ht0 ht0)
  exact lt_of_not_ge fun he' =>
    (not_lt.mpr (hm (x t) hK' he')) (lt_of_le_of_lt (H.decreases h hr ht0 ht) hi)

end Barrier

theorem Certificate.stable (H : Certificate S e V D) (ε : ℝ) (hε : 0 < ε) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ x : ℝ → X, Path S V D x → dist (x 0) e < δ →
      ∀ t ≥ 0, dist (x t) e < ε := H.barrier.stable ε hε

theorem Certificate.attracts (H : Certificate S e V D) {x : ℝ → X}
    (h : Path S V D x) : Tendsto x atTop (𝓝 e) :=
  H.barrier.attracts h h H.cont H.rateCont (fun q hq hn _ => H.neg q hq hn)

#print axioms Barrier.combination
#print axioms Barrier.attracts
#print axioms Certificate.stable
#print axioms Certificate.attracts
end StrictEnergy
