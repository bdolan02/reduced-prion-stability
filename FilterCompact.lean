import FilterFlow
import FilterTrap
import FilterSign
import FilterContinuous
import FilterDerivative

/- Uniform compact sets for families of forward trajectories.
The initial bounds may be chosen separately for each family. -/
namespace ReducedModel.Recip
open Real Set Filter Topology
noncomputable section

structure Hyp (a b β γ p : ℝ) : Prop where
  ha : 1 < a
  hb : 0 < b
  hβ : 0 < β
  hβ' : β < 1
  hg : 0 < γ
  hp : 0 ≤ p
  hexp : γ ≤ 1-p

variable {a b β γ p : ℝ} {q : ℝ → Triple}

/-- Uniform lower and upper bounds at the start of the chosen time interval. -/
def start (a b β γ p l u : ℝ) : Set Triple :=
  {v | v ∈ inner a b γ ∧ value a b β γ p v < u ∧ l < filt a b γ v ∧
    l < Equal.Z γ v ∧ Equal.Z γ v < u}

namespace Hyp
variable (h : Hyp a b β γ p)
include h

lemma path_region (o : Orbit a b β γ p q) (hi : q 0 ∈ inner a b γ) :
    StrictEnergy.Path (region a b γ) (value a b β γ p) (change a b β γ p) q := by
  have stay := o.stay h.ha h.hb h.hβ h.hβ' hi
  exact ⟨stay, (value_cont a b γ p h.hβ h.hβ').comp o.cont (fun t ht => stay t ht),
    fun t ht => o.deriv h.ha h.hb h.hβ h.hβ' h.hg ht (stay t ht.le)⟩

lemma decreases (o : Orbit a b β γ p q) (hi : q 0 ∈ inner a b γ) :
    AntitoneOn (fun t => value a b β γ p (q t)) (Ici 0) := by
  have H := h.path_region o hi
  apply antitoneOn_of_hasDerivWithinAt_nonpos (f' := fun t => change a b β γ p (q t))
    (convex_Ici _) H.cont
  · intro t ht
    rw [interior_Ici] at ht
    exact (H.change t ht).hasDerivWithinAt
  · intro t ht
    rw [interior_Ici] at ht
    by_cases he : q t = unitState
    · rw [he, change_zero]
    · exact (change_neg h.ha h.hb h.hβ h.hβ' h.hg h.hp h.hexp _ (H.domain t
        (le_of_lt (mem_Ioi.mp ht))) he).le

lemma certificate {K : Set Triple} (hK : IsCompact K) (he : unitState ∈ K)
    (hsub : K ⊆ region a b γ) :
    StrictEnergy.Certificate K unitState (value a b β γ p) (change a b β γ p) := by
  have hp' : p < 1 := by linarith only [h.hg,h.hexp]
  exact ⟨he, (value_cont a b γ p h.hβ h.hβ').mono hsub,
    (change_cont a b γ p h.hβ h.hβ').mono hsub, value_zero _ _ _ _ _, change_zero _ _ _ _ _,
    fun _ hv => value_pos h.ha h.hb h.hβ h.hβ' h.hg hp' (hsub hv),
    fun _ hv => change_neg h.ha h.hb h.hβ h.hβ' h.hg h.hp h.hexp _ (hsub hv),
    fun _ => ⟨K,hK,Subset.rfl,fun _ hv _ => hv⟩⟩

lemma trapped {l u : ℝ} (hl : 0 < l) (hu : 0 < u) :
    ∃ K : Set Triple,
      StrictEnergy.Certificate K unitState (value a b β γ p) (change a b β γ p) ∧
      ∀ q, Orbit a b β γ p q → q 0 ∈ start a b β γ p l u →
        StrictEnergy.Path K (value a b β γ p) (change a b β γ p) q := by
  let L₀ := min l (exp (-(u*γ)-1))
  let U₀ := max u (2*(u*γ+log 2))
  have hl₀ : 0 < L₀ := lt_min hl (exp_pos _)
  have hu₀ : 0 < U₀ := hu.trans_le (le_max_left _ _)
  let m := min L₀ (L₀ ^ γ⁻¹)
  let M := max U₀ (U₀ ^ γ⁻¹)
  have hm : 0 < m := lt_min hl₀ (rpow_pos_of_pos hl₀ _)
  obtain ⟨K,hK,hsub,htrap⟩ := trap (U := M) h.ha h.hb h.hg hm hm
  refine ⟨insert unitState K, h.certificate (hK.insert _) (mem_insert _ _)
    (insert_subset (unit_region h.ha h.hb γ) hsub), ?_⟩
  rintro q o ⟨hi,hv,hf,hz,hz'⟩
  have H := h.path_region o hi
  have hp' : p < 1 := by linarith only [h.hg,h.hexp]
  have hY : ∀ t ≥ 0, L₀ ≤ Equal.Y γ (q t) ∧ Equal.Y γ (q t) ≤ U₀ := by
    intro t ht
    have ht' := h.decreases o hi (mem_Ici.mpr (le_refl _)) (mem_Ici.mpr ht) ht
    have hlo := value_lower h.ha h.hb h.hβ h.hβ' h.hg hp' (H.domain t ht)
    have hy := Equal.y_pos γ (v := q t) (o.pos t ht).2
    have hk := L_box (u := Equal.Y γ (q t)) (rpow_pos_of_pos hy γ)
      ((div_le_iff₀ h.hg).mp (hlo.trans (ht'.trans hv.le)))
    exact ⟨(min_le_right _ _).trans hk.1,hk.2.trans (le_max_right _ _)⟩
  have hy : ∀ t ≥ 0, m ≤ Equal.y γ (q t) ∧ Equal.y γ (q t) ≤ M := by
    intro t ht
    have hyt := Equal.y_pos γ (v := q t) (o.pos t ht).2
    have he : Equal.Y γ (q t) ^ γ⁻¹ = Equal.y γ (q t) := rpow_rpow_inv hyt.le h.hg.ne'
    rw [← he]
    exact ⟨(min_le_right _ _).trans (rpow_le_rpow hl₀.le (hY t ht).1 (inv_nonneg.mpr h.hg.le)),
      (rpow_le_rpow (hl₀.le.trans (hY t ht).1) (hY t ht).2
        (inv_nonneg.mpr h.hg.le)).trans (le_max_right _ _)⟩
  have hZ := o.keep_Z h.hg ((min_le_left _ _).trans_lt hz) (hz'.trans_le (le_max_left _ _)) hY
  have hF := o.keep_f h.ha h.hb
    ((show m ≤ l from (min_le_left _ _).trans (min_le_left _ _)).trans_lt hf)
    (fun t ht => (hy t ht).1)
  refine ⟨?_, H.cont,H.change⟩
  intro t ht
  exact mem_insert_of_mem _ (htrap _ (H.domain t ht) (hy t ht).1 (hy t ht).2
    ((min_le_left _ _).trans (hZ t ht).1) ((hZ t ht).2.trans (le_max_left _ _)) (hF t ht))

#print axioms trapped
end Hyp
end
end ReducedModel.Recip
