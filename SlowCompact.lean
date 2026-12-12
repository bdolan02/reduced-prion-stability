import SlowDerivative
import SlowSign
import SlowTrap
import SlowContinuous

/- Uniform trapping sets for nearby initial states. -/
namespace ReducedModel.Slower
open Real Recip Set Filter Topology
noncomputable section

variable {a b β γ p m h : ℝ} {q : ℝ → Triple}

def start (a b β γ p m l u : ℝ) : Set Triple :=
  {v | value a b β γ p m v < u ∧ v.1+b*Equal.y γ v < u ∧
    l < Equal.Z γ v ∧ Equal.Z γ v < u}

namespace Hyp
variable (w : Hyp a b β γ p m h)
include w

lemma path_region (o : Orbit a b β γ p q) :
    StrictEnergy.Path region (value a b β γ p m) (change a b β γ p m) q := by
  have stay : ∀ t ≥ 0, q t ∈ region := fun t ht => ⟨(o.pos t ht).1.le, (o.pos t ht).2⟩
  exact ⟨stay, (value_cont a b γ p m w.hβ w.hβ').comp o.cont (fun t ht => stay t ht),
    fun _ ht => deriv o w.ha w.hb w.hβ w.hβ' w.hg ht⟩

lemma decreases (o : Orbit a b β γ p q) :
    AntitoneOn (fun t => value a b β γ p m (q t)) (Ici 0) := by
  have H := w.path_region o
  apply antitoneOn_of_hasDerivWithinAt_nonpos (f' := fun t => change a b β γ p m (q t))
    (convex_Ici _) H.cont
  · intro t ht
    rw [interior_Ici] at ht
    exact (H.change t ht).hasDerivWithinAt
  · intro t ht
    rw [interior_Ici] at ht
    by_cases he : q t = unitState
    · rw [he, change_zero]
    · exact (w.change_neg _ (H.domain t (le_of_lt (mem_Ioi.mp ht))) he).le

lemma certificate {K : Set Triple} (hK : IsCompact K) (he : unitState ∈ K)
    (hsub : K ⊆ region) :
    StrictEnergy.Certificate K unitState (value a b β γ p m) (change a b β γ p m) := by
  have hp' : p < 1 := by linarith only [w.hg,w.hexp]
  exact ⟨he, (value_cont a b γ p m w.hβ w.hβ').mono hsub,
    (change_cont a b γ p m w.hβ w.hβ').mono hsub, value_zero _ _ _ _ _ _, change_zero _ _ _ _ _ _,
    fun _ hv => value_pos w.ha w.hb w.hβ w.hβ' w.hg hp' (w.hg.trans_le w.hgm) (hsub hv),
    fun _ hv => w.change_neg _ (hsub hv),
    fun _ => ⟨K,hK,Subset.rfl,fun _ hv _ => hv⟩⟩

lemma trapped {l u : ℝ} (hl : 0 < l) :
    ∃ K : Set Triple,
      StrictEnergy.Certificate K unitState (value a b β γ p m) (change a b β γ p m) ∧
      ∀ q, Orbit a b β γ p q → q 0 ∈ start a b β γ p m l u →
        StrictEnergy.Path K (value a b β γ p m) (change a b β γ p m) q := by
  let L₀ := min l (exp (-(u*γ)-1))
  let U₀ := max u (2*(u*γ+log 2))
  let N := max u ((a+b)/a)
  have hl₀ : 0 < L₀ := lt_min hl (exp_pos _)
  have hn : a+b ≤ a*N := by
    rw [mul_comm]
    exact (div_le_iff₀ w.rate_pos).mp (le_max_right _ _)
  obtain ⟨K,hK,hsub,htrap⟩ := trap (U := U₀) (N := N) w.hb w.hg hl₀
  have he : unitState ∈ region := ⟨zero_le_one,one_pos,one_pos⟩
  refine ⟨insert unitState K, w.certificate (hK.insert _) (mem_insert _ _)
    (insert_subset he hsub), ?_⟩
  rintro q o ⟨hv,hs,hz,hz'⟩
  have H := w.path_region o
  have hp' : p < 1 := by linarith only [w.hg,w.hexp]
  have hY : ∀ t ≥ 0, L₀ ≤ Equal.Y γ (q t) ∧ Equal.Y γ (q t) ≤ U₀ := by
    intro t ht
    have ht' := w.decreases o (mem_Ici.mpr (le_refl _)) (mem_Ici.mpr ht) ht
    have hlo := value_lower w.ha w.hb w.hβ w.hβ' w.hg hp' (w.hg.trans_le w.hgm) (H.domain t ht)
    have hy := Equal.y_pos γ (v := q t) (o.pos t ht).2
    have hk := L_box (u := Equal.Y γ (q t)) (rpow_pos_of_pos hy γ)
      ((div_le_iff₀ w.hg).mp (hlo.trans (ht'.trans hv.le)))
    exact ⟨(min_le_right _ _).trans hk.1,hk.2.trans (le_max_right _ _)⟩
  have hZ := o.keep_Z w.hg ((min_le_left _ _).trans_lt hz) (hz'.trans_le (le_max_left _ _)) hY
  have hN := keep_sum (o.rates w.hβ w.hβ') w.ha w.hb hn (hs.trans_le (le_max_left _ _))
  refine ⟨?_, H.cont,H.change⟩
  intro t ht
  exact mem_insert_of_mem _ (htrap _ (H.domain t ht) (hN t ht) (hY t ht).1 (hY t ht).2
    (hZ t ht).1 (hZ t ht).2)

#print axioms trapped
end Hyp
end
end ReducedModel.Slower
