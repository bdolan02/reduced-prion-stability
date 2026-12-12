import BoxBudget
import BoxEntry

namespace ReducedModel.Box
open Real Set Filter Topology
open Recip (Orbit dpos remainder_sign A G)
noncomputable section

variable {a b β γ p k T L N M : ℝ} {q : ℝ → Triple}

def box (γ M : ℝ) := {v : Triple | Equal.y γ v ≤ M ∧ v.2.2 ≤ M}

lemma closed_box (hg : 0 < γ) (M : ℝ) : IsClosed (box γ M) := by
  have hc : Continuous (Equal.y γ) :=
    continuous_snd.snd.mul (continuous_snd.fst.rpow_const
      (fun _ => Or.inr (div_pos one_pos hg).le))
  exact (isClosed_le hc continuous_const).inter (isClosed_le continuous_snd.snd continuous_const)

def start (a b β γ p k T L N M l u : ℝ) : Set Triple :=
  {v | Inside b γ T L N M v ∧ v ∈ Uniform.start a b β γ p k l u}

namespace Hyp
variable (w : Hyp a b β γ p k T L N M)
include w

lemma small (o : Orbit a b β γ p q) (hi : Inside b γ T L N M (q 0)) :
    ∀ t ≥ 0, q t ∈ box γ M := by
  intro t ht
  obtain ⟨_,_,hy,hz⟩ := w.stay o hi t ht
  constructor
  · exact (hy.trans w.hNM).le
  · by_contra! h
    have hm := one_pos.trans (w.hN.trans w.hNM)
    exact (rpow_lt_rpow hm.le h w.hg).not_ge hz.le

lemma change_neg (v : Triple) (hv : v ∈ Slower.region) (hbox : v ∈ box γ M)
    (hne : v ≠ unitState) : Uniform.change b β γ p k v < 0 := by
  have hy := Equal.y_pos γ hv.2
  have hz := hv.2.2
  have hc := cap w hv.1 hy hz hbox.1 hbox.2
  obtain ⟨hr,hr'⟩ := remainder_sign w.hβ w.hβ' w.hg w.hp w.hexp hy hz
  apply div_neg_of_neg_of_pos _ (dpos w.hβ w.hβ' p hy hz)
  apply neg_neg_of_pos
  by_cases hn : Equal.y γ v ≠ 1 ∨ Uniform.offset b γ k v ≠ 0
  · have hu : γ ≤ 1 := by linarith only [w.hp,w.hexp]
    exact add_pos_of_pos_of_nonneg
      (mul_pos (div_pos w.hb w.hk) (dissipation w.hg hu w.hk₁ w.hk hy hc hn))
      (mul_nonneg w.hβ.le hr)
  · push Not at hn
    have hnz : v.2.2 ≠ 1 := by
      intro he
      have hw' := Equal.eq_y w.hg hv.2
      unfold Equal.Y Equal.Z at hw'
      rw [hn.1,he,one_rpow,one_mul] at hw'
      have hs : Equal.S b γ v = 0 :=
        neg_eq_zero.mp ((div_eq_zero_iff.mp hn.2).resolve_right (div_pos w.hb w.hk).ne')
      unfold Equal.S at hs
      rw [hn.1,sub_self,mul_zero,add_zero] at hs
      exact hne (Prod.ext (sub_eq_zero.mp hs) (Prod.ext hw'.symm he))
    simpa [Uniform.cost,hn.1,hn.2,A,G,Uniform.J_zero,Uniform.j_zero] using mul_pos w.hβ (hr' hnz)


lemma path_region (o : Orbit a b β γ p q) :
    StrictEnergy.Path Slower.region (Uniform.value a b β γ p k) (Uniform.change b β γ p k) q := by
  have stay : ∀ t ≥ 0, q t ∈ Slower.region := fun t ht => ⟨(o.pos t ht).1.le, (o.pos t ht).2⟩
  exact ⟨stay, (Uniform.value_cont a b γ p k w.hβ w.hβ' w.hg).comp o.cont (fun t ht => stay t ht),
    fun _ ht => Uniform.deriv o w.ha₀ w.hb w.hk w.hka w.hβ w.hβ' w.hg ht⟩

lemma decreases (o : Orbit a b β γ p q) (hi : Inside b γ T L N M (q 0)) :
    AntitoneOn (fun t => Uniform.value a b β γ p k (q t)) (Ici 0) := by
  have H := w.path_region o
  apply antitoneOn_of_hasDerivWithinAt_nonpos (f' := fun t => Uniform.change b β γ p k (q t))
    (convex_Ici _) H.cont
  · intro t ht
    rw [interior_Ici] at ht
    exact (H.change t ht).hasDerivWithinAt
  · intro t ht
    rw [interior_Ici] at ht
    by_cases he : q t = unitState
    · rw [he, Uniform.change_zero]
    · exact (w.change_neg _ (H.domain t (le_of_lt (mem_Ioi.mp ht))) (w.small o hi _ (mem_Ioi.mp ht).le) he).le

lemma certificate {K : Set Triple} (hK : IsCompact K) (he : unitState ∈ K)
    (hsub : K ⊆ Slower.region) (hbox : K ⊆ box γ M) :
    StrictEnergy.Certificate K unitState (Uniform.value a b β γ p k) (Uniform.change b β γ p k) := by
  have hp' : p < 1 := by linarith only [w.hg,w.hexp]
  exact ⟨he, (Uniform.value_cont a b γ p k w.hβ w.hβ' w.hg).mono hsub,
    (Uniform.change_cont b γ p k w.hβ w.hβ' w.hg).mono hsub, Uniform.value_zero _ _ _ _ _ _, Uniform.change_zero _ _ _ _ _,
    fun _ hv => Uniform.value_pos w.ha₀ w.hb w.hβ w.hβ' w.hg hp' w.hk (hsub hv),
    fun _ hv => w.change_neg _ (hsub hv) (hbox hv),
    fun _ => ⟨K,hK,Subset.rfl,fun _ hv _ => hv⟩⟩

lemma trapped {l u : ℝ} (hl : 0 < l) :
    ∃ K : Set Triple,
      StrictEnergy.Certificate K unitState (Uniform.value a b β γ p k) (Uniform.change b β γ p k) ∧
      ∀ q, Orbit a b β γ p q → q 0 ∈ start a b β γ p k T L N M l u →
        StrictEnergy.Path K (Uniform.value a b β γ p k) (Uniform.change b β γ p k) q := by
  let L₀ := min l (exp (-(u*γ)-1))
  let U₀ := max u (2*(u*γ+log 2))
  let N₀ := max u ((a+b)/a)
  have hl₀ : 0 < L₀ := lt_min hl (exp_pos _)
  have hn : a+b ≤ a*N₀ := by
    rw [mul_comm]
    exact (div_le_iff₀ w.ha₀).mp (le_max_right _ _)
  obtain ⟨K,hK,hsub,htrap⟩ := Slower.trap (U := U₀) (N := N₀) w.hb w.hg hl₀
  have he : unitState ∈ Slower.region := ⟨zero_le_one,one_pos,one_pos⟩
  have hu : unitState ∈ box γ M := by
    have hm := (w.hN.trans w.hNM).le
    change Equal.y γ unitState ≤ M ∧ unitState.2.2 ≤ M
    simpa only [Equal.y, unitState, one_rpow, one_mul] using And.intro hm hm
  refine ⟨insert unitState (K ∩ box γ M),
    w.certificate ((hK.inter_right (closed_box w.hg M)).insert _) (mem_insert _ _)
      (insert_subset he (inter_subset_left.trans hsub)) (insert_subset hu inter_subset_right), ?_⟩
  rintro q o ⟨hi,hv,hs,hz,hz'⟩
  have H := w.path_region o
  have hp' : p < 1 := by linarith only [w.hg,w.hexp]
  have hY : ∀ t ≥ 0, L₀ ≤ Equal.Y γ (q t) ∧ Equal.Y γ (q t) ≤ U₀ := by
    intro t ht
    have ht' := w.decreases o hi (mem_Ici.mpr (le_refl _)) (mem_Ici.mpr ht) ht
    have hlo := Uniform.value_lower w.ha₀ w.hb w.hβ w.hβ' w.hg hp' w.hk (H.domain t ht)
    have hy := Equal.y_pos γ (v := q t) (o.pos t ht).2
    have hk := L_box (u := Equal.Y γ (q t)) (rpow_pos_of_pos hy γ)
      ((div_le_iff₀ w.hg).mp (hlo.trans (ht'.trans hv.le)))
    exact ⟨(min_le_right _ _).trans hk.1,hk.2.trans (le_max_right _ _)⟩
  have hZ := o.keep_Z w.hg ((min_le_left _ _).trans_lt hz) (hz'.trans_le (le_max_left _ _)) hY
  have hN := Slower.keep_sum (o.rates w.hβ w.hβ') w.ha w.hb hn (hs.trans_le (le_max_left _ _))
  refine ⟨?_, H.cont,H.change⟩
  intro t ht
  exact mem_insert_of_mem _ ⟨htrap _ (H.domain t ht) (hN t ht) (hY t ht).1 (hY t ht).2
    (hZ t ht).1 (hZ t ht).2,w.small o hi t ht⟩

#print axioms trapped
end Hyp
end
end ReducedModel.Box
