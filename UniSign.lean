import UniBudget

namespace ReducedModel.Uniform
open Real Recip

theorem Hyp.change_neg {a b β γ p k : ℝ} (hw : Hyp a b β γ p k)
    (v : Triple) (hv : v ∈ Slower.region) (hne : v ≠ unitState) :
    change b β γ p k v < 0 := by
  have hy := Equal.y_pos γ hv.2
  have hz := hv.2.2
  have hc := coeff_lt_one (γ := γ) hw.hβ hw.hβ' hw.hp (hw.hg.trans_le hw.hexp).le hv.1 hy hz
  obtain ⟨hr,hr'⟩ := remainder_sign hw.hβ hw.hβ' hw.hg hw.hp hw.hexp hy hz
  apply div_neg_of_neg_of_pos _ (dpos hw.hβ hw.hβ' p hy hz)
  apply neg_neg_of_pos
  by_cases hn : Equal.y γ v ≠ 1 ∨ offset b γ k v ≠ 0
  · have hu : γ ≤ 1 := by linarith only [hw.hp,hw.hexp]
    exact add_pos_of_pos_of_nonneg
      (mul_pos (div_pos hw.hb hw.hk) (strict_cost hw.hg hu hw.hk hw.hk₁ hy hc hn))
      (mul_nonneg hw.hβ.le hr)
  · push Not at hn
    have hnz : v.2.2 ≠ 1 := by
      intro he
      have hw' := Equal.eq_y hw.hg hv.2
      unfold Equal.Y Equal.Z at hw'
      rw [hn.1,he,one_rpow,one_mul] at hw'
      have hs : Equal.S b γ v = 0 :=
        neg_eq_zero.mp ((div_eq_zero_iff.mp hn.2).resolve_right (div_pos hw.hb hw.hk).ne')
      unfold Equal.S at hs
      rw [hn.1,sub_self,mul_zero,add_zero] at hs
      exact hne (Prod.ext (sub_eq_zero.mp hs) (Prod.ext hw'.symm he))
    simpa [cost,hn.1,hn.2,A,G,J_zero,j_zero] using mul_pos hw.hβ (hr' hnz)

lemma change_zero (b β γ p k : ℝ) : change b β γ p k unitState = 0 := by
  simp [change,cost,offset,J_zero,j_zero,A,G,R,r,Equal.S,Equal.y,unitState]

#print axioms Hyp.change_neg
#print axioms change_zero
end ReducedModel.Uniform
