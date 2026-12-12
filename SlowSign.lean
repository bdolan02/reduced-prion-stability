import SlowBudget
import SlowSlope

/- Strict decrease everywhere in the enlarged domain, including x = 0. -/
namespace ReducedModel.Slower
open Real Recip

theorem Hyp.change_neg {a b β γ p m h : ℝ} (hw : Hyp a b β γ p m h)
    (v : Triple) (hv : v ∈ region) (hne : v ≠ unitState) :
    change a b β γ p m v < 0 := by
  have hy := Equal.y_pos γ hv.2
  have hz := hv.2.2
  have hc := coeff_lt_one (γ := γ) hw.hβ hw.hβ' hw.hp (hw.hg.trans_le hw.hexp).le hv.1 hy hz
  obtain ⟨hr,hr'⟩ := remainder_sign hw.hβ hw.hβ' hw.hg hw.hp hw.hexp hy hz
  apply div_neg_of_neg_of_pos _ (dpos hw.hβ hw.hβ' p hy hz)
  apply neg_neg_of_pos
  by_cases hs : Equal.S b γ v = 0
  · by_cases ht : Equal.y γ v = 1
    · have hnz : v.2.2 ≠ 1 := by
        intro he
        have hw' := Equal.eq_y hw.hg hv.2
        unfold Equal.Y Equal.Z at hw'
        rw [ht,he,one_rpow,one_mul] at hw'
        unfold Equal.S at hs
        rw [ht,sub_self,mul_zero,add_zero] at hs
        exact hne (Prod.ext (sub_eq_zero.mp hs) (Prod.ext hw'.symm he))
      simpa [loss,hs,ht,A,G] using mul_pos hw.hβ (hr' hnz)
    · simpa [loss,hs] using add_pos_of_pos_of_nonneg (mul_pos hw.hb (power_gap hy hw.hg ht))
        (mul_nonneg hw.hβ.le hr)
  · have ha : 0 ≤ A γ (Equal.y γ v) := by
      by_cases ht : Equal.y γ v = 1
      · simp [A,ht]
      · exact (power_gap hy hw.hg ht).le
    have hb : b*(Equal.y γ v-1) ≤ Equal.S b γ v+1 := by
      unfold Equal.S
      linarith only [hv.1]
    have hq := slope hw.hg hw.hgm hw.hm hw.hb hw.hh hw.hlo hw.hhi hy hb
    exact add_pos_of_pos_of_nonneg
      (square_budget hw.hb hw.hh ha (hw.toBound.dominates hw.hb hw.hg hc) hs hq)
      (mul_nonneg hw.hβ.le hr)

lemma change_zero (a b β γ p m : ℝ) : change a b β γ p m unitState = 0 := by
  simp [change, loss, A, G, R, r, Equal.S, Equal.y, unitState]

#print axioms Hyp.change_neg
#print axioms change_zero
end ReducedModel.Slower
