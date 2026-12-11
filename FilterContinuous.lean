import FilterPositive
import FilterState

/-! Continuity and strict positivity on the region used for the filter estimate. -/
namespace ReducedModel.Recip
open Real Set

private lemma filt_H_at {a b γ : ℝ} {v : Triple} (hv : v ∈ region a b γ) :
    ContinuousAt (fun u => H γ (filt a b γ u)) v := by
  have cf := filt_at a b γ hv.2.1
  have cG := (cf.rpow_const (p := γ) (Or.inl hv.2.2.1.ne')).sub_const 1
  exact ((cf.mul cG).sub ((cf.sub_const 1).const_mul γ)).div_const (1+γ)

lemma value_cont {β : ℝ} (a b γ p : ℝ) (hβ : 0 < β) (hβ' : β < 1) :
    ContinuousOn (value a b β γ p) (region a b γ) := by
  intro v hv
  have hd := hv.2.1
  have hy := Equal.y_pos γ hd
  have hY : 0 < Equal.Y γ v := rpow_pos_of_pos hy _
  have hZ : 0 < Equal.Z γ v := rpow_pos_of_pos hd.2 _
  have cL : ContinuousAt L (Equal.Y γ v) :=
    (continuousAt_id.sub_const 1).sub (continuousAt_log hY.ne')
  have cI := (Equal.primitive_deriv (s := (1-p)/γ) (sub_pos.mpr hβ')
    (sub_lt_self 1 hβ) hZ).continuousAt.comp (Equal.Z_at γ hd)
  have cr₁ : ContinuousAt (fun u : Triple => u.2.2 ^ (1-p)) v :=
    continuousAt_snd.snd.rpow_const (Or.inl hd.2.ne')
  have cr := ((Equal.y_at γ hd).rpow_const (p := p) (Or.inl hy.ne')).mul cr₁
  have cD := (cr.const_mul β).const_add (1-β)
  have cH := (filt_H_at hv).div cD (dpos hβ hβ' p hy hd.2).ne'
  have cY := (cL.comp (Equal.Y_at γ hd)).div_const γ
  exact ((cY.add (cH.const_mul ((a-1)*(b/a)/a))).add (cI.const_mul (β/γ))).continuousWithinAt

lemma change_cont {β : ℝ} (a b γ p : ℝ) (hβ : 0 < β) (hβ' : β < 1) :
    ContinuousOn (change a b β γ p) (region a b γ) := by
  intro v hv
  have hd := hv.2.1
  have hy := Equal.y_pos γ hd
  have hZ : 0 < Equal.Z γ v := rpow_pos_of_pos hd.2 _
  have hD := (dpos hβ hβ' p hy hd.2).ne'
  have hD₁ := (d₁pos hβ hβ' p hd.2).ne'
  have cy := Equal.y_at γ hd
  have cY := Equal.Y_at γ hd
  have cZ := Equal.Z_at γ hd
  have cf := filt_at a b γ hd
  have cr₁ : ContinuousAt (fun u : Triple => u.2.2 ^ (1-p)) v :=
    continuousAt_snd.snd.rpow_const (Or.inl hd.2.ne')
  have cr := (cy.rpow_const (p := p) (Or.inl hy.ne')).mul cr₁
  have cD := (cr.const_mul β).const_add (1-β)
  have cD₁ := (cr₁.const_mul β).const_add (1-β)
  have cGy := cY.sub_const 1
  have cGf := (cf.rpow_const (p := γ) (Or.inl hv.2.2.1.ne')).sub_const 1
  have cA := cGy.mul (cy.sub_const 1)
  have cB := (cGy.sub cGf).mul (cy.sub cf)
  have cP := continuousAt_fst.div cD hD
  have cW := cY.div cZ hZ.ne'
  have cC := ((cr.const_mul β).div cD hD).mul
    (((cP.const_sub 1).const_mul p).add ((cW.const_sub 1).const_mul (1-p)))
  have cR := (((cr.sub cr₁).mul cGy).div cD₁ hD₁).add
    (((cD.div cD₁ hD₁).mul (cr₁.sub_const 1)).mul (cZ.sub_const 1))
  have cT := (cA.add (cB.const_mul (a-1))).sub
    ((cC.const_mul ((a-1)/a)).mul (filt_H_at hv))
  have cLoss := (cT.const_mul (b/a)).add (cR.const_mul β)
  apply ContinuousAt.continuousWithinAt
  exact cLoss.neg.div cD hD

lemma value_lower {a b β γ p : ℝ} (ha : 1 < a) (hb : 0 < b) (hβ : 0 < β)
    (hβ' : β < 1) (hg : 0 < γ) (hp' : p < 1) {v : Triple} (hv : v ∈ region a b γ) :
    L (Equal.Y γ v)/γ ≤ value a b β γ p v := by
  have ha' := one_pos.trans ha
  have hk := div_pos (mul_pos (sub_pos.mpr ha) (div_pos hb ha')) ha'
  have hd := dpos hβ hβ' p (Equal.y_pos γ hv.2.1) hv.2.1.2
  have hZ : 0 < Equal.Z γ v := rpow_pos_of_pos hv.2.1.2 _
  have hi := Equal.primitive_nonneg (sub_pos.mpr hβ') (sub_lt_self 1 hβ)
    (div_pos (sub_pos.mpr hp') hg) hZ
  exact le_add_of_le_of_nonneg
    (le_add_of_nonneg_right (mul_nonneg hk.le (div_nonneg (H_nonneg hg hv.2.2.1) hd.le)))
    (mul_nonneg (div_pos hβ hg).le hi)

lemma value_pos {a b β γ p : ℝ} (ha : 1 < a) (hb : 0 < b) (hβ : 0 < β)
    (hβ' : β < 1) (hg : 0 < γ) (hp' : p < 1) {v : Triple} (hv : v ∈ region a b γ)
    (hne : v ≠ unitState) : 0 < value a b β γ p v := by
  have ha' := one_pos.trans ha
  have hk := mul_pos (sub_pos.mpr ha) (div_pos hb ha')
  have hs := div_pos (sub_pos.mpr hp') hg
  have hd := dpos hβ hβ' p (Equal.y_pos γ hv.2.1) hv.2.1.2
  have hY : 0 < Equal.Y γ v := rpow_pos_of_pos (Equal.y_pos γ hv.2.1) _
  have hZ : 0 < Equal.Z γ v := rpow_pos_of_pos hv.2.1.2 _
  have hL := div_nonneg (L_nonneg hY) hg.le
  by_cases hy : Equal.Y γ v = 1
  · by_cases hz : Equal.Z γ v = 1
    · have hf : filt a b γ v ≠ 1 := by
        intro hf
        have hS : Equal.S b γ v = 0 := by
          unfold filt at hf
          exact (div_eq_zero_iff.mp (show Equal.S b γ v / ((a-1)*(b/a)) = 0 by
            linarith only [hf])).resolve_right hk.ne'
        apply hne
        have he := Equal.unpack_state b hg hv.2.1
        rw [hy,hz,hS] at he
        simpa [Equal.unpack, unitState] using he.symm
      have hI := Equal.primitive_nonneg (sub_pos.mpr hβ') (sub_lt_self 1 hβ) hs hZ
      exact add_pos_of_pos_of_nonneg (add_pos_of_nonneg_of_pos hL
        (mul_pos (div_pos hk ha') (div_pos (H_pos hg hv.2.2.1 hf) hd)))
        (mul_nonneg (div_pos hβ hg).le hI)
    · exact add_pos_of_nonneg_of_pos (add_nonneg hL (mul_nonneg (div_pos hk ha').le
        (div_nonneg (H_nonneg hg hv.2.2.1) hd.le)))
        (mul_pos (div_pos hβ hg) (prim_pos hβ hβ' hs hZ hz))
  · exact (div_pos (L_pos hY hy) hg).trans_le (value_lower ha hb hβ hβ' hg hp' hv)

lemma value_zero (a b β γ p : ℝ) : value a b β γ p unitState = 0 := by
  simp [value, unitState, Equal.Y, Equal.Z, Equal.y, filt, Equal.S, H, G, L, Equal.primitive_one]

#print axioms value_cont
#print axioms change_cont
#print axioms value_lower
#print axioms value_pos
#print axioms value_zero
end ReducedModel.Recip
