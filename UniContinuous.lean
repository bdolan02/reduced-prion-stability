import UniDefs

/- Continuity and positivity for the energy with a signed sum coordinate. -/
namespace ReducedModel.Uniform
open Real Set Recip

lemma value_cont {β : ℝ} (a b γ p k : ℝ) (hβ : 0 < β) (hβ' : β < 1) (hg : 0 < γ) :
    ContinuousOn (value a b β γ p k) Slower.region := by
  intro v hv
  have hd := hv.2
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
  have cF : ContinuousAt (offset b γ k) v := (Equal.S_at b γ hd).neg.div_const (b/k)
  have cJ := (J_deriv hg (offset b γ k v)).continuousAt.comp cF
  have cS := cJ.div cD (dpos hβ hβ' p hy hd.2).ne'
  have cY := (cL.comp (Equal.Y_at γ hd)).div_const γ
  exact ((cY.add (cS.const_mul ((b/k)/a))).add (cI.const_mul (β/γ))).continuousWithinAt

lemma change_cont {β : ℝ} (b γ p k : ℝ) (hβ : 0 < β) (hβ' : β < 1) (hg : 0 < γ) :
    ContinuousOn (change b β γ p k) Slower.region := by
  intro v hv
  have hd := hv.2
  have hy := Equal.y_pos γ hd
  have hZ : 0 < Equal.Z γ v := rpow_pos_of_pos hd.2 _
  have hD := (dpos hβ hβ' p hy hd.2).ne'
  have hD₁ := (d₁pos hβ hβ' p hd.2).ne'
  have cy := Equal.y_at γ hd
  have cY := Equal.Y_at γ hd
  have cZ := Equal.Z_at γ hd
  have cF : ContinuousAt (offset b γ k) v := (Equal.S_at b γ hd).neg.div_const (b/k)
  have cJ := (J_deriv hg (offset b γ k v)).continuousAt.comp cF
  have cj := (j_cont hg).continuousAt.comp cF
  have cr₁ : ContinuousAt (fun u : Triple => u.2.2 ^ (1-p)) v :=
    continuousAt_snd.snd.rpow_const (Or.inl hd.2.ne')
  have cr := (cy.rpow_const (p := p) (Or.inl hy.ne')).mul cr₁
  have cD := (cr.const_mul β).const_add (1-β)
  have cD₁ := (cr₁.const_mul β).const_add (1-β)
  have cGy := cY.sub_const 1
  have cA := cGy.mul (cy.sub_const 1)
  have cP := continuousAt_fst.div cD hD
  have cW := cY.div cZ hZ.ne'
  have cC := ((cr.const_mul β).div cD hD).mul
    (((cP.const_sub 1).const_mul p).add ((cW.const_sub 1).const_mul (1-p)))
  have cR := (((cr.sub cr₁).mul cGy).div cD₁ hD₁).add
    (((cD.div cD₁ hD₁).mul (cr₁.sub_const 1)).mul (cZ.sub_const 1))
  have cT := ((cA.const_mul k).add (cF.mul cGy)).sub ((cy.sub_const 1).mul cj)
  have cQ := (cT.add (cF.mul cj)).sub ((cC.mul_const (1+1/k)).mul cJ)
  have cLoss := (cQ.const_mul (b/k)).add (cR.const_mul β)
  apply ContinuousAt.continuousWithinAt
  exact cLoss.neg.div cD hD

lemma J_nonneg {γ : ℝ} (hg : 0 < γ) (F : ℝ) : 0 ≤ J γ F := by
  by_cases he : F = 0
  · rw [he,J_zero]
  · exact (J_pos hg he).le

lemma value_lower {a b β γ p k : ℝ} (ha : 0 < a) (hb : 0 < b) (hβ : 0 < β)
    (hβ' : β < 1) (hg : 0 < γ) (hp' : p < 1) (hm : 0 < k)
    {v : Triple} (hv : v ∈ Slower.region) :
    L (Equal.Y γ v)/γ ≤ value a b β γ p k v := by
  have hk := div_pos (div_pos hb hm) ha
  have hd := dpos hβ hβ' p (Equal.y_pos γ hv.2) hv.2.2
  have hZ : 0 < Equal.Z γ v := rpow_pos_of_pos hv.2.2 _
  have hi := Equal.primitive_nonneg (sub_pos.mpr hβ') (sub_lt_self 1 hβ)
    (div_pos (sub_pos.mpr hp') hg) hZ
  exact le_add_of_le_of_nonneg
    (le_add_of_nonneg_right (mul_nonneg hk.le (div_nonneg (J_nonneg hg _) hd.le)))
    (mul_nonneg (div_pos hβ hg).le hi)

lemma value_pos {a b β γ p k : ℝ} (ha : 0 < a) (hb : 0 < b) (hβ : 0 < β)
    (hβ' : β < 1) (hg : 0 < γ) (hp' : p < 1) (hm : 0 < k)
    {v : Triple} (hv : v ∈ Slower.region) (hne : v ≠ unitState) :
    0 < value a b β γ p k v := by
  have hk := div_pos (div_pos hb hm) ha
  have hs := div_pos (sub_pos.mpr hp') hg
  have hd := dpos hβ hβ' p (Equal.y_pos γ hv.2) hv.2.2
  have hY : 0 < Equal.Y γ v := rpow_pos_of_pos (Equal.y_pos γ hv.2) _
  have hZ : 0 < Equal.Z γ v := rpow_pos_of_pos hv.2.2 _
  have hL := div_nonneg (L_nonneg hY) hg.le
  by_cases hy : Equal.Y γ v = 1
  · by_cases hz : Equal.Z γ v = 1
    · have hS : Equal.S b γ v ≠ 0 := by
        intro heq
        apply hne
        have he := Equal.unpack_state b hg hv.2
        rw [hy,hz,heq] at he
        simpa [Equal.unpack, unitState] using he.symm
      have hi := Equal.primitive_nonneg (sub_pos.mpr hβ') (sub_lt_self 1 hβ) hs hZ
      exact add_pos_of_pos_of_nonneg (add_pos_of_nonneg_of_pos hL
        (mul_pos hk (div_pos (J_pos hg (div_ne_zero (neg_ne_zero.mpr hS) (div_pos hb hm).ne')) hd)))
        (mul_nonneg (div_pos hβ hg).le hi)
    · exact add_pos_of_nonneg_of_pos (add_nonneg hL (mul_nonneg hk.le
        (div_nonneg (J_nonneg hg _) hd.le)))
        (mul_pos (div_pos hβ hg) (prim_pos hβ hβ' hs hZ hz))
  · exact (div_pos (L_pos hY hy) hg).trans_le (value_lower ha hb hβ hβ' hg hp' hm hv)

lemma value_zero (a b β γ p k : ℝ) : value a b β γ p k unitState = 0 := by
  simp [value, offset, J_zero, unitState, Equal.Y, Equal.Z, Equal.y, Equal.S, L, Equal.primitive_one]

#print axioms value_cont
#print axioms change_cont
#print axioms value_lower
#print axioms value_pos
#print axioms value_zero
end ReducedModel.Uniform
