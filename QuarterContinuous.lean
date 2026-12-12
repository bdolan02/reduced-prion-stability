import QuarterDerivative

/- The product of the piecewise coefficient and the saturating term is
continuous because the latter vanishes at the transition. -/
namespace ReducedModel.Quarter.Hyp
open Real Recip Set

private lemma factored_cont {γ z : ℝ} {f : ℝ → ℝ}
    (hc : ContinuousAt f z) (hf : f 1 = 0) :
    ContinuousAt (fun u => factor γ u * f u) z := by
  have hl (h : z ≤ 1) : ContinuousWithinAt (fun u => factor γ u * f u) (Iic 1) z := by
    refine (hc.const_mul (1/(4*γ))).continuousWithinAt.congr_of_mem ?_ h
    intro u hu
    rw [factor, if_pos (show u ≤ 1 from hu)]
  have hr (h : 1 ≤ z) : ContinuousWithinAt (fun u => factor γ u * f u) (Ici 1) z := by
    refine hc.continuousWithinAt.congr_of_mem ?_ h
    intro u hu
    rcases (show 1 ≤ u from hu).eq_or_lt with he | he
    · rw [← he, hf, mul_zero]
    · rw [factor, if_neg he.not_ge, one_mul]
  rcases lt_trichotomy z 1 with hz | hz | hz
  · exact (hl hz.le).continuousAt (Iic_mem_nhds hz)
  · have h := (hl hz.le).union (hr hz.ge)
    rw [Iic_union_Ici, continuousWithinAt_univ] at h
    exact h
  · exact (hr hz.le).continuousAt (Ici_mem_nhds hz)

lemma value_zero (a b β γ p : ℝ) : value a b β γ p unitState = 0 := by
  simp [value, correction, signed, Equal.y, unitState, L, rt_one, Equal.primitive_one]

lemma change_zero (a b β γ p : ℝ) : change a b β γ p unitState = 0 := by
  simp [change, loss, g, currentJ, signed, Equal.y, unitState, rt_one]

variable {a b β γ p : ℝ} (w : Hyp a b β γ p)
include w

lemma value_cont : ContinuousOn (value a b β γ p) Slower.region := by
  intro v hv
  have hy := Equal.y_pos γ hv.2
  have cy := Equal.y_at γ hv.2
  have cz : ContinuousAt (fun u : Triple => u.2.2) v := continuousAt_snd.snd
  have cL : ∀ {s : ℝ}, 0 < s → ContinuousAt L s :=
    fun {_} hs => (continuousAt_id.sub_const 1).sub (continuousAt_log hs.ne')
  have ct : ContinuousAt (fun u => rt (Equal.y γ u)) v := cy.rpow_const (Or.inl hy.ne')
  have cS : ContinuousAt (fun u => signed b u.1 (Equal.y γ u)) v :=
    (continuousAt_fst.const_sub 1).sub ((cy.sub_const 1).const_mul b)
  have c₁ := (((cL hy).comp cy).div_const 2).add (((cL (rt_pos hy)).comp (f := fun u => rt (Equal.y γ u)) ct).const_mul 2)
  have c₂ := ((cS.pow 2).const_mul (3/4)).div_const (2*a*ell a b)
  have c₃ := ((w.correction_deriv hv.2.2).continuousAt.comp (f := fun u : Triple => u.2.2) cz).const_mul (6/5)
  exact ((c₁.add c₂).add c₃).continuousWithinAt

lemma change_cont : ContinuousOn (change a b β γ p) Slower.region := by
  intro v hv
  have hy := Equal.y_pos γ hv.2
  have hz := hv.2.2
  have hZ : 0 < Equal.Z γ v := rpow_pos_of_pos hz _
  have cy := Equal.y_at γ hv.2
  have cz : ContinuousAt (fun u : Triple => u.2.2) v := continuousAt_snd.snd
  have ct : ContinuousAt (fun u => rt (Equal.y γ u)) v := cy.rpow_const (Or.inl hy.ne')
  have cv : ContinuousAt (fun u : Triple => rt u.2.2) v := cz.rpow_const (Or.inl hz.ne')
  have cg : ContinuousAt (fun u => g (rt (Equal.y γ u))) v :=
    (((ct.pow 4).sub_const 1).add (ct.sub_const 1)).div_const 2
  have cS : ContinuousAt (fun u => signed b u.1 (Equal.y γ u)) v :=
    (continuousAt_fst.const_sub 1).sub ((cy.sub_const 1).const_mul b)
  have cr := (cy.rpow_const (p := p) (Or.inl hy.ne')).mul
    (cz.rpow_const (p := 1-p) (Or.inl hz.ne'))
  have cD := (cr.const_mul β).const_add (1-β)
  have cP := continuousAt_fst.div cD (dpos w.hβ w.hβ' p hy hz).ne'
  have c₁ := cg.mul (cP.const_sub 1)
  have c₂ := (((cS.pow 2).div_const (ell a b)).sub (cS.mul (cy.sub_const 1))).const_mul (3/4)
  have cD₁ : ContinuousAt (D₁ β p) v.2.2 :=
    ((continuousAt_id.rpow_const (p := 1-p) (Or.inl hz.ne')).const_mul β).const_add (1-β)
  have cL := ((continuousAt_const (y := (1 : ℝ))).div cD₁ (d₁pos w.hβ w.hβ' p hz).ne').const_sub 1
  have cF := (factored_cont (γ := γ) cL (by simp [D₁])).comp (f := fun u : Triple => u.2.2) cz
  have cW := ((Equal.Y_at γ hv.2).div (Equal.Z_at γ hv.2) hZ.ne').sub_const 1
  have c₃ : ContinuousAt (fun u : Triple => 6/5*(1-1/D₁ β p u.2.2)*
      currentJ γ (Equal.y γ u) u.2.2) v := by
    have he : (fun u : Triple => 6/5*(1-1/D₁ β p u.2.2)*currentJ γ (Equal.y γ u) u.2.2) =
        (fun u => 6/5*(factor γ u.2.2*(1-1/D₁ β p u.2.2))*rt u.2.2*
          (Equal.Y γ u/Equal.Z γ u-1)) := by
      funext u
      unfold currentJ Equal.Y Equal.Z
      ring
    rw [he]
    exact ((cF.const_mul (6/5)).mul cv).mul cW
  exact ((c₁.add c₂).sub c₃).neg.continuousWithinAt

private lemma factor_pos (z : ℝ) : 0 < factor γ z := by
  unfold factor
  split
  · exact div_pos one_pos (mul_pos (by norm_num) w.hg)
  · exact one_pos

private lemma correction_nonneg {z : ℝ} (hz : 0 < z) : 0 ≤ correction β γ p z := by
  have hs : 0 < 4*(1-p) := mul_pos (by norm_num) (sub_pos.mpr w.hp')
  have hi := Equal.primitive_nonneg (sub_pos.mpr w.hβ') (sub_lt_self 1 w.hβ) hs (rt_pos hz)
  exact mul_nonneg (w.factor_pos z).le (mul_nonneg (mul_pos (by norm_num) w.hβ).le hi)

lemma value_bound {v : Triple} (hv : v ∈ Slower.region) :
    L (Equal.y γ v)/2 ≤ value a b β γ p v := by
  have hL := L_nonneg (rt_pos (Equal.y_pos γ hv.2))
  have hd := mul_pos (mul_pos two_pos w.ha₀) w.he
  exact le_add_of_le_of_nonneg (le_add_of_le_of_nonneg
    (le_add_of_nonneg_right (mul_nonneg two_pos.le hL))
    (div_nonneg (mul_nonneg (by norm_num) (sq_nonneg _)) hd.le))
    (mul_nonneg (by norm_num) (w.correction_nonneg hv.2.2))

lemma value_pos {v : Triple} (hv : v ∈ Slower.region) (hne : v ≠ unitState) :
    0 < value a b β γ p v := by
  have hy := Equal.y_pos γ hv.2
  have hz := hv.2.2
  have hd := mul_pos (mul_pos two_pos w.ha₀) w.he
  have hL := add_nonneg (div_nonneg (L_nonneg hy) two_pos.le)
    (mul_nonneg two_pos.le (L_nonneg (rt_pos hy)))
  by_cases he : Equal.y γ v = 1
  · by_cases he' : v.2.2 = 1
    · have hS : signed b v.1 (Equal.y γ v) ≠ 0 := by
        intro h
        rw [signed, he] at h
        have hx : v.1 = 1 := by linarith only [h]
        have hw := Equal.eq_y (v := v) w.hg hv.2
        simp only [Equal.Y, Equal.Z, he, he', one_rpow, one_mul] at hw
        exact hne (Prod.ext hx (Prod.ext hw.symm he'))
      exact add_pos_of_pos_of_nonneg (add_pos_of_nonneg_of_pos hL
        (div_pos (mul_pos (by norm_num) (sq_pos_of_ne_zero hS)) hd))
        (mul_nonneg (by norm_num) (w.correction_nonneg hz))
    · have hn : rt v.2.2 ≠ 1 := by
        intro h
        have hq := fourth hz
        rw [h, one_pow] at hq
        exact he' hq.symm
      have hs : 0 < 4*(1-p) := mul_pos (by norm_num) (sub_pos.mpr w.hp')
      have hi := prim_pos w.hβ w.hβ' hs (rt_pos hz) hn
      have hc : 0 < correction β γ p v.2.2 :=
        mul_pos (w.factor_pos _) (mul_pos (mul_pos (by norm_num) w.hβ) hi)
      exact add_pos_of_nonneg_of_pos (add_nonneg hL
        (div_nonneg (mul_nonneg (by norm_num) (sq_nonneg _)) hd.le))
        (mul_pos (by norm_num) hc)
  · exact (div_pos (L_pos hy he) two_pos).trans_le (w.value_bound hv)

#print axioms value_cont
#print axioms change_cont
#print axioms value_zero
#print axioms change_zero
#print axioms value_bound
#print axioms value_pos
end ReducedModel.Quarter.Hyp
