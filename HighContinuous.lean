import HighDefs

/- Continuity in the state variables. The exponents are fixed parameters. -/
namespace ReducedModel.High
open Real
noncomputable section

variable {β p : ℝ} {v : Triple}

lemma y_at (γ : ℝ) (hv : v ∈ orthant) : ContinuousAt (y γ) v := by
  have hw : ContinuousAt (fun q : Triple => q.2.1) v := continuous_snd.fst.continuousAt
  exact continuous_snd.snd.continuousAt.mul (hw.rpow_const (Or.inl hv.2.1.ne'))

lemma r_at (γ p : ℝ) (hv : v ∈ orthant) : ContinuousAt (r γ p) v := by
  have hw : ContinuousAt (fun q : Triple => q.2.1) v := continuous_snd.fst.continuousAt
  exact continuous_snd.snd.continuousAt.mul (hw.rpow_const (Or.inl hv.2.1.ne'))

lemma r_positive (γ p : ℝ) (hv : v ∈ orthant) : 0 < r γ p v :=
  mul_pos hv.2.2 (rpow_pos_of_pos hv.2.1 _)

lemma d_at (β γ p : ℝ) (hv : v ∈ orthant) :
    ContinuousAt (d β γ p) v :=
  (((r_at γ p hv).sub_const 1).const_mul β).const_add 1

lemma d_positive (hβ : 0 ≤ β) (hβ' : β < 1) (γ p : ℝ) (hv : v ∈ orthant) :
    0 < d β γ p v := by
  unfold d Above.D
  linarith only [hβ', mul_nonneg hβ (r_positive γ p hv).le]

lemma speed_at (hβ : 0 ≤ β) (hβ' : β < 1) (γ p : ℝ) (hv : v ∈ orthant) :
    ContinuousAt (speedX β γ p) v :=
  continuous_fst.continuousAt.div (d_at β γ p hv) (d_positive hβ hβ' γ p hv).ne'

lemma L_at {f : Triple → ℝ} (hf : ContinuousAt f v) (h : 0 < f v) :
    ContinuousAt (fun q => Above.L (f q)) v :=
  (hf.sub_const 1).sub (hf.log h.ne')

lemma cost_cont (a b : ℝ) (hβ : 0 ≤ β) (hβ' : β < 1) (γ : ℝ) (hp : 1 ≤ p) :
    ContinuousOn (cost a b β γ p) orthant := by
  intro v hv
  have hw : ContinuousAt (fun q : Triple => q.2.1) v := continuous_snd.fst.continuousAt
  have hz : ContinuousAt (fun q : Triple => q.2.2) v := continuous_snd.snd.continuousAt
  have hy : 0 < y γ v := mul_pos hv.2.2 (rpow_pos_of_pos hv.2.1 _)
  have hr := r_positive γ p hv
  have hP : 0 < speedX β γ p v := div_pos hv.1 (d_positive hβ hβ' γ p hv)
  have hj := (Above.derivJ (k := γ/p) hp (div_pos hr hv.2.2)).continuousAt.comp
    (f := fun q : Triple => r γ p q / q.2.2) ((r_at γ p hv).div hz hv.2.2.ne')
  have hinv := (continuousAt_const (y := (1 : ℝ))).div hw hv.2.1.ne'
  have h₁ := (d_at β γ p hv).mul (L_at (speed_at hβ hβ' γ p hv) hP)
  have h₂ := (L_at (y_at γ hv) hy).const_mul b
  have h₃ := ((L_at (r_at γ p hv) hr).add ((L_at hz hv.2.2).const_mul (p-1))).const_mul
    (a*β/p)
  have h₄ := (hz.mul hj).const_mul β
  have h₅ := (L_at hinv (div_pos one_pos hv.2.1)).const_mul ((a+b)/(2*γ))
  exact ((((h₁.add h₂).add h₃).add h₄).add h₅).continuousWithinAt

lemma change_cont (a b : ℝ) (hβ : 0 ≤ β) (hβ' : β < 1) (γ : ℝ) (hp : 1 ≤ p) :
    ContinuousOn (change a b β γ p) orthant := by
  intro v hv
  have hw : ContinuousAt (fun q : Triple => q.2.1) v := continuous_snd.fst.continuousAt
  have hz : ContinuousAt (fun q : Triple => q.2.2) v := continuous_snd.snd.continuousAt
  have hr := r_at γ p hv
  have hP := speed_at hβ hβ' γ p hv
  have hP' : 0 < speedX β γ p v := div_pos hv.1 (d_positive hβ hβ' γ p hv)
  have ht := hr.div hz hv.2.2.ne'
  have ht' := div_pos (r_positive γ p hv) hv.2.2
  have hW := ht.rpow_const (p := γ/p) (Or.inl ht'.ne')
  have hV := ((hW.const_mul (p-1)).const_add 1).div_const p
  have hg := hV.log (Above.vpos hp (rpow_pos_of_pos ht' (γ/p))).ne'
  have hj := (Above.derivJ (k := γ/p) hp ht').continuousAt.comp
    (f := fun q : Triple => r γ p q / q.2.2) ht
  have hi := (ht.mul hg).sub hj
  have h₁ := (((hP.sub_const 1).pow 2).const_mul (a+b)).div hP hP'.ne'
  have h₂ := (hr.const_mul (β*p)).mul ((hP.sub hV).mul ((hP.log hP'.ne').sub hg))
  have h₃ := ((hr.sub hz).mul (hW.sub_const 1)).const_mul (a*β*(p-1)/p)
  have h₄ := (hz.const_mul β).mul ((hW.sub_const 1).mul hi)
  have h₅ := (((hw.sub_const 1).div hw hv.2.1.ne').mul (hP.sub hw)).const_mul ((a+b)/2)
  apply ContinuousAt.continuousWithinAt
  exact ((((h₁.add h₂).add h₃).add h₄).neg).add h₅

lemma aux_cont (β γ p : ℝ) : ContinuousOn (aux β γ p) orthant := by
  intro v hv
  have hx : ContinuousAt (fun q : Triple => q.1) v := continuous_fst.continuousAt
  exact ((hx.sub (d_at β γ p hv)).mul ((y_at γ hv).sub_const 1)).continuousWithinAt

lemma auxRate_cont (a b : ℝ) (hβ : 0 ≤ β) (hβ' : β < 1) (γ p : ℝ) :
    ContinuousOn (auxRate a b β γ p) orthant := by
  intro v hv
  have hx : ContinuousAt (fun q : Triple => q.1) v := continuous_fst.continuousAt
  have hz : ContinuousAt (fun q : Triple => q.2.2) v := continuous_snd.snd.continuousAt
  have hr := r_at γ p hv
  have hy := y_at γ hv
  have hd := d_at β γ p hv
  have hP := speed_at hβ hβ' γ p hv
  have ht := hr.div hz hv.2.2.ne'
  have hW := ht.rpow_const (p := γ/p) (Or.inl (div_pos (r_positive γ p hv) hv.2.2).ne')
  have hV := ((hW.const_mul (p-1)).const_add 1).div_const p
  have hX := (((hd.const_mul a).add (hy.const_mul b)).mul hP).const_sub (a+b)
  have hR := (hr.const_mul p).mul (hP.sub hV)
  have h₁ := (hX.sub (hR.const_mul β)).mul (hy.sub_const 1)
  have h₂ := (hx.sub hd).mul (hy.mul (hP.sub_const 1))
  apply ContinuousAt.continuousWithinAt
  exact h₁.add h₂

#print axioms cost_cont
#print axioms change_cont
#print axioms aux_cont
#print axioms auxRate_cont
end
end ReducedModel.High
