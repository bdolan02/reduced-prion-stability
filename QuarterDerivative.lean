import QuarterDefs

/- The coefficient of the last primitive changes at one. The primitive and
its derivative both vanish there, so the two one-sided derivatives agree. -/
namespace ReducedModel.Quarter.Hyp
open Real Recip Set

private lemma factored_deriv {γ z d : ℝ} {f : ℝ → ℝ}
    (hd : HasDerivAt f d z) (hf : f 1 = 0) (hzero : z = 1 → d = 0) :
    HasDerivAt (fun u => factor γ u * f u) (factor γ z*d) z := by
  have hl (h : z ≤ 1) : HasDerivWithinAt (fun u => factor γ u * f u)
      (factor γ z*d) (Iic 1) z := by
    rw [show factor γ z = 1/(4*γ) by rw [factor, if_pos h]]
    refine (hd.const_mul (1/(4*γ))).hasDerivWithinAt.congr_of_mem ?_ h
    intro u hu
    rw [factor, if_pos (show u ≤ 1 from hu)]
  have hr (h : 1 ≤ z) : HasDerivWithinAt (fun u => factor γ u * f u)
      (factor γ z*d) (Ici 1) z := by
    have he : factor γ z*d = d := by
      rcases h.eq_or_lt with he | he
      · rw [hzero he.symm, mul_zero]
      · rw [factor, if_neg he.not_ge, one_mul]
    rw [he]
    refine hd.hasDerivWithinAt.congr_of_mem ?_ h
    intro u hu
    rcases (show 1 ≤ u from hu).eq_or_lt with he | he
    · rw [← he, hf, mul_zero]
    · rw [factor, if_neg he.not_ge, one_mul]
  rcases lt_trichotomy z 1 with hz | hz | hz
  · exact (hl hz.le).hasDerivAt (Iic_mem_nhds hz)
  · have h := (hl hz.le).union (hr hz.ge)
    rw [Iic_union_Ici] at h
    exact hasDerivWithinAt_univ.mp h
  · exact (hr hz.le).hasDerivAt (Ici_mem_nhds hz)

private lemma root_deriv {z : ℝ} (hz : 0 < z) :
    HasDerivAt rt ((1/4)*(rt z/z)) z := by
  apply ((hasDerivAt_id' z).rpow_const (p := (1/4 : ℝ)) (Or.inl hz.ne')).congr_deriv
  rw [rpow_sub_one hz.ne']
  unfold rt
  ring

variable {a b β γ p : ℝ} (w : Hyp a b β γ p)
include w

lemma correction_deriv {z : ℝ} (hz : 0 < z) :
    HasDerivAt (correction β γ p) (factor γ z*((1-1/D₁ β p z)*(rt z/z))) z := by
  have hI := Equal.primitive_deriv (s := 4*(1-p)) (sub_pos.mpr w.hβ')
    (sub_lt_self 1 w.hβ) (rt_pos hz)
  have hd : HasDerivAt (fun u => 4*β*Equal.primitive (1-β) (4*(1-p)) (rt u))
      ((1-1/D₁ β p z)*(rt z/z)) z := by
    apply ((hI.comp z (root_deriv hz)).const_mul (4*β)).congr_deriv
    have hD := d₁pos w.hβ w.hβ' p hz
    have hq : (rt z)^(4*(1-p)) = z^(1-p) := by
      unfold rt
      rw [← rpow_mul hz.le, show (1/4 : ℝ)*(4*(1-p)) = 1-p by ring]
    have he : 1-1/D₁ β p z = β*(z^(1-p)-1)/D₁ β p z := by
      rw [eq_div_iff hD.ne', sub_mul, one_mul, div_mul_cancel₀ _ hD.ne']
      unfold D₁
      ring
    rw [he]
    unfold Equal.kernel D₁
    rw [hq, sub_sub_cancel]
    ring
  exact factored_deriv (γ := γ) hd
    (by simp only [rt_one, Equal.primitive_one, mul_zero])
    (by intro he; simp [he, D₁])

lemma deriv {t : ℝ} {q : ℝ → Triple} (o : Recip.Orbit a b β γ p q) (ht : 0 < t) :
    HasDerivAt (fun u => value a b β γ p (q u)) (change a b β γ p (q t)) t := by
  let y := Equal.y γ (q t)
  let z := (q t).2.2
  let S := signed b (q t).1 y
  let P := Recip.speed β γ p (q t)
  have hv := o.pos t ht.le
  have hy : 0 < y := Equal.y_pos γ hv.2
  have hz : 0 < z := hv.2.2
  have dy : HasDerivAt (fun u => Equal.y γ (q u)) (y*(P-1)) t := o.dy t ht
  have dt : HasDerivAt (fun u => rt (Equal.y γ (q u))) (rt y*((P-1)/4)) t := by
    apply ((root_deriv hy).comp t dy).congr_deriv
    change 1/4*(rt y/y)*(y*(P-1)) = _
    rw [← mul_assoc, mul_assoc (1/4 : ℝ), div_mul_cancel₀ _ hy.ne']
    ring
  have d₁ : HasDerivAt (fun u => L (Equal.y γ (q u))/2 + 2*L (rt (Equal.y γ (q u))))
      (g (rt y)*(P-1)) t := by
    have dL := derivL (u := fun u => Equal.y γ (q u)) (d := P-1) (t := t) hy dy
    have dR := derivL (u := fun u => rt (Equal.y γ (q u))) (d := (P-1)/4) (t := t)
      (rt_pos hy) dt
    apply ((dL.div_const 2).add (dR.const_mul 2)).congr_deriv
    change (y-1)*(P-1)/2 + 2*((rt y-1)*((P-1)/4)) = _
    rw [g, fourth hy]
    ring
  have dS : HasDerivAt (fun u => signed b (q u).1 (Equal.y γ (q u)))
      (a*(ell a b*(y-1)-S)) t := by
    apply (((o.dx t ht).const_sub 1).sub ((dy.sub_const 1).const_mul b)).congr_deriv
    have he : a*ell a b = b*(1-a) := mul_div_cancel₀ _ w.ha₀.ne'
    rw [show a*(ell a b*(y-1)-S) = b*(1-a)*(y-1)-a*S by
      rw [mul_sub, ← mul_assoc, he]]
    unfold S signed y P
    ring
  have d₂ : HasDerivAt (fun u => 3/4*(signed b (q u).1 (Equal.y γ (q u)))^2/(2*a*ell a b))
      (3/4*(S*(y-1)-S^2/ell a b)) t := by
    apply (((dS.pow 2).const_mul (3/4)).div_const (2*a*ell a b)).congr_deriv
    have ha := w.ha₀
    have he := w.he
    change 3/4*((↑(2 : ℕ) : ℝ)*S^(2-1 : ℕ)*(a*(ell a b*(y-1)-S)))/(2*a*ell a b) = _
    norm_num
    field_simp
  have d₃ : HasDerivAt (fun u => 6/5*correction β γ p (q u).2.2)
      (6/5*(1-1/D₁ β p z)*currentJ γ y z) t := by
    apply (((w.correction_deriv hz).comp t (o.dz t ht)).const_mul (6/5)).congr_deriv
    change 6/5*(factor γ z*((1-1/D₁ β p z)*(rt z/z))*(z*(y^γ/z^γ-1))) = _
    rw [← mul_assoc (factor γ z * _) z, mul_assoc (factor γ z) _ z,
      mul_assoc (1-1/D₁ β p z) _ z, div_mul_cancel₀ _ hz.ne']
    unfold currentJ
    ring
  apply ((d₁.add d₂).add d₃).congr_deriv
  change _ = -(g (rt y)*(1-P) + 3/4*(S^2/ell a b-S*(y-1)) -
    6/5*(1-1/D₁ β p z)*currentJ γ y z)
  ring

#print axioms correction_deriv
#print axioms deriv
end ReducedModel.Quarter.Hyp
