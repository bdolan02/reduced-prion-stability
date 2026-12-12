import UniDefs

/-! The derivative of the reciprocal-weighted signed sum for a < 1. -/
namespace ReducedModel.Uniform
open Real Recip

private lemma slow_power {t h : ℝ} {u : ℝ → ℝ} (s : ℝ) (hu : 0 < u t)
    (du : HasDerivAt u (u t*h) t) :
    HasDerivAt (fun v => u v ^ s) (s * u t ^ s * h) t := by
  apply (du.rpow_const (p := s) (Or.inl hu.ne')).congr_deriv
  rw [rpow_sub_one hu.ne']
  field_simp

private lemma saturation {β γ p y z : ℝ} (hd : 0 < D₁ β p z) :
    G γ y * (r p y z - 1) -
      D β p y z * (z^(1-p)-1)/D₁ β p z * (y^γ-z^γ) = R β γ p y z := by
  have he : (r p y z-1)*D₁ β p z - D β p y z*(z^(1-p)-1) = r p y z-z^(1-p) := by
    unfold D D₁
    ring
  unfold R G
  rw [← he]
  field_simp
  ring

theorem deriv {a b β γ p k t : ℝ} {q : ℝ → Triple}
    (o : Orbit a b β γ p q) (ha : 0 < a) (hb : 0 < b) (hk : 0 < k) (heq : k*(1-a) = a)
    (hβ : 0 < β) (hβ' : β < 1) (hg : 0 < γ) (ht : 0 < t) :
    HasDerivAt (fun u => value a b β γ p k (q u)) (change b β γ p k (q t)) t := by
  let y := Equal.y γ (q t)
  let z := (q t).2.2
  let S := Equal.S b γ (q t)
  let P := Recip.speed β γ p (q t)
  let c := C β γ p (q t).1 y z
  let F := offset b γ k (q t)
  have hv := o.pos t ht.le
  have hy : 0 < y := Equal.y_pos γ hv.2
  have hz : 0 < z := hv.2.2
  have hY := rpow_pos_of_pos hy γ
  have hZ := rpow_pos_of_pos hz γ
  have hD := dpos hβ hβ' p hy hz
  have hD₁ := d₁pos hβ hβ' p hz
  have d₁ : HasDerivAt (fun u => L (Equal.Y γ (q u))/γ) (G γ y * (P-1)) t := by
    have dY := slow_power (u := fun v => Equal.y γ (q v)) (t := t) γ hy (o.dy t ht)
    apply ((Above.derivL (u := fun u => Equal.Y γ (q u)) (t := t) hY dY).div_const γ).congr_deriv
    change (1 - 1 / y^γ) * (γ * y^γ * (P-1)) / γ = _
    unfold G
    field_simp
  have dS : HasDerivAt (fun u => Equal.S b γ (q u))
      (-a*S-(1-a)*b*(y-1)) t := by
    apply (((o.dx t ht).sub_const 1).add (((o.dy t ht).sub_const 1).const_mul b)).congr_deriv
    unfold S Equal.S y
    ring
  have dF : HasDerivAt (fun u => offset b γ k (q u)) (a*(y-1-F)) t := by
    apply (dS.neg.div_const (b/k)).congr_deriv
    change (-(-a*S-(1-a)*b*(y-1))) / (b/k) = a*(y-1- -S/(b/k))
    field_simp
    linarith only [congrArg (fun u => b*(y-1)*u) heq]
  have hi : 1+1/k = 1/a := by
    field_simp
    linarith only [heq]
  have d₂ : HasDerivAt (fun u => (b/k)/a * (J γ (offset b γ k (q u)) /
      D β p (Equal.y γ (q u)) (q u).2.2))
      ((b/k*(j γ F*(y-1-F)+c*(1+1/k)*J γ F)) / D β p y z) t := by
    have dJ := (J_deriv hg F).comp t dF
    apply ((dJ.fun_div (o.den_deriv hβ hβ' ht) hD.ne').const_mul ((b/k)/a)).congr_deriv
    change (b/k)/a * ((j γ F*(a*(y-1-F))*D β p y z - J γ F*(-c*D β p y z))/
      (D β p y z)^2) = _
    rw [hi]
    field_simp
    ring
  have d₃ : HasDerivAt (fun u => β/γ * Equal.primitive (1-β) ((1-p)/γ) (Equal.Z γ (q u)))
      (β * (z^(1-p)-1)/D₁ β p z * (y^γ-z^γ)) t := by
    have dI := Equal.primitive_deriv (s := (1-p)/γ) (sub_pos.mpr hβ') (sub_lt_self 1 hβ) hZ
    apply ((dI.comp t (o.dZ ht)).const_mul (β/γ)).congr_deriv
    change β/γ * (Equal.kernel (1-β) ((1-p)/γ) (z^γ) * (γ * (y^γ-z^γ))) = _
    unfold Equal.kernel D₁
    rw [sub_sub_cancel, ← rpow_mul hz.le, mul_div_cancel₀ _ hg.ne']
    field_simp
  have hr : D β p y z * (P-1) = S - b*(y-1) - β*(r p y z-1) := by
    change D β p y z * ((q t).1 / D β p y z - 1) = _
    rw [mul_sub, mul_div_cancel₀ _ hD.ne']
    change _ = (q t).1-1+b*(y-1)-b*(y-1)-β*(r p y z-1)
    unfold D
    ring
  have hf : S = -(b/k)*F := by
    change S = -(b/k)*(-S/(b/k))
    field_simp
  have he : -(G γ y*(D β p y z*(P-1)) + b/k*(j γ F*(y-1-F)+c*(1+1/k)*J γ F)
        + β*D β p y z*(z^(1-p)-1)/D₁ β p z*(y^γ-z^γ)) =
      (b/k)*cost γ k y F c + β*R β γ p y z := by
    rw [hr,hf]
    unfold cost A
    rw [← saturation (γ := γ) (y := y) hD₁]
    field_simp
    ring
  apply ((d₁.add d₂).add d₃).congr_deriv
  change _ = -((b/k)*cost γ k y F c + β*R β γ p y z) / D β p y z
  rw [← he, neg_neg]
  apply (eq_div_iff hD.ne').mpr
  rw [add_mul, add_mul, div_mul_cancel₀ _ hD.ne']
  ring

#print axioms deriv
end ReducedModel.Uniform
