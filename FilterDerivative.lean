import FilterOrbit
import FilterPositive

/- Differentiate the energy with the reciprocal saturation denominator.
The coefficient C is the negative logarithmic derivative of D. -/
namespace ReducedModel.Recip
open Real
noncomputable section

private lemma power_change {t h : ℝ} {u : ℝ → ℝ} (s : ℝ) (hu : 0 < u t)
    (du : HasDerivAt u (u t*h) t) :
    HasDerivAt (fun v => u v ^ s) (s * u t ^ s * h) t := by
  apply (du.rpow_const (p := s) (Or.inl hu.ne')).congr_deriv
  rw [rpow_sub_one hu.ne']
  field_simp

variable {a b β γ p t : ℝ} {q : ℝ → Triple}

lemma Orbit.den_deriv (o : Orbit a b β γ p q) (hβ : 0 < β) (hβ' : β < 1)
    (ht : 0 < t) :
    HasDerivAt (fun u => D β p (Equal.y γ (q u)) (q u).2.2)
      (-C β γ p (q t).1 (Equal.y γ (q t)) (q t).2.2 *
        D β p (Equal.y γ (q t)) (q t).2.2) t := by
  have hy := Equal.y_pos (v := q t) γ (o.pos t ht.le).2
  have hz := (o.pos t ht.le).2.2
  have hD := dpos hβ hβ' p hy hz
  have dy := power_change (u := fun v => Equal.y γ (q v)) (t := t) p hy (o.dy t ht)
  have dz := power_change (u := fun v => (q v).2.2) (t := t) (1-p) hz (o.dz t ht)
  apply (((dy.mul dz).const_mul β).const_add (1-β)).congr_deriv
  unfold C Equal.Y Equal.Z speed
  rw [neg_mul, mul_right_comm (_ / _) _ (D _ _ _ _), div_mul_cancel₀ _ hD.ne']
  unfold r
  ring

theorem Orbit.deriv (o : Orbit a b β γ p q) (ha : 1 < a) (hb : 0 < b)
    (hβ : 0 < β) (hβ' : β < 1) (hg : 0 < γ) (ht : 0 < t) (hv : q t ∈ region a b γ) :
    HasDerivAt (fun u => value a b β γ p (q u)) (change a b β γ p (q t)) t := by
  let y := Equal.y γ (q t)
  let z := (q t).2.2
  let f := filt a b γ (q t)
  let P := speed β γ p (q t)
  let d := b/a
  let c := C β γ p (q t).1 y z
  have ha₀ := one_pos.trans ha
  have hy : 0 < y := Equal.y_pos γ hv.2.1
  have hz : 0 < z := hv.2.1.2
  have hf : 0 < f := hv.2.2.1
  have hY := rpow_pos_of_pos hy γ
  have hZ := rpow_pos_of_pos hz γ
  have hD := dpos hβ hβ' p hy hz
  have hD₁ := d₁pos hβ hβ' p hz
  have d₁ : HasDerivAt (fun u => L (Equal.Y γ (q u))/γ) (G γ y * (P-1)) t := by
    have dY := power_change (u := fun v => Equal.y γ (q v)) (t := t) γ hy (o.dy t ht)
    apply ((Above.derivL (u := fun u => Equal.Y γ (q u)) (t := t) hY dY).div_const γ).congr_deriv
    change (1 - 1 / y^γ) * (γ * y^γ * (P-1)) / γ = _
    unfold G
    field_simp
  have d₂ : HasDerivAt (fun u => (a-1)*d/a * (H γ (filt a b γ (q u)) /
      D β p (Equal.y γ (q u)) (q u).2.2))
      (((a-1)*d*G γ f*(y-f) + (a-1)*d/a*c*H γ f) / D β p y z) t := by
    have dH := (H_deriv hg hf).comp t (o.df ha hb ht)
    apply ((dH.fun_div (o.den_deriv hβ hβ' ht) hD.ne').const_mul ((a-1)*d/a)).congr_deriv
    change (a-1)*d/a * ((G γ f * (a*(y-f)) * D β p y z - H γ f * (-c*D β p y z)) /
      (D β p y z)^2) = _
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
  have hr : D β p y z * (P-1) = -d*(y-1) - (a-1)*d*(y-f) - β*(r p y z-1) := by
    change D β p y z * ((q t).1 / D β p y z - 1) = _
    rw [mul_sub, mul_div_cancel₀ _ hD.ne']
    have he : (q t).1 = 1 - d*(y-1) + (a-1)*d*(f-y) := filt_eq ha hb γ (q t)
    rw [he]
    unfold D
    ring
  have hid : (r p y z-1)*D₁ β p z - D β p y z*(z^(1-p)-1) = r p y z-z^(1-p) := by
    unfold D D₁
    ring
  have he : -(G γ y*(D β p y z*(P-1)) + (a-1)*d*G γ f*(y-f) + (a-1)*d/a*c*H γ f
        + β*D β p y z*(z^(1-p)-1)/D₁ β p z*(y^γ-z^γ)) =
      loss a d β γ p (q t).1 y z f :=
    Reciprocal.pairing (C := c) (H := H γ f) (J := G γ f) (Z := z^γ)
      hD₁ ha₀ hr hid (show G γ y = y^γ-1 by rfl)
  apply ((d₁.add d₂).add d₃).congr_deriv
  change _ = -loss a d β γ p (q t).1 y z f / D β p y z
  rw [← he, neg_neg]
  apply (eq_div_iff hD.ne').mpr
  rw [add_mul, add_mul, div_mul_cancel₀ _ hD.ne']
  ring

#print axioms Orbit.deriv
end
end ReducedModel.Recip
