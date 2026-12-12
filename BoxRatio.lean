import UniGlobal

/- The ratio W = Y/Z satisfies W' = γ W (P-W). A fixed upper bound
on x+b*y gives an upper comparison for P, independent of the exponent p. -/
namespace ReducedModel.Box
open Real Set
noncomputable section

def ratio (γ : ℝ) (v : Triple) := Equal.Y γ v / Equal.Z γ v

lemma ratio_at (γ : ℝ) {v : Triple} (hv : v ∈ Equal.domain) :
    ContinuousAt (ratio γ) v := by
  have hz : 0 < Equal.Z γ v := rpow_pos_of_pos hv.2 _
  exact (Equal.Y_at γ hv).div (Equal.Z_at γ hv) hz.ne'

lemma ratio_pos (γ : ℝ) {v : Triple} (hv : v ∈ Equal.domain) : 0 < ratio γ v :=
  div_pos (rpow_pos_of_pos (Equal.y_pos γ hv) γ) (rpow_pos_of_pos hv.2 γ)

variable {a b β γ p L R : ℝ} {q : ℝ → Triple}

private lemma ratio_cont (o : Recip.Orbit a b β γ p q) :
    ContinuousOn (fun t => ratio γ (q t)) (Ici 0) :=
  fun t ht => (ratio_at γ (v := q t) (o.pos t ht).2).comp_continuousWithinAt (o.cont t ht)

lemma ratio_deriv (o : Recip.Orbit a b β γ p q) {t : ℝ} (ht : 0 < t) :
    HasDerivAt (fun u => ratio γ (q u))
      (γ * ratio γ (q t) * (Recip.speed β γ p (q t) - ratio γ (q t))) t := by
  have hy := Equal.y_pos γ (v := q t) (o.pos t ht.le).2
  have hz : 0 < Equal.Z γ (q t) := rpow_pos_of_pos (o.pos t ht.le).2.2 _
  have dY : HasDerivAt (fun u => Equal.Y γ (q u))
      (γ * Equal.Y γ (q t) * (Recip.speed β γ p (q t) - 1)) t := by
    apply ((o.dy t ht).rpow_const (p := γ) (Or.inl hy.ne')).congr_deriv
    rw [rpow_sub_one hy.ne']
    unfold Equal.Y
    field_simp
  apply (dY.fun_div (o.dZ ht) hz.ne').congr_deriv
  unfold ratio
  field_simp
  ring

private lemma ratio_speed (o : Recip.Orbit a b β γ p q) (hb : 0 < b)
    (hβ : 0 < β) (hβ' : β < 1)
    (hs : ∀ t ≥ 0, (q t).1 + b * Equal.y γ (q t) < L) :
    ∀ t ≥ 0, Recip.speed β γ p (q t) < L/(1-β) := by
  intro t ht
  have hv := o.pos t ht
  have hy := Equal.y_pos γ (v := q t) hv.2
  have hx : (q t).1 < L := (lt_add_of_pos_right _ (mul_pos hb hy)).trans (hs t ht)
  refine lt_of_le_of_lt ?_ (div_lt_div_of_pos_right hx (sub_pos.mpr hβ'))
  apply div_le_div_of_nonneg_left hv.1.le (sub_pos.mpr hβ')
  exact le_add_of_nonneg_right (mul_pos hβ (mul_pos
    (rpow_pos_of_pos hy _) (rpow_pos_of_pos hv.2.2 _))).le

lemma ratio_square {W P : ℝ} (hg : 0 < γ) (hw : 0 < W) (hp : P ≤ R) :
    γ * (R-W)^2 ≤ -(γ * W * (P-W)) + γ*R*(R-W) := by
  linarith only [mul_le_mul_of_nonneg_left hp (mul_pos hg hw).le]

theorem ratio_stay (o : Recip.Orbit a b β γ p q) (hb : 0 < b) (hβ : 0 < β)
    (hβ' : β < 1) (hg : 0 < γ) (hL : L < (1-β)*R)
    (hs : ∀ t ≥ 0, (q t).1 + b * Equal.y γ (q t) < L)
    (hi : ratio γ (q 0) < R) : ∀ t ≥ 0, ratio γ (q t) < R := by
  have hu : L/(1-β) < R := (div_lt_iff₀ (sub_pos.mpr hβ')).mpr (by
    rw [mul_comm R (1-β)]
    exact hL)
  have h := Recip.keep_pos (g := fun t => R - ratio γ (q t))
    (d := fun t => -(γ * ratio γ (q t) * (Recip.speed β γ p (q t) - ratio γ (q t))))
    (γ*R) (continuousOn_const.sub (ratio_cont o))
    (fun t ht => (ratio_deriv o ht).const_sub R)
    (fun t ht => by
      have hw := ratio_pos γ (v := q t) (o.pos t ht.le).2
      have hp := (ratio_speed o hb hβ hβ' hs t ht.le).trans hu
      exact (mul_nonneg hg.le (sq_nonneg _)).trans (ratio_square hg hw hp.le))
    le_rfl (sub_pos.mpr hi)
  exact fun t ht => sub_pos.mp (h t ht)

theorem ratio_enter (o : Recip.Orbit a b β γ p q) (hb : 0 < b) (hβ : 0 < β)
    (hβ' : β < 1) (hg : 0 < γ) (hR : 1 < R) (hL : L < (1-β)*R)
    (hs : ∀ t ≥ 0, (q t).1 + b * Equal.y γ (q t) < L) :
    ∃ t ≥ 0, ratio γ (q t) < R := by
  have hu : L/(1-β) < R := (div_lt_iff₀ (sub_pos.mpr hβ')).mpr (by
    rw [mul_comm R (1-β)]
    exact hL)
  by_contra! h
  refine StrictEnergy.Barrier.no_descent (g := fun t => ratio γ (q t))
    (d := fun t => γ * ratio γ (q t) * (Recip.speed β γ p (q t) - ratio γ (q t)))
    (l := R) (mul_pos (mul_pos hg (one_pos.trans hR)) (sub_pos.mpr hu))
    (ratio_cont o) (fun _ ht => ratio_deriv o ht) ?_ h
  intro t ht
  have hw := ratio_pos γ (v := q t) (o.pos t ht.le).2
  have hp := ratio_speed o hb hβ hβ' hs t ht.le
  have hd := sub_le_sub hp.le (h t ht.le)
  linarith only [mul_le_mul_of_nonneg_left hd (mul_pos hg hw).le,
    mul_le_mul_of_nonpos_right (mul_le_mul_of_nonneg_left (h t ht.le) hg.le) (sub_neg.mpr hu).le]

#print axioms ratio_deriv
#print axioms ratio_square
#print axioms ratio_stay
#print axioms ratio_enter
end
end ReducedModel.Box
