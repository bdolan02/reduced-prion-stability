import LogGlobal

/-!
# Distinct comparison coefficients for upward and downward excursions

The product test uses the full denominator on both excursions. A local
entropy argument handles the simultaneous equality case. The interpolated
test also uses the power p on the downward excursion. See POWER.md.
-/

namespace ReducedModel.Asymmetric
open Real Set

/-- Allow a smaller coefficient θ on the downward excursion. -/
theorem interpolated_face {β θ c U : ℝ} (hb : 0 < β) (ht : 0 < θ) (ht' : θ < 1)
    (hc : 1 ≤ c) (hmix : 1+β*c ≤ θ+c) (hu : 0 < U) :
    1 - exp (-(c/θ)*log (1+θ*U)) < (1-exp (-(β*c)*log (1+U)))/β := by
  have hc' := one_pos.trans_le hc
  have d₁ (x : ℝ) (hx : 0 ≤ x) :
      HasDerivAt (fun s => log (1+θ*s)) (θ/(1+θ*x)) x := by
    have h := add_pos_of_pos_of_nonneg one_pos (mul_nonneg ht.le hx)
    apply ((((hasDerivAt_id' x).const_mul θ).const_add 1).log h.ne').congr_deriv
    rw [mul_one]
  have d₂ (x : ℝ) (hx : 0 ≤ x) :
      HasDerivAt (fun s => log (1+s)) (1/(1+x)) x :=
    ((hasDerivAt_id' x).const_add 1).log (add_pos_of_pos_of_nonneg one_pos hx).ne'
  let L : ℝ → ℝ := fun x => log (1+θ*x)-θ*log (1+x)
  have dL (x : ℝ) (hx : 0 ≤ x) :
      HasDerivAt L (θ/(1+θ*x)-θ*(1/(1+x))) x :=
    (d₁ x hx).sub ((d₂ x hx).const_mul θ)
  have hm : StrictMonoOn L (Ici 0) := by
    refine strictMonoOn_of_deriv_pos (convex_Ici 0) ?_ ?_
    · exact fun x hx => (dL x hx).continuousAt.continuousWithinAt
    intro x hx
    rw [interior_Ici,mem_Ioi] at hx
    rw [(dL x hx.le).deriv,sub_pos,← mul_div_assoc,mul_one]
    apply (div_lt_div_iff₀ (add_pos one_pos hx) (add_pos one_pos (mul_pos ht hx))).mpr
    exact mul_lt_mul_of_pos_left (by linarith only [mul_lt_mul_of_pos_right ht' hx]) ht
  let A : ℝ → ℝ := fun x => -(c/θ)*log (1+θ*x)
  let B : ℝ → ℝ := fun x => -(β*c)*log (1+x)
  have hgap (x : ℝ) (hx : 0 < x) : exp (A x)/(1+θ*x) < exp (B x)/(1+x) := by
    have hs := hm (show (0:ℝ) ∈ Ici 0 from mem_Ici.mpr le_rfl) (mem_Ici.mpr hx.le) hx
    simp only [L,mul_zero,add_zero,log_one,sub_self] at hs
    have hl : θ*log (1+x) < log (1+θ*x) := sub_pos.mp hs
    have he : A x-log (1+θ*x) < B x-log (1+x) := by
      have h₁ := mul_lt_mul_of_pos_left hl (add_pos one_pos (div_pos hc' ht))
      have h₂ := mul_nonneg (sub_nonneg.mpr hmix)
        (log_pos (lt_add_of_pos_right _ hx)).le
      unfold A B
      linarith only [h₁,h₂,congrArg (fun u => u*log (1+x)) (div_mul_cancel₀ c ht.ne')]
    have h := exp_lt_exp.mpr he
    rw [exp_sub,exp_sub,exp_log (add_pos one_pos (mul_pos ht hx)),
      exp_log (add_pos one_pos hx)] at h
    exact h
  let F : ℝ → ℝ := fun x => β*exp (A x)-exp (B x)
  have dF (x : ℝ) (hx : 0 ≤ x) :
      HasDerivAt F (β*c*(exp (B x)/(1+x)-exp (A x)/(1+θ*x))) x := by
    have dA : HasDerivAt A (-(c/(1+θ*x))) x := by
      apply ((d₁ x hx).const_mul (-(c/θ))).congr_deriv
      rw [neg_mul,← mul_div_assoc,div_mul_cancel₀ _ ht.ne']
    have dB : HasDerivAt B (-(β*c)*(1/(1+x))) x := (d₂ x hx).const_mul (-(β*c))
    apply ((dA.exp.const_mul β).sub dB.exp).congr_deriv
    ring
  have hF : StrictMonoOn F (Ici 0) := by
    refine strictMonoOn_of_deriv_pos (convex_Ici 0) ?_ ?_
    · exact fun x hx => (dF x hx).continuousAt.continuousWithinAt
    intro x hx
    rw [interior_Ici,mem_Ioi] at hx
    rw [(dF x hx.le).deriv]
    exact mul_pos (mul_pos hb hc') (sub_pos.mpr (hgap x hx))
  have h := hF (show (0:ℝ) ∈ Ici 0 from mem_Ici.mpr le_rfl) (mem_Ici.mpr hu.le) hu
  simp only [F,A,B,mul_zero,add_zero,log_one,exp_zero,mul_one] at h
  apply (lt_div_iff₀ hb).mpr
  linarith only [h]

#print axioms interpolated_face

/-- The two power bounds are strictly separated for every positive amplitude,
including when the coefficient c is exactly one. -/
theorem power_face {β c U : ℝ} (hb : 0 < β) (hb' : β < 1) (hc : 1 ≤ c) (hu : 0 < U) :
    1 - exp (-(c/β)*log (1+β*U)) < (1-exp (-(β*c)*log (1+U)))/β := by
  refine interpolated_face hb hb hb' hc ?_ hu
  linarith only [mul_nonneg (sub_pos.mpr hb').le (sub_nonneg.mpr hc)]

#print axioms power_face
end ReducedModel.Asymmetric

/- Integrate the two rational losses along an excursion below one. -/
namespace ReducedModel.Asymmetric
open Real Set

variable {a γ σ β k U t₀ T : ℝ} {y h f z v : ℝ → ℝ}

private lemma power_descent_monotone {g w : ℝ → ℝ}
    (ht : 0 < t₀) (dg : ∀ t, 0 < t → HasDerivAt g (w t) t)
    (hs : ∀ t ∈ Icc t₀ T, 0 ≤ w t) : MonotoneOn g (Icc t₀ T) := by
  have hc : ContinuousOn g (Icc t₀ T) :=
    fun t hm => (dg t (ht.trans_le hm.1)).continuousAt.continuousWithinAt
  apply monotoneOn_of_hasDerivWithinAt_nonneg (f' := w) (convex_Icc _ _) hc
  · intro t hm
    rw [interior_Icc] at hm
    exact (dg t (ht.trans hm.1)).hasDerivWithinAt
  · intro t hm
    exact hs t (interior_subset hm)

private lemma power_descent_filter (ha : 0 < a) (ht : 0 < t₀)
    (df : ∀ t, 0 < t → HasDerivAt f (v t) t)
    (hv : ∀ t, 0 < t → v t ≤ a*(y t-f t))
    (hf : f t₀ ≤ 1+U) (hy : ∀ t ∈ Icc t₀ T, y t ≤ 1) :
    ∀ t ∈ Icc t₀ T, f t-1 ≤ U*exp (a*(t₀-t)) := by
  have hd : ∀ t, 0 < t → HasDerivAt (fun s => (1-f s)*exp (a*(s-t₀)))
      ((a*(1-f t)-v t)*exp (a*(t-t₀))) t := by
    intro t hp
    apply (((df t hp).const_sub 1).mul
      (((hasDerivAt_id' t).sub_const t₀).const_mul a).exp).congr_deriv
    ring
  have hm : MonotoneOn (fun s => (1-f s)*exp (a*(s-t₀))) (Icc t₀ T) := by
    refine power_descent_monotone (w := fun t => (a*(1-f t)-v t)*exp (a*(t-t₀))) ht hd ?_
    intro t hx
    apply mul_nonneg _ (exp_pos _).le
    exact sub_nonneg.mpr ((hv t (ht.trans_le hx.1)).trans
      (mul_le_mul_of_nonneg_left (sub_le_sub_right (hy t hx) _) ha.le))
  intro t hx
  have h := hm (left_mem_Icc.mpr (hx.1.trans hx.2)) hx hx.1
  change (1-f t₀)*exp (a*(t₀-t₀)) ≤ (1-f t)*exp (a*(t-t₀)) at h
  rw [sub_self, mul_zero, exp_zero, mul_one] at h
  apply le_of_mul_le_mul_right _ (exp_pos (a*(t-t₀)))
  rw [mul_assoc U, ← exp_add, show a*(t₀-t)+a*(t-t₀) = 0 by ring, exp_zero, mul_one]
  linarith only [h, hf]

private lemma power_descent_weight (ha : 0 < a) (hb : 0 < β) (hu : 0 < U)
    (k t₀ t : ℝ) :
    HasDerivAt (fun s => k/a/β*log (1+β*(U*exp (a*(t₀-s)))))
      (-(k*(U*exp (a*(t₀-t)))/(1+β*(U*exp (a*(t₀-t)))))) t := by
  have hp : 0 < 1+β*(U*exp (a*(t₀-t))) := by positivity
  have de : HasDerivAt (fun s => U*exp (a*(t₀-s)))
      (-(a*(U*exp (a*(t₀-t))))) t := by
    apply ((((hasDerivAt_id' t).const_sub t₀).const_mul a).exp.const_mul U).congr_deriv
    ring
  have d : HasDerivAt (fun s => 1+β*(U*exp (a*(t₀-s))))
      (β*(-(a*(U*exp (a*(t₀-t)))))) t := (de.const_mul β).const_add 1
  apply ((d.log hp.ne').const_mul (k/a/β)).congr_deriv
  field_simp

/-- The slower common rate bounds the second excess and dominates the first.
The affine filter retains its own rate in the integral. -/
theorem power_descent (ha : 0 < a) (hg : 0 < γ) (hs : 0 < σ)
    (hsa : σ ≤ a) (hsg : σ ≤ γ) (hb : 0 < β) (hk : 0 ≤ k)
    (dy : ∀ t, 0 < t → HasDerivAt (fun s => log (y s)) (h t) t)
    (df : ∀ t, 0 < t → HasDerivAt f (a*(y t-f t)) t)
    (dz : ∀ t, 0 < t → HasDerivAt z (v t) t)
    (hv : ∀ t, 0 < t → v t ≤ γ*(y t-z t))
    (ht : 0 < t₀) (hT : t₀ ≤ T) (hf : f t₀ ≤ 1+U) (hz : z t₀ ≤ 1+U)
    (hu : 0 < U) (hy : ∀ s ∈ Icc t₀ T, y s ≤ 1)
    (hd : ∀ s ∈ Icc t₀ T, ∀ u w : ℝ, 0 ≤ u → u ≤ w →
      f s-1 ≤ u → z s-1 ≤ w → -(k*u/(1+β*u)+β*w/(1+β*w)) ≤ h s) :
    log (y t₀)-(k/a+β/σ)/β*log (1+β*U) ≤ log (y T) := by
  have h₁ := power_descent_filter (v := fun t => a*(y t-f t)) ha ht df
    (fun _ _ => le_rfl) hf hy
  have h₂ := power_descent_filter hg ht dz hv hz hy
  let E := fun c t : ℝ => U*exp (c*(t₀-t))
  have hE (c t : ℝ) : 0 < E c t := mul_pos hu (exp_pos _)
  have hcomp {c t : ℝ} (hc : σ ≤ c) (hx : t₀ ≤ t) : E c t ≤ E σ t :=
    mul_le_mul_of_nonneg_left
      (exp_le_exp.mpr (mul_le_mul_of_nonpos_right hc (sub_nonpos.mpr hx))) hu.le
  let g := fun t => log (y t)-(k/a/β*log (1+β*E a t)+β/σ/β*log (1+β*E σ t))
  let w := fun t => h t+(k*E a t/(1+β*E a t)+β*E σ t/(1+β*E σ t))
  have dg : ∀ t, 0 < t → HasDerivAt g (w t) t := by
    intro t hp
    apply ((dy t hp).sub ((power_descent_weight ha hb hu k t₀ t).add
      (power_descent_weight hs hb hu β t₀ t))).congr_deriv
    unfold w E
    ring
  have hm : MonotoneOn g (Icc t₀ T) := by
    refine power_descent_monotone ht dg ?_
    intro t hx
    have h₃ := hd t hx (E a t) (E σ t) (hE a t).le (hcomp hsa hx.1)
      (h₁ t hx) ((h₂ t hx).trans (hcomp hsg hx.1))
    unfold w
    linarith only [h₃]
  calc
    log (y t₀)-(k/a+β/σ)/β*log (1+β*U) = g t₀ := by
      simp only [g, E, sub_self, mul_zero, exp_zero, mul_one, add_div, add_mul]
    _ ≤ g T := hm (left_mem_Icc.mpr hT) (right_mem_Icc.mpr hT) hT
    _ ≤ log (y T) := by
      have hl (c : ℝ) : 0 ≤ log (1+β*E c T) :=
        log_nonneg (le_add_of_nonneg_right (mul_nonneg hb.le (hE c T).le))
      exact sub_le_self _ (add_nonneg
        (mul_nonneg (div_nonneg (div_nonneg hk ha.le) hb.le) (hl a))
        (mul_nonneg (div_nonneg (div_nonneg hb.le hs.le) hb.le) (hl σ)))

#print axioms power_descent
end ReducedModel.Asymmetric

namespace ReducedModel.Asymmetric
open Real

theorem power_cap {d β V : ℝ} (hd : 0 < d) (hb : 0 < β) (hb' : β < 1)
    (hv : 0 < V) (hv' : V < 1) :
    β*log (1+(d+β)*V/(1-β*V)) ≤ (d+β)*(-log (1-β*V)) := by
  have hp : 0 < 1-β*V := by
    have h := mul_lt_mul_of_pos_left hv' hb
    rw [mul_one] at h
    exact sub_pos.mpr (h.trans hb')
  have hq : 0 < 1+d*V := add_pos one_pos (mul_pos hd hv)
  have hi : 1+(d+β)*V/(1-β*V) = (1+d*V)/(1-β*V) := by
    field_simp
    ring
  rw [hi, log_div hq.ne' hp.ne']
  linarith only [mul_le_mul_of_nonneg_left (log_le_sub_one_of_pos hq) hb.le,
    mul_le_mul_of_nonneg_left (log_le_sub_one_of_pos hp) hd.le]

#print axioms power_cap
end ReducedModel.Asymmetric

namespace ReducedModel.Asymmetric
open Real Filter TailInward

private lemma power_log_tangent {u v : ℝ} (hu : 0 < u) (hv : 0 < v) :
    v * (log u - log v) ≤ u - v := by
  have h := log_le_sub_one_of_pos (div_pos hu hv)
  rw [log_div hu.ne' hv.ne'] at h
  linarith only [mul_le_mul_of_nonneg_left h hv.le, mul_div_cancel₀ u hv.ne']

/-- Average the two tangents at 1+H with weights a and 1-a. -/
private lemma power_log_scale {a H : ℝ} (ha : 0 < a) (ha' : a < 1) (hH : 0 < H) :
    log (1+H/a) ≤ log (1+H)/a := by
  have hP := add_pos one_pos hH
  have hc := add_pos one_pos (div_pos hH ha)
  have h₁ := mul_le_mul_of_nonneg_left (power_log_tangent hc hP) ha.le
  have h₂ := mul_le_mul_of_nonneg_left (power_log_tangent one_pos hP) (sub_pos.mpr ha').le
  rw [log_one] at h₂
  apply (le_div_iff₀ ha).mpr
  apply le_of_mul_le_mul_left _ hP
  linarith only [h₁, h₂, mul_div_cancel₀ H ha.ne']

/-- Compare the affine filter and the logarithm of the power filter
under a common eventual upper bound on the log derivative of y. -/
theorem power_high_gaps {a b γ β p H ε : ℝ} {x : ℝ → Triple}
    (o : Recip.Orbit a b β γ p x) (ha : 0 < a) (ha' : a < 1) (hb : 0 < b)
    (hg : 0 < γ) (hH : 0 < H) (he : 0 < ε)
    (hh : ∀ᶠ t in atTop, Recip.speed β γ p (x t) - 1 ≤ H) :
    ∀ᶠ t in atTop,
      log (Equal.y γ (x t)) - Recip.filt a b γ (x t) + 1 - log (1+H)/a ≤ ε ∧
      log (Equal.y γ (x t)) - log (x t).2.2 - log (1+H)/γ ≤ ε := by
  let y := fun t => Equal.y γ (x t)
  let z := fun t => (x t).2.2
  let f := fun t => Recip.filt a b γ (x t)
  let h := fun t => Recip.speed β γ p (x t)-1
  let c := 1+H/a
  have hP := add_pos one_pos hH
  have hc : 0 < c := add_pos one_pos (div_pos hH ha)
  have hac : a*c = a+H := by
    unfold c
    rw [mul_add, mul_one, mul_div_cancel₀ _ ha.ne']
  have hy (t : ℝ) (ht : 0 < t) : 0 < y t := Equal.y_pos γ (o.pos t ht.le).2
  have hz (t : ℝ) (ht : 0 < t) : 0 < z t := (o.pos t ht.le).2.2
  have dy : ∀ t, 0 < t → HasDerivAt y (y t*h t) t := o.dy
  have df : ∀ t, 0 < t → HasDerivAt f (a*(y t-f t)) t :=
    affine_filter o ha ha' hb
  have hh' : ∀ᶠ t in atTop, h t ≤ H := hh
  have hf : ∀ᶠ t in atTop, y t/c - f t ≤ ε := by
    refine tail_upper (g := fun t => y t/c-f t)
      (v := fun t => y t*h t/c-a*(y t-f t))
      (fun t ht => ((dy t ht).div_const c).sub (df t ht)) ha he ?_
    filter_upwards [eventually_gt_atTop (0 : ℝ), hh'] with t ht h₀
    have hid : y t*H/c + a*(y t/c) = a*y t := by
      rw [← mul_div_assoc, ← add_div, div_eq_iff hc.ne',
        show a*y t*c = y t*(a*c) by ring, hac]
      ring
    linarith only [hid, div_le_div_of_nonneg_right
      (mul_le_mul_of_nonneg_left h₀ (hy t ht).le) hc.le]
  apply Filter.Eventually.and
  · filter_upwards [eventually_gt_atTop (0 : ℝ), hf] with t ht h₀
    have hl := log_le_sub_one_of_pos (div_pos (hy t ht) hc)
    rw [log_div (hy t ht).ne' hc.ne'] at hl
    have hlog : log c ≤ log (1+H)/a := power_log_scale ha ha' hH
    change log (y t) - f t + 1 - log (1+H)/a ≤ ε
    linarith only [hl, hlog, h₀]
  · have d₁ (t : ℝ) (ht : 0 < t) : HasDerivAt (fun s => log (y s)) (h t) t := by
      apply ((dy t ht).log (hy t ht).ne').congr_deriv
      exact mul_div_cancel_left₀ _ (hy t ht).ne'
    have d₂ (t : ℝ) (ht : 0 < t) :
        HasDerivAt (fun s => log (z s)) (y t^γ/z t^γ-1) t := by
      apply ((o.dz t ht).log (hz t ht).ne').congr_deriv
      exact mul_div_cancel_left₀ _ (hz t ht).ne'
    refine tail_upper (g := fun t => log (y t)-log (z t)-log (1+H)/γ)
      (v := fun t => h t-(y t^γ/z t^γ-1))
      (fun t ht => ((d₁ t ht).sub (d₂ t ht)).sub_const (log (1+H)/γ))
      (mul_pos hg hP) he ?_
    filter_upwards [eventually_gt_atTop (0 : ℝ), hh'] with t ht h₀
    have h₁ := rpow_pos_of_pos (hy t ht) γ
    have h₂ := rpow_pos_of_pos (hz t ht) γ
    have hl := power_log_tangent (div_pos h₁ h₂) hP
    rw [log_div h₁.ne' h₂.ne', log_rpow (hy t ht), log_rpow (hz t ht)] at hl
    linarith only [h₀, hl, congrArg (fun u => (1+H)*u)
      (mul_div_cancel₀ (log (1+H)) hg.ne')]

#print axioms power_high_gaps
end ReducedModel.Asymmetric

namespace ReducedModel.Asymmetric.LogRates
open Real Filter Topology TailInward
variable {a b β γ p d U V R : ℝ} {x : ℝ → Triple}
variable (w : LogRates a b β γ p d)
include w

private lemma power_speed (o : Recip.Orbit a b β γ p x)
    (hm : liminf (fun t => Equal.y γ (x t)) atTop = 1-V)
    (hvr : V < R) (hr : 0 < R) (hr' : R < 1) :
    ∀ᶠ t in atTop, Recip.speed β γ p (x t)-1 ≤ localCap d β R := by
  have hl := joint_lower o w.ha w.ha' w.hb w.hg ((sub_lt_sub_left hvr 1).trans_eq hm.symm)
  have hα := H_den w.hβ w.hβ' hr'.le
  filter_upwards [eventually_gt_atTop (0 : ℝ), hl] with t ht h
  have hx := o.pos t ht.le
  have hmin := r_lower w.hp w.hp' (sub_nonneg.mpr hr'.le) h.1 h.2.2
  have hd : 1-β*R ≤ Recip.D β p (Equal.y γ (x t)) (x t).2.2 := by
    unfold Recip.D
    linarith only [mul_le_mul_of_nonneg_left hmin w.hβ]
  apply le_of_mul_le_mul_left _ (hα.trans_le hd)
  rw [w.multiplier hx]
  apply le_trans _ (mul_le_mul_of_nonneg_right hd (w.cap_pos hr hr').le)
  unfold localCap
  rw [mul_div_cancel₀ _ hα.ne']
  linarith only [congrArg (fun c => c*R) w.hb',mul_le_mul_of_nonneg_left h.1 w.hb.le,
    mul_le_mul_of_nonneg_left h.2.1 (mul_pos (sub_pos.mpr w.ha') w.hd).le,
    mul_le_mul_of_nonneg_left hmin w.hβ]

private lemma power_outer (o : Recip.Orbit a b β γ p x)
    (hM : limsup (fun t => Equal.y γ (x t)) atTop = 1+U)
    (hm : liminf (fun t => Equal.y γ (x t)) atTop = 1-V)
    (hu : 0 < U) (hvr : V < R) (hr : 0 < R) (hr' : R < 1) :
    log (1+U) ≤ ((1-a)*d/a+β*(1-p)/γ)/β * (-log (1-β*R)) := by
  let K := (1-a)*d/a+β*(1-p)/γ
  let L := K/β * (-log (1-β*R))
  change log (1+U) ≤ L
  by_contra! h
  let e := (log (1+U)-L)/4
  have he : 0 < e := div_pos (sub_pos.mpr h) (by norm_num)
  have hstrip : 0 < 1+U-exp (L+3*e) := by
    have h₁ : L+3*e < log (1+U) := by unfold e; linarith only [h]
    exact sub_pos.mpr ((exp_lt_exp.mpr h₁).trans_eq (exp_log (add_pos one_pos hu)))
  have hA := add_pos_of_pos_of_nonneg w.hd w.hβ
  have hK : 0 < K := add_pos_of_pos_of_nonneg
    (div_pos (mul_pos (sub_pos.mpr w.ha') w.hd) w.ha)
    (div_nonneg (mul_nonneg w.hβ (sub_nonneg.mpr w.hp')) w.hg.le)
  have hs : K*log (1+localCap d β R) ≤ (d+β)*L := by
    have hcap : β*log (1+localCap d β R) ≤ (d+β)*(-log (1-β*R)) :=
      power_cap w.hd w.hβp w.hβ' hr hr'
    calc
      _ = K/β*(β*log (1+localCap d β R)) := by rw [← mul_assoc,div_mul_cancel₀ _ w.hβp.ne']
      _ ≤ K/β*((d+β)*(-log (1-β*R))) := mul_le_mul_of_nonneg_left hcap (div_pos hK w.hβp).le
      _ = _ := by unfold L; ring
  have hgaps := power_high_gaps o w.ha w.ha' w.hb w.hg (w.cap_pos hr hr') he
    (w.power_speed o hm hvr hr hr')
  unfold K at hs
  have htop := joint_upper o w.ha w.ha' w.hb w.hg
    (hM.trans_lt (show 1+U < 1+(U+1) by linarith))
  have hB := add_pos_of_pos_of_nonneg one_pos (mul_nonneg w.hβ (add_pos hu one_pos).le)
  have hη := div_pos (mul_pos hA he) hB
  refine TailInward.upper (y := fun t => Equal.y γ (x t))
    (h := fun t => Recip.speed β γ p (x t)-1)
    (fun t ht => Equal.y_pos γ (o.pos t ht.le).2) o.dy
    ((add_pos one_pos hu).trans_eq hM.symm) hstrip hη ?_
  filter_upwards [eventually_gt_atTop (0 : ℝ), hgaps, htop] with t ht hg ht'
  intro hy
  rw [hM, sub_sub_cancel] at hy
  have hl := log_le_log (exp_pos _) hy
  rw [log_exp] at hl
  have hx := o.pos t ht.le
  have hD : Recip.D β p (Equal.y γ (x t)) (x t).2.2 ≤ 1+β*(U+1) := by
    unfold Recip.D
    linarith only [mul_le_mul_of_nonneg_left
      (r_upper w.hp w.hp' (Equal.y_pos γ hx.2) hx.2.2 ht'.1 ht'.2.2) w.hβ]
  apply le_of_mul_le_mul_left _ ((sub_pos.mpr w.hβ').trans_le (w.denom hx))
  linarith only [w.high_drift hx he hg.1 hg.2, hs, mul_pos hA he,
    mul_le_mul_of_nonneg_left hl hA.le, mul_le_mul_of_nonneg_right hD hη.le,
    div_mul_cancel₀ ((d+β)*e) hB.ne']

theorem power_high (o : Recip.Orbit a b β γ p x)
    (hM : limsup (fun t => Equal.y γ (x t)) atTop = 1+U)
    (hm : liminf (fun t => Equal.y γ (x t)) atTop = 1-V)
    (hu : 0 < U) (hv : 0 < V) (hv' : V < 1) :
    log (1+U) ≤ ((1-a)*d/a+β*(1-p)/γ)/β * (-log (1-β*V)) := by
  have hd : 1-β*(V+0) ≠ 0 := by
    rw [add_zero]
    exact (H_den w.hβ w.hβ' hv'.le).ne'
  suffices log (1+U) ≤ ((1-a)*d/a+β*(1-p)/γ)/β * (-log (1-β*(V+0))) by simpa using this
  refine compare_zero (F := fun _ => log (1+U))
    (G := fun e => ((1-a)*d/a+β*(1-p)/γ)/β * (-log (1-β*(V+e))))
    continuousAt_const (by fun_prop (disch := assumption)) ?_
  filter_upwards [self_mem_nhdsWithin,
    mem_nhdsWithin_of_mem_nhds (gt_mem_nhds (sub_pos.mpr hv'))] with e he he'
  change 0 < e at he
  change e < 1-V at he'
  exact w.power_outer o hM hm hu (lt_add_of_pos_right _ he) (add_pos hv he)
    (by linarith only [he'])

#print axioms power_high
end ReducedModel.Asymmetric.LogRates

namespace ReducedModel.Asymmetric.LogRates
open Real Set Filter Topology TailInward

variable {a b β γ p d U : ℝ} {x : ℝ → Triple}
variable (w : LogRates a b β γ p d)
include w

lemma interpolated_low_drift {θ : ℝ} (ht : 0 < θ) (hn : β*(1-p) ≤ θ)
    {v : Triple} (hx : v ∈ orthant) (hy : Equal.y γ v ≤ 1)
    (u z : ℝ) (hu : 0 ≤ u) (huz : u ≤ z) (hf : Recip.filt a b γ v-1 ≤ u)
    (hz : v.2.2-1 ≤ z) :
    -((1-a)*d*u/(1+θ*u)+θ*z/(1+θ*z)) ≤ Recip.speed β γ p v-1 := by
  have hk := (mul_pos (sub_pos.mpr w.ha') w.hd).le
  have hx' : 1-(1-a)*d*u ≤ v.1 := by
    have h := w.state v
    unfold affine at h
    linarith only [h, mul_nonneg w.hb.le (sub_nonneg.mpr hy),
      mul_le_mul_of_nonneg_left hf hk]
  have hD := (sub_pos.mpr w.hβ').trans_le (w.denom hx)
  have hD' : Recip.D β p (Equal.y γ v) v.2.2 ≤ 1+θ*z := by
    have hr : Recip.r p (Equal.y γ v) v.2.2-1 ≤ (1-p)*z := by
      linarith only [r_am w.hp w.hp' (Equal.y_pos γ hx.2) hx.2.2,
        mul_nonneg w.hp (sub_nonneg.mpr hy),
        mul_le_mul_of_nonneg_left hz (sub_nonneg.mpr w.hp')]
    unfold Recip.D
    linarith only [mul_le_mul_of_nonneg_left hr w.hβ,
      mul_le_mul_of_nonneg_right hn (hu.trans huz)]
  have h₁ := add_pos_of_pos_of_nonneg one_pos (mul_nonneg ht.le hu)
  have h₂ : 1+θ*u ≤ 1+θ*z := add_le_add le_rfl (mul_le_mul_of_nonneg_left huz ht.le)
  have h₃ := h₁.trans_le h₂
  calc
    _ ≤ -((1-a)*d*u/(1+θ*z)+θ*z/(1+θ*z)) :=
      neg_le_neg (add_le_add (div_le_div_of_nonneg_left (mul_nonneg hk hu) h₁ h₂) le_rfl)
    _ = (1-(1-a)*d*u)/(1+θ*z)-1 := by
      rw [← add_div]
      field_simp
      ring
    _ ≤ _ := sub_le_sub_right ((div_le_div_of_nonneg_right hx' h₃.le).trans
      (div_le_div_of_nonneg_left hx.1.le hD hD')) 1

theorem interpolated_low {θ : ℝ} (htheta : 0 < θ) (hn : β*(1-p) ≤ θ)
    (o : Recip.Orbit a b β γ p x)
    (hM : limsup (fun t => Equal.y γ (x t)) atTop = 1+U)
    (hu : 0 < U) :
    exp (-(((1-a)*d/a+θ/min a γ)/θ)*log (1+θ*U)) ≤
      liminf (fun t => Equal.y γ (x t)) atTop := by
  let c := ((1-a)*d/a+θ/min a γ)/θ
  have hσ := lt_min w.ha w.hg
  have hk := mul_pos (sub_pos.mpr w.ha') w.hd
  have hc : 0 < c := div_pos (add_pos (div_pos hk w.ha) (div_pos htheta hσ)) htheta
  let F := fun e : ℝ => exp (-c*log (1+θ*(U+e)))
  have hF : ContinuousAt F 0 := by
    have h : ContinuousAt (fun e : ℝ => 1+θ*(U+e)) 0 := by fun_prop
    have hp : 0 < 1+θ*(U+0) := add_pos one_pos (mul_pos htheta (by simpa using hu))
    exact Real.continuous_exp.continuousAt.comp ((h.log hp.ne').const_mul (-c))
  suffices F 0 ≤ liminf (fun t => Equal.y γ (x t)) atTop by
    simpa only [F, c, add_zero] using this
  refine compare_zero (F := F) (G := fun _ => liminf (fun t => Equal.y γ (x t)) atTop)
    hF continuousAt_const ?_
  filter_upwards [self_mem_nhdsWithin] with e he
  change 0 < e at he
  have hj := joint_upper o w.ha w.ha' w.hb w.hg
    (hM.trans_lt (show 1+U < 1+(U+e) by linarith only [he]))
  obtain ⟨t₀,ht₀⟩ := eventually_atTop.mp hj
  have hex : ∃ s, 0 < s ∧ t₀ ≤ s ∧ 1 < Equal.y γ (x s) := by
    by_contra! h
    have h₁ : ∀ᶠ t in atTop, Equal.y γ (x t) ≤ 1 := by
      filter_upwards [eventually_gt_atTop (0:ℝ),eventually_ge_atTop t₀] with t ht ht'
      exact h t ht ht'
    have h₂ := limsup_le_of_le (lower_bounded_y o).isCoboundedUnder_le h₁
    linarith only [h₂,hM,hu]
  obtain ⟨s,hs,hs₀,hys⟩ := hex
  apply le_liminf_of_le (bounded_y o w.ha w.ha' w.hb).isCoboundedUnder_ge
  filter_upwards [eventually_ge_atTop s] with T hT
  rcases le_or_gt 1 (Equal.y γ (x T)) with hyt | hyt
  · have hl : 0 ≤ log (1+θ*(U+e)) :=
      log_nonneg (le_add_of_nonneg_right (mul_nonneg htheta.le (add_pos hu he).le))
    exact (exp_le_one_iff.mpr (mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr hc.le) hl)).trans hyt
  have cy : ContinuousOn (fun t => Equal.y γ (x t)) (Ici 0) :=
    fun t ht => (Equal.y_at (v := x t) γ (o.pos t ht).2).comp_continuousWithinAt (o.cont t ht)
  obtain ⟨t,ht,heq,hle⟩ := last_face cy hs hT hys hyt
  have hbnd := ht₀ t (hs₀.trans ht.1)
  have hh := power_descent (y := fun t => Equal.y γ (x t))
    (h := fun t => Recip.speed β γ p (x t)-1)
    (f := fun t => Recip.filt a b γ (x t)) (z := fun t => (x t).2.2)
    (v := fun t => (x t).2.2*(Equal.y γ (x t)^γ/(x t).2.2^γ-1))
    w.ha w.hg hσ (min_le_left _ _) (min_le_right _ _) htheta hk.le
    (fun u hu => by
      have hy := Equal.y_pos γ (o.pos u hu.le).2
      apply ((o.dy u hu).log hy.ne').congr_deriv
      exact mul_div_cancel_left₀ _ hy.ne')
    (affine_filter o w.ha w.ha' w.hb) o.dz
    (fun u hu => lag_concave (Equal.y_pos γ (o.pos u hu.le).2)
      (o.pos u hu.le).2.2 w.hg w.hg')
    (hs.trans_le ht.1) ht.2 hbnd.2.1 hbnd.2.2 (add_pos hu he) hle
    (fun u hu => w.interpolated_low_drift htheta hn (o.pos u ((hs.le.trans ht.1).trans hu.1)) (hle u hu))
  rw [heq, log_one, zero_sub, ← neg_mul] at hh
  exact (exp_le_exp.mpr hh).trans (exp_log (Equal.y_pos γ (o.pos T (hs.le.trans hT)).2)).le

#print axioms interpolated_low

lemma power_low_drift {v : Triple} (hx : v ∈ orthant) (hy : Equal.y γ v ≤ 1)
    (u z : ℝ) (hu : 0 ≤ u) (huz : u ≤ z) (hf : Recip.filt a b γ v-1 ≤ u)
    (hz : v.2.2-1 ≤ z) :
    -((1-a)*d*u/(1+β*u)+β*z/(1+β*z)) ≤ Recip.speed β γ p v-1 := by
  exact w.interpolated_low_drift w.hβp
    (mul_le_of_le_one_right w.hβ (sub_le_self 1 w.hp)) hx hy u z hu huz hf hz

theorem power_low (o : Recip.Orbit a b β γ p x)
    (hM : limsup (fun t => Equal.y γ (x t)) atTop = 1+U)
    (hu : 0 < U) :
    exp (-(((1-a)*d/a+β/min a γ)/β)*log (1+β*U)) ≤
      liminf (fun t => Equal.y γ (x t)) atTop := by
  exact w.interpolated_low w.hβp (mul_le_of_le_one_right w.hβ (sub_le_self 1 w.hp)) o hM hu

#print axioms power_low
end ReducedModel.Asymmetric.LogRates

namespace ReducedModel.Asymmetric.LogRates
open Real Filter Topology TailInward

/-- Rescale the two coefficients to a common exponent c = 1/K. -/
private lemma power_bounds_false {β θ K J U V : ℝ}
    (hb : 0 < β) (hb' : β < 1) (hK : 0 < K) (hK' : K ≤ 1)
    (htheta : 0 < θ) (htheta' : θ ≤ β) (hmix : K*(1-θ) ≤ 1-β)
    (hprod : K*J ≤ 1) (hu : 0 < U) (hv' : V < 1)
    (hlo : exp (-(J/θ)*log (1+θ*U)) ≤ 1-V)
    (hhi : log (1+U) ≤ K/β * (-log (1-β*V))) : False := by
  let c := 1/K
  have hc : 1 ≤ c := (le_div_iff₀ hK).mpr (by rw [one_mul]; exact hK')
  have hJ : J ≤ c := (le_div_iff₀ hK).mpr (by rw [mul_comm]; exact hprod)
  have hl : 0 ≤ log (1+θ*U) :=
    log_nonneg (le_add_of_nonneg_right (mul_pos htheta hu).le)
  have hlo' : exp (-(c/θ)*log (1+θ*U)) ≤ 1-V :=
    (exp_le_exp.mpr (mul_le_mul_of_nonneg_right
      (neg_le_neg (div_le_div_of_nonneg_right hJ htheta.le)) hl)).trans hlo
  have hid : (β*c)*(K/β) = 1 := by
    calc
      _ = (β*(K/β))*c := by ring
      _ = K*c := by rw [mul_div_cancel₀ _ hb.ne']
      _ = 1 := by unfold c; rw [mul_div_cancel₀ _ hK.ne']
  have ht := mul_le_mul_of_nonneg_left hhi (mul_pos hb (one_pos.trans_le hc)).le
  rw [← mul_assoc, hid, one_mul] at ht
  have hlog : log (1-β*V) ≤ -(β*c)*log (1+U) := by linarith only [ht]
  have hhi' := exp_le_exp.mpr hlog
  rw [exp_log (H_den hb.le hb' hv'.le)] at hhi'
  have hmix' : 1+β*c ≤ θ+c := by
    have hm : 1-θ ≤ (1-β)*c := by
      unfold c
      rw [← mul_div_assoc, mul_one]
      exact (le_div_iff₀ hK).mpr (by rw [mul_comm]; exact hmix)
    linarith only [hm]
  have hface := interpolated_face hb htheta (htheta'.trans_lt hb') hc hmix' hu
  have hF : (1-exp (-(β*c)*log (1+U)))/β ≤ V :=
    (div_le_iff₀ hb).mpr (by linarith only [hhi'])
  exact hface.not_ge (hF.trans (by linarith only [hlo']))

variable {a b β γ p d : ℝ}
variable (w : LogRates a b β γ p d)
include w

/-- Positivity of the lower limit is a consequence of the descent estimate. -/
theorem interpolated_attracts {θ : ℝ} (htheta : 0 < θ) (hn : β*(1-p) ≤ θ)
    (htheta' : θ ≤ β) (hmix : ((1-a)*d/a+β*(1-p)/γ)*(1-θ) ≤ 1-β)
    (hprod : ((1-a)*d/a+β*(1-p)/γ)*((1-a)*d/a+θ/min a γ) ≤ 1) :
    Attracts (Recip.Orbit a b β γ p) unitState := by
  apply w.attracts_of_y
  intro x o
  let M := limsup (fun t => Equal.y γ (x t)) atTop
  let m := liminf (fun t => Equal.y γ (x t)) atTop
  have hm : m = 1-(1-m) := (sub_sub_cancel _ _).symm
  have hM : M = 1+(M-1) := by ring
  have hsup : M ≤ 1 := by
    by_contra! h
    have hu := sub_pos.mpr h
    have hv : 0 < 1-m := sub_pos.mpr (lt_of_not_ge (w.oneSideHigh o hM hu))
    have hl := w.interpolated_low htheta hn o hM hu
    have hmpos : 0 < m := (exp_pos _).trans_le hl
    have hv' : 1-m < 1 := sub_lt_self _ hmpos
    have hh := w.power_high o hM hm hu hv hv'
    have hK : 0 < (1-a)*d/a+β*(1-p)/γ := add_pos_of_pos_of_nonneg
      (div_pos (mul_pos (sub_pos.mpr w.ha') w.hd) w.ha)
      (div_nonneg (mul_nonneg w.hβ (sub_nonneg.mpr w.hp')) w.hg.le)
    exact power_bounds_false w.hβp w.hβ' hK w.hsmall htheta htheta' hmix hprod hu hv'
      (hl.trans hm.le) hh
  have hinf : 1 ≤ m := le_of_not_gt (fun h => w.oneSideLow o hm (sub_pos.mpr h) hsup)
  exact tendsto_of_le_liminf_of_limsup_le hinf hsup (bounded_y o w.ha w.ha' w.hb)
    (lower_bounded_y o)

#print axioms interpolated_attracts

theorem power_attracts
    (hprod : ((1-a)*d/a+β*(1-p)/γ)*((1-a)*d/a+β/min a γ) ≤ 1) :
    Attracts (Recip.Orbit a b β γ p) unitState := by
  exact w.interpolated_attracts w.hβp (mul_le_of_le_one_right w.hβ (sub_le_self 1 w.hp))
    le_rfl (mul_le_of_le_one_left (sub_pos.mpr w.hβ').le w.hsmall) hprod

#print axioms power_attracts
end ReducedModel.Asymmetric.LogRates

namespace ReducedModel.Asymmetric
open Set Filter Topology

/-- A positive energy margin on a small sphere prevents first contact.
Only the derivative along the trajectory at positive times inside the
given neighborhood is needed. -/
theorem local_trap {e : Triple} {E : Triple → ℝ} (he : E e = 0) (hc : ContinuousAt E e)
    (hs : ∀ᶠ v in 𝓝 e, ContinuousAt E v ∧ (v ≠ e → 0 < E v))
    {r : ℝ} (hr : 0 < r) {ε : ℝ} (hε : 0 < ε) :
    ∃ δ > 0, ∀ u : ℝ → Triple, ContinuousOn u (Ici 0) → dist (u 0) e < δ →
      (∀ t, 0 < t → dist (u t) e < r →
        ∃ q, q ≤ 0 ∧ HasDerivAt (fun s => E (u s)) q t) →
      ∀ t ≥ 0, dist (u t) e < ε := by
  obtain ⟨η,hη,hgood⟩ := Metric.eventually_nhds_iff.mp hs
  obtain ⟨ρ,hρ,hsmall⟩ := exists_between (lt_min hε (lt_min hr hη))
  obtain ⟨hρε,hsmall'⟩ := lt_min_iff.mp hsmall
  obtain ⟨hρr,hρη⟩ := lt_min_iff.mp hsmall'
  have hlocal (v : Triple) (hv : v ∈ Metric.closedBall e ρ) :
      ContinuousAt E v ∧ (v ≠ e → 0 < E v) :=
    hgood ((Metric.mem_closedBall.mp hv).trans_lt hρη)
  have hcont : ContinuousOn E (Metric.closedBall e ρ) :=
    fun v hv => (hlocal v hv).1.continuousWithinAt
  obtain ⟨c,hc₀,hmargin⟩ := StrictEnergy.margin (e := e) (isCompact_closedBall e ρ)
    (Subset.rfl) hcont (fun v hv => (hlocal v hv).2) hρ
  have hnear : ∀ᶠ v in 𝓝 e, E v < c :=
    hc.eventually (gt_mem_nhds (show E e < c by rw [he]; exact hc₀))
  obtain ⟨δ,hδ,henergy⟩ := Metric.eventually_nhds_iff.mp hnear
  refine ⟨min ρ δ,lt_min hρ hδ,?_⟩
  intro u hu hi hd t ht
  obtain ⟨hiρ,hiδ⟩ := lt_min_iff.mp hi
  by_contra! hout
  let D : ℝ → ℝ := fun s => dist (u s) e
  have hdist : Continuous (fun v : Triple => dist v e) := continuous_id.dist continuous_const
  have hD : ContinuousOn D (Ici 0) := hdist.comp_continuousOn hu
  have hit (s : ℝ) (hs : 0 ≤ s) (hds : ρ ≤ D s) : ∃ v ∈ Icc 0 s, D v = ρ :=
    intermediate_value_Icc hs (hD.mono Icc_subset_Ici_self)
      (show ρ ∈ Icc (D 0) (D s) from ⟨hiρ.le,hds⟩)
  let S := Ici (0 : ℝ) ∩ D ⁻¹' ({ρ} : Set ℝ)
  have hclosed : IsClosed S :=
    hD.preimage_isClosed_of_isClosed isClosed_Ici isClosed_singleton
  obtain ⟨s,hs,hes⟩ := hit t ht (hρε.le.trans hout)
  let T := sInf S
  have hmin : IsLeast S T :=
    hclosed.isLeast_csInf ⟨s,hs.1,hes⟩ ⟨0,fun _ hv => hv.1⟩
  have hT : 0 ≤ T := hmin.1.1
  have heT : D T = ρ := hmin.1.2
  have hbox (s : ℝ) (hs : s ∈ Icc 0 T) : u s ∈ Metric.closedBall e ρ := by
    change D s ≤ ρ
    by_contra! h
    obtain ⟨v,hv,hev⟩ := hit s hs.1 h.le
    have hTv := hmin.2 (show v ∈ S from ⟨hv.1,hev⟩)
    have hst := le_antisymm hs.2 (hTv.trans hv.2)
    exact h.ne ((congrArg D hst).trans heT).symm
  have hc' : ContinuousOn (fun s => E (u s)) (Icc 0 T) :=
    hcont.comp (hu.mono Icc_subset_Ici_self) (fun _ hv => hbox _ hv)
  have hder (s : ℝ) (hs : s ∈ interior (Icc 0 T)) :
      ∃ q, q ≤ 0 ∧ HasDerivAt (fun v => E (u v)) q s := by
    have hds := Metric.mem_closedBall.mp (hbox s (interior_subset hs))
    rw [interior_Icc] at hs
    exact hd s hs.1 (hds.trans_lt hρr)
  have hanti : AntitoneOn (fun s => E (u s)) (Icc 0 T) := by
    apply antitoneOn_of_deriv_nonpos (convex_Icc _ _) hc'
    · intro s hs
      obtain ⟨_,_,hq⟩ := hder s hs
      exact hq.differentiableAt.differentiableWithinAt
    · intro s hs
      obtain ⟨q,hq,hq'⟩ := hder s hs
      exact hq'.deriv.le.trans hq
  have hlow := hmargin (u T) (hbox T (right_mem_Icc.mpr hT)) heT.ge
  have hhigh : E (u T) ≤ E (u 0) := hanti (left_mem_Icc.mpr hT) (right_mem_Icc.mpr hT) hT
  exact (henergy hiδ).not_ge (hlow.trans hhigh)

#print axioms local_trap
end ReducedModel.Asymmetric

namespace ReducedModel.Asymmetric
open Real

noncomputable def localE (a k β γ y f z : ℝ) :=
  (1-β+β*z)*(y-1-log y)+k/(2*a)*(f-1)^2+β/(2*γ)*(z-1)^2

/-- The zero-power multiplier uses only the affine state identity. -/
private lemma local_multiplier {a b β γ d : ℝ} {q : Triple}
    (ha : 0 < a) (ha' : a < 1) (hb : 0 < b)
    (hβ : 0 < β) (hβ' : β < 1) (hd : d = b/a) (hq : q ∈ orthant) :
    (1-β+β*q.2.2)*(Recip.speed β γ 0 q-1) =
      -b*(Equal.y γ q-1)-(1-a)*d*(Recip.filt a b γ q-1)-β*(q.2.2-1) := by
  have hD := add_pos (sub_pos.mpr hβ') (mul_pos hβ hq.2.2)
  have hs : Recip.speed β γ 0 q = q.1/(1-β+β*q.2.2) := by
    simp [Recip.speed, Recip.D, Recip.r]
  rw [hs, mul_sub, mul_div_cancel₀ _ hD.ne', mul_one, hd, affine_eq ha ha' hb γ q]
  unfold affine
  ring

/-- Derivative of the local energy along a normalized positive orbit. -/
theorem local_deriv {a b β γ d t : ℝ} {x : ℝ → Triple}
    (o : Recip.Orbit a b β γ 0 x) (ha : 0 < a) (ha' : a < 1) (hb : 0 < b)
    (hg : 0 < γ) (hβ : 0 < β) (hβ' : β < 1) (hd : d = b/a) (ht : 0 < t) :
    let k := (1-a)*d
    let y := fun s => Equal.y γ (x s)
    let f := fun s => Recip.filt a b γ (x s)
    let z := fun s => (x s).2.2
    let v := z t*(y t^γ/z t^γ-1)
    HasDerivAt (fun s => localE a k β γ (y s) (f s) (z s))
      (β*v*(y t-1-log (y t)) +
        ((y t-1)*(-b*(y t-1)-k*(f t-1)-β*(z t-1)) +
          k*(f t-1)*(y t-f t) + β/γ*(z t-1)*v)) t := by
  intro k y f z v
  let h := Recip.speed β γ 0 (x t)-1
  have hy : 0 < y t := Equal.y_pos γ (o.pos t ht.le).2
  have dy : HasDerivAt y (y t*h) t := o.dy t ht
  have df : HasDerivAt f (a*(y t-f t)) t := TailInward.affine_filter o ha ha' hb t ht
  have dz : HasDerivAt z v t := o.dz t ht
  have hmul : (1-β+β*z t)*h = -b*(y t-1)-k*(f t-1)-β*(z t-1) :=
    local_multiplier (γ := γ) ha ha' hb hβ hβ' hd (o.pos t ht.le)
  have dlog : HasDerivAt (fun s => log (y s)) h t := by
    apply (dy.log hy.ne').congr_deriv
    exact mul_div_cancel_left₀ _ hy.ne'
  have dL : HasDerivAt (fun s => y s-1-log (y s)) ((y t-1)*h) t := by
    apply ((dy.sub_const 1).sub dlog).congr_deriv
    ring
  have dD : HasDerivAt (fun s => 1-β+β*z s) (β*v) t := (dz.const_mul β).const_add (1-β)
  have dF : HasDerivAt (fun s => k/(2*a)*(f s-1)^2)
      (k*(f t-1)*(y t-f t)) t := by
    apply (((df.sub_const 1).pow 2).const_mul (k/(2*a))).congr_deriv
    norm_num
    field_simp
  have dZ : HasDerivAt (fun s => β/(2*γ)*(z s-1)^2)
      (β/γ*(z t-1)*v) t := by
    apply (((dz.sub_const 1).pow 2).const_mul (β/(2*γ))).congr_deriv
    norm_num
    field_simp
  apply (((dD.mul dL).add dF).add dZ).congr_deriv
  rw [← hmul]
  ring

#print axioms local_deriv
end ReducedModel.Asymmetric

namespace ReducedModel.Asymmetric
open Real

/- The linear approximation to the scaled z derivative is an upper
bound, and its error is at most quadratic in the difference. -/
private lemma local_lag_bounds {y z γ : ℝ} (hg : 0 < γ) (hg' : γ ≤ 1)
    (hy : 0 < y) (hz : 0 < z) :
    0 ≤ y-z-z*(y^γ/z^γ-1)/γ ∧
      y-z-z*(y^γ/z^γ-1)/γ ≤ (y-z)^2/y := by
  constructor
  · apply sub_nonneg.mpr
    apply (div_le_iff₀ hg).mpr
    rw [mul_comm (y-z)]
    exact lag_concave hy hz hg hg'
  have h₁ := log_le_sub_one_of_pos (div_pos (rpow_pos_of_pos hy γ) (rpow_pos_of_pos hz γ))
  rw [log_div (rpow_pos_of_pos hy γ).ne' (rpow_pos_of_pos hz γ).ne',
    log_rpow hy, log_rpow hz] at h₁
  have h₂ := log_le_sub_one_of_pos (div_pos hz hy)
  rw [log_div hz.ne' hy.ne'] at h₂
  have h₃ : γ*(1-z/y) ≤ y^γ/z^γ-1 := by
    linarith only [h₁, mul_le_mul_of_nonneg_left h₂ hg.le]
  have h₄ : z*(1-z/y) ≤ z*(y^γ/z^γ-1)/γ := by
    apply (le_div_iff₀ hg).mpr
    linarith only [mul_le_mul_of_nonneg_left h₃ hz.le]
  calc
    _ ≤ y-z-z*(1-z/y) := sub_le_sub_left h₄ (y-z)
    _ = (y-z)^2/y := by field_simp

theorem local_sign {y z f k b β γ : ℝ}
    (hβ : 0 < β) (hg : 0 < γ) (hg' : γ ≤ 1)
    (hy : 0 < y) (hz : 0 < z) (hY : |y-1| < 1/2)
    (hZ : |z-1| < min (b/(8*β)) (1/8)) :
    (y-1)*(-b*(y-1)-k*(f-1)-β*(z-1)) + k*(f-1)*(y-f) +
      β/γ*(z-1)*(z*(y^γ/z^γ-1)) ≤
      -(b/2)*(y-1)^2-k*(f-1)^2-β/2*(z-1)^2 := by
  let R := z*(y^γ/z^γ-1)/γ
  have hR : 0 ≤ y-z-R ∧ y-z-R ≤ (y-z)^2/y := local_lag_bounds hg hg' hy hz
  have hfloor : 1/2 ≤ y := by linarith only [(abs_lt.mp hY).1]
  have hgap : y-z-R ≤ 4*((y-1)^2+(z-1)^2) := by
    apply hR.2.trans
    apply (div_le_iff₀ hy).mpr
    linarith only [sq_nonneg (y+z-2), mul_le_mul_of_nonneg_left hfloor
      (add_nonneg (sq_nonneg (y-1)) (sq_nonneg (z-1)))]
  obtain ⟨hz₁,hz₂⟩ := lt_min_iff.mp hZ
  have ht := (lt_div_iff₀ (show 0 < 8*β by positivity)).mp hz₁
  have hsmall : β*(1-z)*(y-z-R) ≤ b/2*(y-1)^2+β/2*(z-1)^2 := by
    have h₁ : 1-z ≤ |z-1| := by linarith only [neg_le_abs (z-1)]
    have h₂ := mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left h₁ hβ.le) hR.1
    have h₃ := mul_le_mul_of_nonneg_left hgap (mul_nonneg hβ.le (abs_nonneg (z-1)))
    linarith only [h₂, h₃, mul_le_mul_of_nonneg_right ht.le (sq_nonneg (y-1)),
      mul_le_mul_of_nonneg_right hz₂.le (mul_nonneg hβ.le (sq_nonneg (z-1)))]
  have hi : β/γ*(z-1)*(z*(y^γ/z^γ-1)) = β*(z-1)*R := by
    unfold R
    ring
  rw [hi]
  linarith only [hsmall]

#print axioms local_sign
end ReducedModel.Asymmetric

namespace ReducedModel.Asymmetric
open Real Filter Set Topology

private lemma entropy_small {y : ℝ} (hy : 0 < y) (hY : |y-1| < 1/2) :
    y-1-log y ≤ 2*(y-1)^2 := by
  have ht : y*(y-1-log y) ≤ (y-1)^2 := by
    linarith only [mul_le_mul_of_nonneg_left (one_sub_inv_le_log_of_pos hy) hy.le,
      mul_inv_cancel₀ hy.ne']
  have hb : 1/2 ≤ y := by linarith only [(abs_lt.mp hY).1]
  have hn := sub_nonneg.mpr (log_le_sub_one_of_pos hy)
  linarith only [ht,mul_le_mul_of_nonneg_right hb hn]

private lemma local_negative {y z f k b β γ : ℝ}
    (hb : 0<b) (hk : 0<k) (hβ : 0<β) (hg : 0<γ) (hg' : γ≤1)
    (hy : 0<y) (hz : 0<z) (hY : |y-1| < 1/2) (hZ : |z-1| < min (b/(8*β)) (1/8))
    (hv : β*(z*(y^γ/z^γ-1)) < b/4) :
    β*(z*(y^γ/z^γ-1))*(y-1-log y) +
      ((y-1)*(-b*(y-1)-k*(f-1)-β*(z-1)) + k*(f-1)*(y-f) +
      β/γ*(z-1)*(z*(y^γ/z^γ-1))) ≤ 0 := by
  have hn := sub_nonneg.mpr (log_le_sub_one_of_pos hy)
  have h := local_sign (f := f) (k := k) hβ hg hg' hy hz hY hZ
  linarith only [h, mul_le_mul_of_nonneg_right hv.le hn,
    mul_le_mul_of_nonneg_left (entropy_small hy hY) hb.le, mul_nonneg hk.le (sq_nonneg (f-1)),
    mul_nonneg hβ.le (sq_nonneg (z-1))]

private lemma local_positive {a k β γ : ℝ} (ha : 0<a) (hk : 0<k) (hβ : 0<β)
    (hβ' : β<1) (hg : 0<γ) {v : Triple} (hy : 0<v.1) (hz : 0<v.2.2)
    (hv : v ≠ unitState) : 0 < localE a k β γ v.1 v.2.1 v.2.2 := by
  have hD := add_pos (sub_pos.mpr hβ') (mul_pos hβ hz)
  have hc := div_pos hk (mul_pos (by norm_num : (0:ℝ)<2) ha)
  have hd := div_pos hβ (mul_pos (by norm_num : (0:ℝ)<2) hg)
  have hf := mul_nonneg hc.le (sq_nonneg (v.2.1-1))
  have ht := mul_nonneg hd.le (sq_nonneg (v.2.2-1))
  unfold localE
  by_cases he : v.1=1
  · rw [he, log_one, sub_self, sub_zero, mul_zero, zero_add]
    by_cases he' : v.2.1=1
    · have hh : v.2.2 ≠ 1 := fun h => hv (Prod.ext he (Prod.ext he' h))
      exact add_pos_of_nonneg_of_pos hf (mul_pos hd (sq_pos_of_ne_zero (sub_ne_zero.mpr hh)))
    exact add_pos_of_pos_of_nonneg (mul_pos hc (sq_pos_of_ne_zero (sub_ne_zero.mpr he'))) ht
  exact add_pos_of_pos_of_nonneg (add_pos_of_pos_of_nonneg
    (mul_pos hD (sub_pos.mpr (log_lt_sub_one_of_pos hy he))) hf) ht

namespace LogRates
variable {a b β γ p d : ℝ}
variable (w : LogRates a b β γ p d)
include w

/-- A local energy for p = 0. No smallness of the two coefficients is used
in the derivative estimate. -/
theorem stable_zero (hp : p = 0) : Stable (Recip.Orbit a b β γ p) unitState := by
  subst p
  let k := (1-a)*d
  have hk : 0 < k := mul_pos (sub_pos.mpr w.ha') w.hd
  let E : Triple → ℝ := fun v => localE a k β γ v.1 v.2.1 v.2.2
  let Y : Triple → ℝ := fun v => v.1
  let Z : Triple → ℝ := fun v => v.2.2
  let rate : Triple → ℝ := fun v => β*(Z v*((Y v)^γ/(Z v)^γ-1))
  have hE : E unitState = 0 := by simp [E,localE,unitState]
  have cy : Continuous Y := continuous_fst
  have cz : Continuous Z := continuous_snd.snd
  have hy : Y unitState = 1 := rfl
  have hz : Z unitState = 1 := rfl
  have cE (v : Triple) (hv : 0 < v.1) : ContinuousAt E v := by
    unfold E localE
    fun_prop (disch := exact hv.ne')
  have hy₀ : 0 < Y unitState := one_pos
  have hz₀ : 0 < Z unitState := one_pos
  have hs : ∀ᶠ v in 𝓝 unitState, ContinuousAt E v ∧ (v ≠ unitState → 0 < E v) := by
    filter_upwards [cy.continuousAt.eventually (lt_mem_nhds hy₀),
      cz.continuousAt.eventually (lt_mem_nhds hz₀)] with v hyv hzv
    exact ⟨cE v hyv,local_positive w.ha hk w.hβp w.hβ' w.hg hyv hzv⟩
  have cr : ContinuousAt rate unitState := by
    have hZ : Z unitState ^ γ ≠ 0 := (rpow_pos_of_pos hz₀ γ).ne'
    have hquot := (cy.continuousAt.rpow_const (p := γ) (Or.inr w.hg.le)).div
      (cz.continuousAt.rpow_const (p := γ) (Or.inr w.hg.le)) hZ
    exact (cz.continuousAt.mul (hquot.sub_const 1)).const_mul β
  have hr : rate unitState < b/4 := by
    simp only [rate,hy,hz,one_rpow,div_one,sub_self,mul_zero]
    exact div_pos w.hb (by norm_num)
  have hY : |Y unitState-1| < 1/2 := by rw [hy]; norm_num
  have hZ : |Z unitState-1| < min (b/(8*β)) (1/8) := by
    rw [hz,sub_self,abs_zero]
    exact lt_min (div_pos w.hb (mul_pos (by norm_num) w.hβp)) (by norm_num)
  have hbnd : ∀ᶠ v in 𝓝 unitState, |Y v-1| < 1/2 ∧
      |Z v-1| < min (b/(8*β)) (1/8) ∧ rate v < b/4 :=
    ((cy.continuousAt.sub_const 1).abs.eventually (gt_mem_nhds hY)).and
      (((cz.continuousAt.sub_const 1).abs.eventually (gt_mem_nhds hZ)).and
        (cr.eventually (gt_mem_nhds hr)))
  obtain ⟨r,hr₀,hrate⟩ := Metric.eventually_nhds_iff.mp hbnd
  intro ε hε
  obtain ⟨η,hη,hclose⟩ := w.recover_close hε
  obtain ⟨δ,hδ,htrap⟩ := local_trap hE (cE unitState one_pos) hs hr₀ hη
  let F : Triple → Triple := fun v => (Equal.y γ v,Recip.filt a b γ v,v.2.2)
  have hd : unitState ∈ Equal.domain := ⟨one_pos,one_pos⟩
  have hF : ContinuousAt F unitState :=
    (Equal.y_at γ hd).prodMk ((Recip.filt_at a b γ hd).prodMk continuousAt_snd.snd)
  have hF₀ : F unitState = unitState := by simp [F,Recip.filt,Equal.S,Equal.y,unitState]
  obtain ⟨s,hs₀,hstart⟩ := Metric.continuousAt_iff.mp hF δ hδ
  refine ⟨s,hs₀,?_⟩
  intro x o hi t ht
  have hc : ContinuousOn (fun t => F (x t)) (Ici 0) := by
    intro u hu
    have hv := (o.pos u hu).2
    exact ((Equal.y_at γ hv).prodMk
      ((Recip.filt_at a b γ hv).prodMk continuousAt_snd.snd)).comp_continuousWithinAt (o.cont u hu)
  have hi' : dist (F (x 0)) unitState < δ := by
    simpa only [hF₀] using hstart hi
  have hl : dist (F (x t)) unitState < η := by
    refine htrap (fun t => F (x t)) hc hi' ?_ t ht
    intro u hu h₀
    obtain ⟨h₁,h₂,h₃⟩ := hrate h₀
    have hv := o.pos u hu.le
    exact ⟨_,local_negative (f := Recip.filt a b γ (x u)) w.hb hk w.hβp w.hg w.hg'
      (Equal.y_pos γ hv.2) hv.2.2 h₁ h₂ h₃,
      local_deriv o w.ha w.ha' w.hb w.hg w.hβp w.hβ' w.hd' hu⟩
  rw [Prod.dist_eq,Prod.dist_eq] at hl
  exact hclose _ (o.pos t ht) (max_lt_iff.mp hl).1
    (max_lt_iff.mp (max_lt_iff.mp hl).2).1 (max_lt_iff.mp (max_lt_iff.mp hl).2).2

#print axioms stable_zero
end LogRates
end ReducedModel.Asymmetric

namespace ReducedModel.Asymmetric.LogRates
variable {a b β γ p d : ℝ}
variable (w : LogRates a b β γ p d)
include w

/-- With positive saturation, if the upper coefficient equals one, the product condition forces
p = 0. The local energy applies exactly in the missing case. -/
theorem power_stable
    (hprod : ((1-a)*d/a+β*(1-p)/γ)*((1-a)*d/a+β/min a γ) ≤ 1) :
    Stable (Recip.Orbit a b β γ p) unitState := by
  rcases w.hsmall.eq_or_lt with he | hlt
  · apply w.stable_zero
    rw [he,one_mul] at hprod
    by_contra hp
    have hp' := lt_of_le_of_ne w.hp (Ne.symm hp)
    have h₁ := div_lt_div_of_pos_right
      (mul_lt_of_lt_one_right w.hβp (sub_lt_self 1 hp')) w.hg
    have h₂ := div_le_div_of_nonneg_left w.hβ (lt_min w.ha w.hg) (min_le_right a γ)
    linarith only [he,hprod,h₁,h₂]
  exact w.stable hlt

#print axioms power_stable
end ReducedModel.Asymmetric.LogRates

namespace ReducedModel
open Filter Topology
noncomputable section

def powerCondition (a b β γ p : ℝ) : Prop :=
  a < 1 ∧ γ ≤ 1 ∧ (1-a)*(b/a)/a+β*(1-p)/γ ≤ 1 ∧
    ((1-a)*(b/a)/a+β*(1-p)/γ)*((1-a)*(b/a)/a+β/min a γ) ≤ 1

variable {l δ μ τ h γ p : ℝ}

/-- The same upper comparison with an adjustable denominator during descent. -/
def interpolatedCondition (a b β γ p : ℝ) : Prop :=
  a < 1 ∧ γ ≤ 1 ∧ (1-a)*(b/a)/a+β*(1-p)/γ ≤ 1 ∧
    ∃ θ : ℝ, β*(1-p) ≤ θ ∧ θ ≤ β ∧
      ((1-a)*(b/a)/a+β*(1-p)/γ)*(1-θ) ≤ 1-β ∧
      ((1-a)*(b/a)/a+β*(1-p)/γ)*((1-a)*(b/a)/a+θ/min a γ) ≤ 1

/-- Eliminate the auxiliary coefficient when the upper coefficient is positive. -/
theorem interpolation_iff {K T B β σ : ℝ} (hs : 0 < σ) (hK : 0 < K)
    (hK' : K ≤ 1) (hb : B ≤ β) (hb' : β < 1) :
    (∃ θ : ℝ, B ≤ θ ∧ θ ≤ β ∧ K*(1-θ) ≤ 1-β ∧ K*(T+θ/σ) ≤ 1) ↔
      K*(T+B/σ) ≤ 1 ∧ K*(1+σ*T) ≤ 1-β+σ := by
  have he (t : ℝ) : K*(T+t/σ) ≤ 1 ↔ K*t ≤ σ*(1-K*T) := by
    rw [mul_add, ← mul_div_assoc, ← le_sub_iff_add_le', div_le_iff₀ hs, mul_comm _ σ]
  constructor
  · rintro ⟨θ,hbθ,_,hm,hp⟩
    exact ⟨(he B).mpr ((mul_le_mul_of_nonneg_left hbθ hK.le).trans ((he θ).mp hp)),
      by linarith only [hm, (he θ).mp hp]⟩
  rintro ⟨hp,hm⟩
  by_cases h : K*(1-B) ≤ 1-β
  · exact ⟨B,le_rfl,hb,h,hp⟩
  let θ := 1-(1-β)/K
  have hid : K*θ = K-(1-β) := by
    unfold θ
    rw [mul_sub, mul_one, mul_div_cancel₀ _ hK.ne']
  refine ⟨θ, ?_, ?_, by linarith only [hid], (he θ).mpr ?_⟩
  · apply le_of_mul_le_mul_left _ hK
    linarith only [lt_of_not_ge h, hid]
  · apply le_of_mul_le_mul_left _ hK
    linarith only [hid, mul_le_of_le_one_left (sub_pos.mpr hb').le hK']
  linarith only [hm,hid]

#print axioms interpolation_iff

lemma power_to_interpolated {a b β γ p : ℝ} (hβ : 0 ≤ β) (hβ' : β < 1)
    (hp : 0 ≤ p) (hc : powerCondition a b β γ p) : interpolatedCondition a b β γ p :=
  ⟨hc.1,hc.2.1,hc.2.2.1,β,mul_le_of_le_one_right hβ (sub_le_self 1 hp),le_rfl,
    mul_le_of_le_one_left (sub_pos.mpr hβ').le hc.2.2.1,hc.2.2.2⟩

/-- A sufficient condition with a freely chosen downward coefficient. -/
theorem stability_interpolated (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 ≤ h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ))
    (hbound : interpolatedCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
      (1-1/(1+h*bridgeQ l δ μ τ h)) γ p) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  rcases le_or_gt 1 p with hp₁ | hp₁
  · exact global_high_power hl hδ hμ hτ hh hγ hr hp₁
  rcases hh.eq_or_lt with h0 | hpos
  · exact stability_uniform hl hδ hμ hτ hh hγ hp hr (Or.inr (Or.inl h0.symm))
  obtain ⟨hv,hq,he₁,he₂⟩ := bridge_equilibrium hl hδ hμ hτ hh hr
  let v := bridgeV l δ μ τ h
  let z := bridgeQ l δ μ τ h
  have hz : 0 < z := hq
  have hβ : 0 ≤ 1-1/(1+h*z) := sub_nonneg.mpr
    ((div_le_one (by positivity)).mpr (le_add_of_nonneg_right (mul_nonneg hh hz.le)))
  have hβ' : 1-1/(1+h*z) < 1 := sub_lt_self _ (by positivity)
  have hβp : 0 < 1-1/(1+h*z) :=
    sub_pos.mpr ((div_lt_one (by positivity)).mpr (lt_add_of_pos_right _ (mul_pos hpos hz)))
  have ha := div_pos hδ hμ
  have hb := div_pos hq hv
  have w : Asymmetric.LogRates (δ/μ) (z/v) (1-1/(1+h*z)) γ p ((z/v)/(δ/μ)) :=
    ⟨ha,hbound.1,hb,hβ,hβ',hγ,hp,hp₁.le,div_pos hb ha,rfl,hbound.2.1,hβp,hbound.2.2.1⟩
  obtain ⟨θ,hlow,hupp,hmix,hprod⟩ := hbound.2.2.2
  have hθ := (mul_pos hβp (sub_pos.mpr hp₁)).trans_le hlow
  have hs : Stable (Recip.Orbit (δ/μ) (z/v) (1-1/(1+h*z)) γ p) unitState := by
    rcases w.hsmall.eq_or_lt with he | hlt
    · rw [he,one_mul] at hmix
      have heq : θ = 1-1/(1+h*z) := by linarith only [hupp,hmix]
      rw [heq] at hprod
      exact w.power_stable hprod
    exact w.stable hlt
  have hu : recover v z unitState = (v,1,z) := by simp [recover,unitState]
  have hn : normalize v z (v,1,z) = unitState := by
    simp [normalize,unitState,show v ≠ 0 from hv.ne',hz.ne']
  constructor
  · intro ε hε
    obtain ⟨η,hη,hrec⟩ := Metric.continuousAt_iff.mp
      ((recover_cont v z).continuousAt (x := unitState)) ε hε
    obtain ⟨d,hd,hstable⟩ := hs η hη
    obtain ⟨d',hd',hnorm⟩ := Metric.continuousAt_iff.mp
      ((normalize_cont v z).continuousAt (x := (v,1,z))) d hd
    refine ⟨d',hd',?_⟩
    intro x hx hi t ht
    change dist (x 0) (v,1,z) < d' at hi
    have h₀ : dist (scaled μ v z x 0) unitState < d := by
      simpa only [scaled, zero_div, hn] using hnorm hi
    have h₁ := hstable _ (Recip.scaled_orbit hx hγ hμ hv hq hh he₁ he₂) h₀ (μ*t)
      (mul_nonneg hμ.le ht)
    have hv' : 0 < v := hv
    change dist (x t) (v,1,z) < ε
    change dist (scaled μ v z x (μ*t)) unitState < η at h₁
    simpa only [hu, recover_scaled hμ hv' hz] using hrec h₁
  · intro x hx
    have ht : Tendsto (fun t : ℝ => μ*t) atTop atTop := tendsto_id.const_mul_atTop hμ
    have h₁ := (w.interpolated_attracts hθ hlow hupp hmix hprod _
      (Recip.scaled_orbit hx hγ hμ hv hq hh he₁ he₂)).comp ht
    have h₂ := (recover_cont v z).continuousAt.tendsto.comp h₁
    have hv' : 0 < v := hv
    change Tendsto x atTop (𝓝 (v,1,z))
    change Tendsto (fun t => recover v z (scaled μ v z x (μ*t))) atTop
      (𝓝 (recover v z unitState)) at h₂
    simpa only [hu, recover_scaled hμ hv' hz] using h₂

#check stability_interpolated
#print axioms stability_interpolated
#print axioms power_to_interpolated

/-- Transfer the comparison to the original variables for every positive
γ and nonnegative p. The high-power theorem covers p ≥ 1. -/
theorem global_power (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 ≤ h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ))
    (hbound : powerCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
      (1-1/(1+h*bridgeQ l δ μ τ h)) γ p) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  apply stability_interpolated hl hδ hμ hτ hh hγ hp hr
  obtain ⟨_,hq,_,_⟩ := bridge_equilibrium hl hδ hμ hτ hh hr
  have hpos : 0 < 1+h*bridgeQ l δ μ τ h := by positivity
  exact power_to_interpolated
    (sub_nonneg.mpr ((div_le_one hpos).mpr (le_add_of_nonneg_right (mul_nonneg hh hq.le))))
    (sub_lt_self _ (div_pos one_pos hpos)) hp hbound

#check global_power
#print axioms global_power
end
end ReducedModel

namespace ReducedModel
variable {l δ μ τ h γ p a b β r : ℝ}

/-- The closed threshold bounds the larger factor by one. -/
lemma threshold_to_power (ha : 0 < a) (ha' : a < 1) (hb : 0 < b)
    (hβ : 0 ≤ β) (hβ' : β < 1) (hg : 0 < γ) (hg' : γ ≤ 1) (hp : 0 ≤ p)
    (hid : b/a+β = (r-1)*(1-β)) (hn : (1-min a γ)*r ≤ 1) :
    powerCondition a b β γ p := by
  let σ := min a γ
  have hs : 0 < σ := lt_min ha hg
  have hsa : σ ≤ a := min_le_left _ _
  have hsg : σ ≤ γ := min_le_right _ _
  have hd := div_pos hb ha
  have hk := mul_pos (sub_pos.mpr ha') hd
  have hsum : (1-σ)*(b/a)+β ≤ σ := by
    change (1-σ)*r ≤ 1 at hn
    linarith only [mul_le_mul_of_nonneg_right hn (sub_pos.mpr hβ').le,
      congrArg (fun u => (1-σ)*u) hid]
  have h₁ : (1-a)*(b/a)/a ≤ (1-σ)*(b/a)/σ :=
    (div_le_div_of_nonneg_left hk.le hs hsa).trans
      (div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_right
        (sub_le_sub_left hsa 1) hd.le) hs.le)
  have h₂ : β*(1-p)/γ ≤ β/σ :=
    (div_le_div_of_nonneg_right (mul_le_of_le_one_right hβ (sub_le_self 1 hp)) hg.le).trans
      (div_le_div_of_nonneg_left hβ hs hsg)
  have h₃ : (1-σ)*(b/a)/σ+β/σ ≤ 1 := by
    rw [← add_div]
    exact (div_le_one hs).mpr hsum
  have h₄ : (1-a)*(b/a)/a+β/σ ≤ 1 := by linarith only [h₁,h₃]
  have h₅ : (1-a)*(b/a)/a+β*(1-p)/γ ≤ 1 := by linarith only [h₂,h₄]
  have h₆ := add_nonneg (div_nonneg hk.le ha.le) (div_nonneg hβ hs.le)
  exact ⟨ha',hg',h₅,(mul_le_of_le_one_left h₆ h₅).trans h₄⟩

/-- A closed threshold above one, uniform in p and saturation. -/
theorem stability_power_threshold (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 ≤ h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ)) (hn : (1-min (δ/μ) γ)*(l*τ/(δ*μ)) ≤ 1) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  rcases le_or_gt 1 (δ/μ) with ha | ha
  · apply stability_uniform hl hδ hμ hτ hh hγ hp hr
    exact Or.inr (Or.inr ((min_le_left _ _).trans
      (((div_le_one (add_pos one_pos hγ)).mpr (le_add_of_nonneg_right hγ.le)).trans ha)))
  rcases le_or_gt 1 γ with hg | hg
  · exact stability_uniform hl hδ hμ hτ hh hγ hp hr (Or.inl (by linarith only [hg,hp]))
  obtain ⟨hv,hq,he₁,he₂⟩ := bridge_equilibrium hl hδ hμ hτ hh hr
  let v := bridgeV l δ μ τ h
  let z := bridgeQ l δ μ τ h
  have hz : 0 < z := hq
  have hv' : 0 < v := hv
  have hβ : 0 ≤ 1-1/(1+h*z) := sub_nonneg.mpr
    ((div_le_one (by positivity)).mpr (le_add_of_nonneg_right (mul_nonneg hh hz.le)))
  have hβ' : 1-1/(1+h*z) < 1 := sub_lt_self _ (by positivity)
  have he : 1+h*z = τ*v/μ := by
    apply (eq_div_iff hμ.ne').mpr
    change τ*v = μ*(1+h*z) at he₂
    rw [mul_comm,he₂]
  have hid : l*τ/(δ*μ) = (1+z/v/(δ/μ))*(1+h*z) := by
    change l = δ*v+μ*z at he₁
    rw [he₁,he]
    field_simp
  apply global_power hl hδ hμ hτ hh hγ hp hr
  refine threshold_to_power (div_pos hδ hμ) ha (div_pos hz hv') hβ hβ' hγ hg.le hp ?_ hn
  rw [hid,sub_sub_cancel]
  have hd : 0 < 1+h*z := by positivity
  field_simp
  ring

#print axioms threshold_to_power
#check stability_power_threshold
#print axioms stability_power_threshold
end ReducedModel

namespace ReducedModel
variable {l δ μ τ h γ p : ℝ}

theorem stability_power (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 ≤ h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ)) (hc : 1 ≤ p+γ ∨ h = 0 ∨
      min (1/(1+γ)) (Slower.cutoff (bridgeQ l δ μ τ h / bridgeV l δ μ τ h) γ) ≤ δ/μ ∨
      boxCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h)) γ ∨
      quarterCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h)) γ ∨
      squareCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h)) ∨
      wideCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h)) ∨
      logCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h)) γ p ∨
      powerCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h)) γ p) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  by_cases hs : powerCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
      (1-1/(1+h*bridgeQ l δ μ τ h)) γ p
  · exact global_power hl hδ hμ hτ hh hγ hp hr hs
  exact stability_log hl hδ hμ hτ hh hγ hp hr (by tauto)


#check stability_power
#print axioms stability_power

theorem power_example :
    let sol := Forward (163/1620) (1/10) 1 (180/161) (30780/161) (1/8) 0
    Stable sol (1,1,1/1620) ∧ Attracts sol (1,1,1/1620) := by
  have h := global_power (l := 163/1620) (δ := 1/10) (μ := 1)
    (τ := 180/161) (h := 30780/161) (γ := 1/8) (p := 0)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num [powerCondition,min_def,bridgeV,bridgeQ])
  have hc : center (163/1620) (1/10) 1 (180/161) (30780/161) =
      (1,1,1/1620) := by norm_num [center,bridgeQ,bridgeV]
  rw [hc] at h
  exact h

theorem power_separation :
    powerCondition (1/10) (1/1620) (19/180) (1/8) 0 ∧
    ¬ (1 ≤ (0:ℝ)+1/8 ∨ (30780:ℝ)/161 = 0 ∨
      min (1/(1+1/8)) (Slower.cutoff (1/1620) (1/8)) ≤ 1/10 ∨
      boxCondition (1/10) (1/1620) (19/180) (1/8) ∨
      quarterCondition (1/10) (1/1620) (19/180) (1/8) ∨
      squareCondition (1/10) (1/1620) (19/180) ∨
      wideCondition (1/10) (1/1620) (19/180) ∨
      logCondition (1/10) (1/1620) (19/180) (1/8) 0) := by
  have hs := square_separation (a := 1/10) (b := 1/1620) (γ := 1/8)
    (h := 30780/161) (p := 0) (β := 19/180)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  have h₁ : ¬squareCondition (1/10) (1/1620) (19/180) := by norm_num [squareCondition]
  have h₂ : ¬wideCondition (1/10) (1/1620) (19/180) := by norm_num [wideCondition]
  have h₃ : ¬logCondition (1/10) (1/1620) (19/180) (1/8) 0 := by norm_num [logCondition]
  exact ⟨by norm_num [powerCondition,min_def],by tauto⟩

#print axioms power_example
#print axioms power_separation
end ReducedModel

namespace ReducedModel

/-- Equality in the uniform bound and in each individual coefficient. -/
theorem power_double_endpoint :
    let sol := Forward (19/180) (1/10) 1 (20/19) (180/19) (1/10) 0
    Stable sol (1,1,1/180) ∧ Attracts sol (1,1,1/180) := by
  have h := stability_power_threshold (l := 19/180) (δ := 1/10) (μ := 1)
    (τ := 20/19) (h := 180/19) (γ := 1/10) (p := 0)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  have hc : center (19/180) (1/10) 1 (20/19) (180/19) =
      (1,1,1/180) := by norm_num [center,bridgeQ,bridgeV]
  rw [hc] at h
  exact h

theorem power_double_facts :
    let a : ℝ := 1/10
    let b := bridgeQ (19/180) a 1 (20/19) (180/19) / bridgeV (19/180) a 1 (20/19) (180/19)
    let β := 1-1/(1+(180/19)*bridgeQ (19/180) a 1 (20/19) (180/19))
    let γ : ℝ := 1/10
    (1-min a γ)*((19/180)*(20/19)/(a*1)) = 1 ∧
    (1-a)*(b/a)/a+β*(1-0)/γ = 1 ∧ (1-a)*(b/a)/a+β/min a γ = 1 ∧
    powerCondition a b β γ 0 ∧
    ¬ (1 ≤ (0:ℝ)+γ ∨ (180:ℝ)/19 = 0 ∨
      min (1/(1+γ)) (Slower.cutoff b γ) ≤ a ∨ boxCondition a b β γ ∨
      quarterCondition a b β γ ∨ squareCondition a b β ∨ wideCondition a b β ∨
      logCondition a b β γ 0) := by
  intro a b β γ
  have hb : b = 1/180 := by norm_num [b, a, bridgeQ, bridgeV]
  have hβ : β = 1/20 := by norm_num [β, a, bridgeQ]
  rw [hb,hβ]
  unfold a γ
  have hs := square_separation (a := 1/10) (b := 1/180) (γ := 1/10)
    (h := 180/19) (p := 0) (β := 1/20)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  have h₁ : ¬squareCondition (1/10) (1/180) (1/20) := by norm_num [squareCondition]
  have h₂ : ¬wideCondition (1/10) (1/180) (1/20) := by norm_num [wideCondition]
  have h₃ : ¬logCondition (1/10) (1/180) (1/20) (1/10) 0 := by norm_num [logCondition]
  exact ⟨by norm_num,by norm_num,by norm_num,by norm_num [powerCondition],by tauto⟩

#print axioms power_double_endpoint
#print axioms power_double_facts
end ReducedModel

namespace ReducedModel

/-- Both interpolation constraints bind at θ = 41/450. -/
theorem interpolated_example :
    let sol := Forward (23/225) (1/10) 1 (500/409) (40950/409) (1/10) (8/13)
    Stable sol (1,1,1/450) ∧ Attracts sol (1,1,1/450) := by
  have hc : interpolatedCondition (1/10) (1/450) (91/500) (1/10) (8/13) := by
    refine ⟨by norm_num, by norm_num, by norm_num, 41/450, ?_⟩
    norm_num [min_def]
  have h := stability_interpolated (l := 23/225) (δ := 1/10) (μ := 1)
    (τ := 500/409) (h := 40950/409) (γ := 1/10) (p := 8/13)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num [bridgeV,bridgeQ] at hc ⊢; exact hc)
  have he : center (23/225) (1/10) 1 (500/409) (40950/409) =
      (1,1,1/450) := by norm_num [center,bridgeQ,bridgeV]
  rw [he] at h
  exact h

theorem interpolated_separation :
    let a : ℝ := 1/10
    let b : ℝ := 1/450
    let β : ℝ := 91/500
    let γ : ℝ := 1/10
    let p : ℝ := 8/13
    let θ : ℝ := 41/450
    let T := (1-a)*(b/a)/a
    let K := T+β*(1-p)/γ
    K = 9/10 ∧ K*(1-θ) = 1-β ∧ K*(T+θ/min a γ) = 1 ∧
    β*(1-p) < θ ∧ θ < β ∧
    ¬ (1 ≤ p+γ ∨ (40950:ℝ)/409 = 0 ∨
      min (1/(1+γ)) (Slower.cutoff b γ) ≤ a ∨ boxCondition a b β γ ∨
      quarterCondition a b β γ ∨ squareCondition a b β ∨ wideCondition a b β ∨
      logCondition a b β γ p ∨ powerCondition a b β γ p) := by
  intro a b β γ p θ T K
  have hs := square_separation (a := a) (b := b) (γ := γ)
    (h := 40950/409) (p := p) (β := β)
    (by norm_num [a]) (by norm_num [b]) (by norm_num [γ]) (by norm_num [γ])
    (by norm_num [p,γ]) (by norm_num)
  have h₁ : ¬squareCondition a b β := by norm_num [squareCondition,a,b,β]
  have h₂ : ¬wideCondition a b β := by norm_num [wideCondition,a,b,β]
  have h₃ : ¬logCondition a b β γ p := by norm_num [logCondition,a,b,β,γ,p]
  have h₄ : ¬powerCondition a b β γ p := by norm_num [powerCondition,a,b,β,γ,p,min_def]
  refine ⟨?_,?_,?_,?_,?_,by tauto⟩ <;> norm_num [K,T,θ,a,b,β,γ,p,min_def]

#print axioms interpolated_example
#print axioms interpolated_separation
end ReducedModel

namespace ReducedModel
noncomputable section

/-- Two scalar inequalities with no auxiliary coefficient to choose. -/
def envelopeCondition (a b β γ p : ℝ) : Prop :=
  let T := (1-a)*(b/a)/a
  let K := T+β*(1-p)/γ
  let σ := min a γ
  a < 1 ∧ γ ≤ 1 ∧ K*(T+β*(1-p)/σ) ≤ 1 ∧ K*(1+σ*T) ≤ 1-β+σ

theorem envelope_iff {a b β γ p : ℝ} (ha : 0 < a) (hb : 0 < b) (hβ : 0 ≤ β)
    (hβ' : β < 1) (hg : 0 < γ) (hp : 0 ≤ p) (hp' : p ≤ 1) :
    envelopeCondition a b β γ p ↔ interpolatedCondition a b β γ p := by
  let T := (1-a)*(b/a)/a
  let B := β*(1-p)
  let K := T+B/γ
  let σ := min a γ
  have hs : 0 < σ := lt_min ha hg
  have hB : 0 ≤ B := mul_nonneg hβ (sub_nonneg.mpr hp')
  have hB' : B ≤ β := mul_le_of_le_one_right hβ (sub_le_self 1 hp)
  have hk (ha' : a < 1) : 0 < K := add_pos_of_pos_of_nonneg
    (div_pos (mul_pos (sub_pos.mpr ha') (div_pos hb ha)) ha) (div_nonneg hB hg.le)
  constructor
  · rintro ⟨ha',hg',h₁,h₂⟩
    change K*(T+B/σ) ≤ 1 at h₁
    have hu : K ≤ T+B/σ := add_le_add le_rfl
      (div_le_div_of_nonneg_left hB hs (min_le_right _ _))
    have hK : K ≤ 1 := by
      by_contra! h
      have hh := mul_lt_mul_of_pos_left (h.trans_le hu) (hk ha')
      linarith only [h₁,hh,h]
    exact ⟨ha',hg',hK,(interpolation_iff hs (hk ha') hK hB' hβ').mpr ⟨h₁,h₂⟩⟩
  rintro ⟨ha',hg',hK,hex⟩
  exact ⟨ha',hg',(interpolation_iff hs (hk ha') hK hB' hβ').mp hex⟩

#print axioms envelope_iff

variable {l δ μ τ h γ p : ℝ}

theorem stability_envelope (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 ≤ h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ)) (hc : 1 ≤ p+γ ∨ h = 0 ∨
      min (1/(1+γ)) (Slower.cutoff (bridgeQ l δ μ τ h / bridgeV l δ μ τ h) γ) ≤ δ/μ ∨
      boxCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h)) γ ∨
      quarterCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h)) γ ∨
      squareCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h)) ∨
      wideCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h)) ∨
      logCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h)) γ p ∨
      powerCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h)) γ p ∨
      envelopeCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
        (1-1/(1+h*bridgeQ l δ μ τ h)) γ p) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  by_cases hs : envelopeCondition (δ/μ) (bridgeQ l δ μ τ h / bridgeV l δ μ τ h)
      (1-1/(1+h*bridgeQ l δ μ τ h)) γ p
  · rcases le_total 1 p with hp₁ | hp₁
    · exact global_high_power hl hδ hμ hτ hh hγ hr hp₁
    obtain ⟨hv,hq,_,_⟩ := bridge_equilibrium hl hδ hμ hτ hh hr
    have hpos : 0 < 1+h*bridgeQ l δ μ τ h := by positivity
    apply stability_interpolated hl hδ hμ hτ hh hγ hp hr
    exact (envelope_iff (div_pos hδ hμ) (div_pos hq hv)
      (sub_nonneg.mpr ((div_le_one hpos).mpr (le_add_of_nonneg_right (mul_nonneg hh hq.le))))
      (sub_lt_self _ (div_pos one_pos hpos)) hγ hp hp₁).mp hs
  exact stability_power hl hδ hμ hτ hh hγ hp hr (by tauto)

#check stability_envelope
#print axioms stability_envelope

theorem envelope_example :
    envelopeCondition (1/10) (1/450) (91/500) (1/10) (8/13) := by
  norm_num [envelopeCondition,min_def]

#print axioms envelope_example
end
end ReducedModel

namespace ReducedModel

/-- All points of a closed segment satisfy the new test alone among the
ten alternatives, with the first scalar inequality sharp at the upper end. -/
theorem envelope_segment {γ : ℝ} (hl : 1/10 ≤ γ) (hu : γ ≤ 41/315) :
    let p := 1-(50/13)*γ
    let a : ℝ := 1/10
    let b : ℝ := 1/450
    let β : ℝ := 91/500
    let T := (1-a)*(b/a)/a
    let K := T+β*(1-p)/γ
    0 ≤ p ∧ K = 9/10 ∧ K*(1+min a γ*T) = 1-β+min a γ ∧
    (K*(T+β*(1-p)/min a γ) = 1 ↔ γ = 41/315) ∧
    envelopeCondition a b β γ p ∧
    ¬ (1 ≤ p+γ ∨ (40950:ℝ)/409 = 0 ∨
      min (1/(1+γ)) (Slower.cutoff b γ) ≤ a ∨ boxCondition a b β γ ∨
      quarterCondition a b β γ ∨ squareCondition a b β ∨ wideCondition a b β ∨
      logCondition a b β γ p ∨ powerCondition a b β γ p) := by
  intro p a b β T K
  have hg : 0 < γ := by linarith only [hl]
  have hmin : min a γ = a := min_eq_left hl
  have hk : K = 9/10 := by
    unfold K T a b β p
    field_simp
    ring
  have hp : 0 ≤ p := by unfold p; linarith only [hu]
  have h₀ : K*(1+min a γ*T) = 1-β+min a γ := by
    rw [hk,hmin]
    norm_num [T,a,b,β]
  have h₁ : K*(T+β*(1-p)/min a γ) ≤ 1 := by
    rw [hk,hmin]
    unfold T a b β p
    linarith only [hu]
  have hs := square_separation (a := a) (b := b) (γ := γ)
    (h := 40950/409) (p := p) (β := β)
    (by norm_num [a]) (by norm_num [b]) hg (by linarith only [hu])
    (by unfold p; linarith only [hg]) (by norm_num)
  have h₂ : ¬squareCondition a b β := by norm_num [squareCondition,a,b,β]
  have h₃ : ¬wideCondition a b β := by norm_num [wideCondition,a,b,β]
  have h₄ : ¬logCondition a b β γ p := by
    intro he
    have ht : K ≤ 1-β := he.2.2
    rw [hk] at ht
    norm_num [β] at ht
  have h₅ : ¬powerCondition a b β γ p := by
    intro he
    have ht : K*(T+β/min a γ) ≤ 1 := he.2.2.2
    rw [hk,hmin] at ht
    norm_num [T,a,b,β] at ht
  refine ⟨hp,hk,h₀,?_,⟨by norm_num [a],by linarith only [hu],h₁,h₀.le⟩,by tauto⟩
  rw [hk,hmin]
  unfold T a b β p
  constructor <;> intro he <;> linarith only [he]

theorem stability_envelope_segment {γ : ℝ} (hl : 1/10 ≤ γ) (hu : γ ≤ 41/315) :
    let sol := Forward (23/225) (1/10) 1 (500/409) (40950/409) γ (1-(50/13)*γ)
    Stable sol (1,1,1/450) ∧ Attracts sol (1,1,1/450) := by
  obtain ⟨hp,_,_,_,hc,_⟩ := envelope_segment hl hu
  have h := stability_envelope (l := 23/225) (δ := 1/10) (μ := 1)
    (τ := 500/409) (h := 40950/409) (γ := γ) (p := 1-(50/13)*γ)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by linarith only [hl]) hp (by norm_num) (by
      right; right; right; right; right; right; right; right; right
      norm_num [bridgeQ,bridgeV] at hc ⊢
      exact hc)
  have he : center (23/225) (1/10) 1 (500/409) (40950/409) =
      (1,1,1/450) := by norm_num [center,bridgeQ,bridgeV]
  rw [he] at h
  exact h

#print axioms envelope_segment
#print axioms stability_envelope_segment
end ReducedModel
