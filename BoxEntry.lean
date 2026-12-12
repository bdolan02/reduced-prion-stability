import BoxRatio
import BoxBudget

/- First bound the sum, then the ratio Y/Z, then y, then Z.
Only strict inequalities are used for entry into the four open intervals. -/
namespace ReducedModel.Box
open Real Set
noncomputable section

def Inside (b γ T L N M : ℝ) (v : Triple) : Prop :=
  v.1+b*Equal.y γ v < L ∧ ratio γ v < T^γ ∧ Equal.y γ v < N ∧ Equal.Z γ v < M^γ

variable {a b β γ p k T L N M : ℝ} {q : ℝ → Triple}

private lemma speed_upper (w : Hyp a b β γ p k T L N M)
    (v : Triple) (hv : v ∈ orthant) (hi : ratio γ v < T^γ) :
    Recip.speed β γ p v ≤ v.1/(1-β+β/T*Equal.y γ v) := by
  have ht := one_pos.trans w.hT
  have hy := Equal.y_pos γ hv.2
  have hz := hv.2.2
  have h₀ := div_pos hy ht
  have h₁ : Equal.y γ v/T ≤ Equal.y γ v :=
    div_le_self hy.le w.hT.le
  have h₂ : Equal.y γ v/T ≤ v.2.2 := by
    apply (div_le_iff₀ ht).mpr
    have h := (div_lt_iff₀ (rpow_pos_of_pos hz γ)).mp hi
    by_contra! h'
    have hu := rpow_lt_rpow (mul_pos hz ht).le h' w.hg
    rw [mul_rpow hz.le ht.le, mul_comm] at hu
    exact h.not_ge hu.le
  have hh : Equal.y γ v/T ≤ Recip.r p (Equal.y γ v) v.2.2 := by
    have h := mul_le_mul (rpow_le_rpow h₀.le h₁ w.hp)
      (rpow_le_rpow h₀.le h₂ (w.hg.trans_le w.hexp).le)
      (rpow_pos_of_pos h₀ _).le (rpow_pos_of_pos hy _).le
    rw [← rpow_add h₀,show p+(1-p)=1 by ring,rpow_one] at h
    exact h
  apply div_le_div_of_nonneg_left hv.1.le
    (add_pos (sub_pos.mpr w.hβ') (mul_pos (div_pos w.hβ ht) hy))
  unfold Recip.D
  rw [div_mul_eq_mul_div, mul_div_assoc]
  exact add_le_add_right (mul_le_mul_of_nonneg_left hh w.hβ.le) _

private lemma barrier {b m α N x y P : ℝ} (ha : 0 < α) (hb : 0 < b) (hm : 0 < m)
    (hn : 0 < N) (hy : 0 < y) (hp : P ≤ x/(α+m*y)) (hs : x+b*y < α+(b+m)*N) :
    0 ≤ -(y*(P-1)) + ((b+m)*N/(α+m*N))*(N-y) := by
  have h₁ := add_pos ha (mul_pos hm hy)
  have h₂ := add_pos ha (mul_pos hm hn)
  have h₃ := (le_div_iff₀ h₁).mp hp
  have h₄ : P*(α+m*y) ≤ α+(b+m)*N-b*y := by linarith only [h₃,hs]
  apply nonneg_of_mul_nonneg_left _ h₁
  apply nonneg_of_mul_nonneg_left _ h₂
  have h₅ := mul_le_mul_of_nonneg_left h₄ (mul_pos hy h₂).le
  have h₆ : 0 ≤ α*(b+m)*(N-y)^2 :=
    mul_nonneg (mul_pos ha (add_pos hb hm)).le (sq_nonneg _)
  rw [add_mul, add_mul, mul_right_comm (_ / _) (N-y),mul_right_comm (_ / _ * _) (N-y),
      mul_right_comm (_ / _) (α+m*y), div_mul_cancel₀ _ h₂.ne']
  linarith only [h₅,h₆]

private lemma keep_y {x y P : ℝ → ℝ} {α m : ℝ} (r : Recip.Rates a b x y P)
    (ha : 0 < α) (hb : 0 < b) (hm : 0 < m) (hN : 0 < N)
    (hp : ∀ t ≥ 0, P t ≤ x t/(α+m*y t))
    (hs : ∀ t ≥ 0, x t + b*y t < α+(b+m)*N) (hi : y 0 < N) :
    ∀ t ≥ 0, y t < N := by
  have h := Recip.keep_pos (g := fun t => N - y t) (d := fun t => -(y t*(P t-1)))
    ((b+m)*N/(α+m*N)) (continuousOn_const.sub r.cy) (fun t ht => (r.dy t ht).const_sub N)
    (fun t ht => barrier ha hb hm hN (r.py t ht.le) (hp t ht.le) (hs t ht.le))
    le_rfl (sub_pos.mpr hi)
  exact fun t ht => sub_pos.mp (h t ht)

private lemma Z_cont (o : Recip.Orbit a b β γ p q) :
    ContinuousOn (fun t => Equal.Z γ (q t)) (Ici 0) :=
  fun t ht => (Equal.Z_at (v := q t) γ (o.pos t ht).2).comp_continuousWithinAt (o.cont t ht)

private lemma enter_sum {x y P : ℝ → ℝ} {L : ℝ} (r : Recip.Rates a b x y P)
    (ha₀ : 0 < a) (ha : a < 1) (hb : 0 < b) (hn : a+b < a*L) :
    ∃ t ≥ 0, x t + b * y t < L := by
  by_contra! h
  refine StrictEnergy.Barrier.no_descent (g := fun t => x t + b * y t)
    (d := fun t => a+b-a*x t-b*y t) (l := L)
    (sub_pos.mpr hn) r.sum_cont r.sum_deriv ?_ h
  intro t ht
  linarith only [mul_le_mul_of_nonneg_left (h t ht.le) ha₀.le,
    mul_pos (sub_pos.mpr ha) (mul_pos hb (r.py t ht.le))]

private lemma enter_Z (o : Recip.Orbit a b β γ p q) (hg : 0 < γ)
    (hN : 1 < N) (hNM : N < M) (hy : ∀ t ≥ 0, Equal.Y γ (q t) < N ^ γ) :
    ∃ t ≥ 0, Equal.Z γ (q t) < M ^ γ := by
  have hgap := sub_pos.mpr (rpow_lt_rpow (one_pos.trans hN).le hNM hg)
  by_contra! h
  refine StrictEnergy.Barrier.no_descent (g := fun t => Equal.Z γ (q t))
    (d := fun t => γ * (Equal.Y γ (q t) - Equal.Z γ (q t))) (l := M ^ γ)
    (mul_pos hg hgap) (Z_cont o) (fun _ ht => o.dZ ht) ?_ h
  intro t ht
  linarith only [mul_lt_mul_of_pos_left (hy t ht.le) hg,
    mul_le_mul_of_nonneg_left (h t ht.le) hg.le]

private lemma enter_y {x y P : ℝ → ℝ} {α m : ℝ} (r : Recip.Rates a b x y P)
    (ha : 0 < α) (hb : 0 < b) (hm : 0 < m) (hp : ∀ t ≥ 0, P t ≤ x t/(α+m*y t))
    (hN : 0 < N) (hL : L < α+(b+m)*N) (hs : ∀ t ≥ 0, x t + b*y t < L) :
    ∃ t ≥ 0, y t < N := by
  let U := (L-b*N)/(α+m*N)
  have hd := add_pos ha (mul_pos hm hN)
  have hU : U < 1 := (div_lt_one hd).mpr (by linarith only [hL])
  by_contra! h
  refine StrictEnergy.Barrier.no_descent (g := y) (d := fun t => y t*(P t-1))
    (l := N) (mul_pos hN (sub_pos.mpr hU)) r.cy r.dy ?_ h
  intro t ht
  have hx : x t < L - b*N := by
    linarith only [hs t ht.le, mul_le_mul_of_nonneg_left (h t ht.le) hb.le]
  have hv := div_le_div_of_nonneg_left (r.px t ht.le).le hd
    (show α+m*N ≤ α+m*y t by linarith only [mul_le_mul_of_nonneg_left (h t ht.le) hm.le])
  have hP : P t < U := ((hp t ht.le).trans hv).trans_lt (div_lt_div_of_pos_right hx hd)
  linarith only [mul_lt_mul_of_pos_left hP (r.py t ht.le),
    mul_le_mul_of_nonpos_right (h t ht.le) (sub_neg.mpr hU).le]

namespace Hyp
variable (w : Hyp a b β γ p k T L N M)
include w

theorem stay (o : Recip.Orbit a b β γ p q) (hi : Inside b γ T L N M (q 0)) :
    ∀ t ≥ 0, Inside b γ T L N M (q t) := by
  have r := o.rates w.hβ w.hβ'
  have hs := Slower.keep_sum r w.ha w.hb w.hn.le hi.1
  have hr := ratio_stay o w.hb w.hβ w.hβ' w.hg w.hR hs hi.2.1
  have hy := keep_y r (sub_pos.mpr w.hβ') w.hb (div_pos w.hβ (one_pos.trans w.hT))
    (one_pos.trans w.hN) (fun t ht => speed_upper w _ (o.pos t ht) (hr t ht))
    (fun t ht => (hs t ht).trans w.hL) hi.2.2.1
  have hY : ∀ t ≥ 0, Equal.Y γ (q t) < M ^ γ :=
    fun t ht => rpow_lt_rpow (r.py t ht).le ((hy t ht).trans w.hNM) w.hg
  have hz := Recip.keep_pos (g := fun t => M ^ γ - Equal.Z γ (q t))
    (d := fun t => -(γ * (Equal.Y γ (q t) - Equal.Z γ (q t)))) γ
    (continuousOn_const.sub (Z_cont o)) (fun t ht => (o.dZ ht).const_sub (M ^ γ))
    (fun t ht => by linarith only [mul_pos w.hg (sub_pos.mpr (hY t ht.le))])
    le_rfl (sub_pos.mpr hi.2.2.2)
  exact fun t ht => ⟨hs t ht, hr t ht, hy t ht, sub_pos.mp (hz t ht)⟩

theorem enter (o : Recip.Orbit a b β γ p q) :
    ∃ t ≥ 0, Inside b γ T L N M (q t) := by
  obtain ⟨s,hs,hi⟩ := enter_sum (o.rates w.hβ w.hβ') w.ha₀ w.ha w.hb w.hn
  let qs : ℝ → Triple := fun t => q (s+t)
  have os : Recip.Orbit a b β γ p qs := o.shift hs
  have hi' : (qs 0).1 + b * Equal.y γ (qs 0) < L := by
    simpa only [qs, add_zero] using hi
  have hsum := Slower.keep_sum (os.rates w.hβ w.hβ') w.ha w.hb w.hn.le hi'
  obtain ⟨v,hv,hr⟩ := ratio_enter os w.hb w.hβ w.hβ' w.hg (one_lt_rpow w.hT w.hg) w.hR hsum
  let qv : ℝ → Triple := fun t => qs (v+t)
  have ov : Recip.Orbit a b β γ p qv := os.shift hv
  have hiR : ratio γ (qv 0) < T^γ := by simpa only [qv, add_zero] using hr
  have hsumv : ∀ t ≥ 0, (qv t).1+b*Equal.y γ (qv t) < L :=
    fun t ht => hsum (v+t) (add_nonneg hv ht)
  have hrv := ratio_stay ov w.hb w.hβ w.hβ' w.hg w.hR hsumv hiR
  have hm := div_pos w.hβ (one_pos.trans w.hT)
  obtain ⟨u,hu,hy⟩ := enter_y (ov.rates w.hβ w.hβ') (sub_pos.mpr w.hβ') w.hb hm
    (fun t ht => speed_upper w _ (ov.pos t ht) (hrv t ht)) (one_pos.trans w.hN) w.hL hsumv
  let qu : ℝ → Triple := fun t => qv (u+t)
  have ou : Recip.Orbit a b β γ p qu := ov.shift hu
  have hiY : Equal.y γ (qu 0) < N := by simpa only [qu, add_zero] using hy
  have hsu : ∀ t ≥ 0, (qu t).1 + b * Equal.y γ (qu t) < L :=
    fun t ht => hsumv (u+t) (add_nonneg hu ht)
  have hru : ∀ t ≥ 0, ratio γ (qu t) < T^γ := fun t ht => hrv (u+t) (add_nonneg hu ht)
  have ru := ou.rates w.hβ w.hβ'
  have hys := keep_y ru (sub_pos.mpr w.hβ') w.hb hm (one_pos.trans w.hN)
    (fun t ht => speed_upper w _ (ou.pos t ht) (hru t ht))
    (fun t ht => (hsu t ht).trans w.hL) hiY
  obtain ⟨t,ht,hz⟩ := enter_Z ou w.hg w.hN w.hNM
    (fun j hj => rpow_lt_rpow (ru.py j hj).le (hys j hj) w.hg)
  exact ⟨s+(v+(u+t)),add_nonneg hs (add_nonneg hv (add_nonneg hu ht)),
    hsu t ht,hru t ht,hys t ht,hz⟩

#print axioms stay
#print axioms enter
end Hyp
end
end ReducedModel.Box
