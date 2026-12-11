import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.Convex.SpecificFunctions.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Pointwise dissipation lemma for the normalized system below p = 1. -/
namespace ReducedModel
open Real

noncomputable def B (u w : ℝ) : ℝ :=
  if u = 0 then log w else (w ^ u - 1) / u

lemma bounds {w u : ℝ} (hw : 0 < w) (hu : 0 ≤ u) :
    log w ≤ B u w ∧ B u w ≤ w ^ u * log w := by
  rcases hu.eq_or_lt with h | h
  · subst u
    simp [B]
  rw [B, if_neg h.ne']
  have hp := Real.rpow_pos_of_pos hw u
  have h₁ := Real.log_le_sub_one_of_pos hp
  have h₂ := Real.one_sub_inv_le_log_of_pos hp
  rw [log_rpow hw] at h₁ h₂
  constructor
  · apply (le_div_iff₀ h).mpr
    linarith
  · apply (div_le_iff₀ h).mpr
    have z := mul_le_mul_of_nonneg_left h₂ hp.le
    rw [mul_sub, mul_one, mul_inv_cancel₀ hp.ne'] at z
    linarith

lemma bracket_pos {w s t : ℝ} (hw : 0 < w) (hs : 0 < s) (ht : 0 ≤ t) (hne : w ≠ 1) :
    0 < w ^ t * B s w + (B t w - 1) * (w - 1) := by
  have hi := log_lt_sub_one_of_pos (inv_pos.mpr hw) (mt inv_eq_one.mp hne)
  rw [log_inv] at hi
  have h := mul_lt_mul_of_pos_left hi hw
  rw [mul_sub, mul_inv_cancel₀ hw.ne', mul_one] at h
  have h₁ := mul_le_mul_of_nonneg_left (bounds hw ht).1 hw.le
  have h₂ := (bounds hw ht).2
  have h₃ := mul_le_mul_of_nonneg_left (bounds hw hs.le).1 (rpow_pos_of_pos hw t).le
  linarith

noncomputable def E (α s t w z : ℝ) :=
  let r := z * w ^ t
  (r - 1) * (r * w ^ s / (α + (1-α)*r) - 1) + s * (z * B t w - z + 1) * (w - 1)

theorem dissipation {α s t w z : ℝ} (ha : 0 < α) (ha' : α ≤ 1)
    (hs : 0 < s) (hs' : s ≤ 1) (ht : 0 ≤ t) (hw : 0 < w) (hz : 0 < z)
    (hne : w ≠ 1 ∨ z ≠ 1) : 0 < E α s t w z := by
  have hb : 0 ≤ 1 - α := sub_nonneg.mpr ha'
  have hd : 0 < α + (1-α)*(z*w^t) := by positivity
  have ident : E α s t w z =
      α * w^s * (z*w^t-1)^2 / (α+(1-α)*(z*w^t)) +
      (1 + s*(w-1) - w^s) +
      s*z*(w^t * B s w + (B t w - 1)*(w-1)) := by
    unfold E
    dsimp only
    rw [show B s w = (w^s-1)/s by simp [B, hs.ne']]
    field_simp
    ring
  rw [ident]
  by_cases h : w = 1
  · subst w
    have hz' := sub_ne_zero.mpr (hne.resolve_left (not_not.mpr rfl))
    have hp : 0 < (z-1)^2 := sq_pos_of_ne_zero hz'
    simp [B, hs.ne']
    positivity
  · have hg := rpow_one_add_le_one_add_mul_self (show -1 ≤ w-1 by linarith) hs.le hs'
    rw [show 1 + (w - 1) = w by ring] at hg
    exact add_pos_of_nonneg_of_pos
      (add_nonneg (by positivity) (sub_nonneg.mpr hg))
      (mul_pos (mul_pos hs hz) (bracket_pos hw hs ht h))

#check dissipation
#print axioms dissipation

/-- Formula for the pointwise pairing of the gradient in the below-one argument.
The coordinates here are x, log y and log z. -/
noncomputable def pairing (a b α s t x w z : ℝ) :=
  let r := z * w ^ t
  let y := r * w ^ s
  let D := α + (1-α)*r
  (1 - 1/x)/b * (a*(1-x)+b*(1-x*y/D)) +
    (y-D)*(x/D-1) + (1-α)*s*(z-1-z*B t w)*(w-1)

theorem pairing_neg {a b α s t x w z : ℝ} (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < α) (hc' : α < 1) (hs : 0 < s) (hs' : s ≤ 1)
    (ht : 0 ≤ t) (hx : 0 < x) (hw : 0 < w) (hz : 0 < z)
    (hne : x ≠ 1 ∨ w ≠ 1 ∨ z ≠ 1) :
    pairing a b α s t x w z < 0 := by
  have hβ := sub_pos.mpr hc'
  have hd : 0 < α + (1-α)*(z*w^t) := by positivity
  have eq : pairing a b α s t x w z =
      -((1+a/b)*(x-1)^2/x) - (1-α) * E α s t w z := by
    unfold pairing E
    dsimp only
    field_simp
    ring
  rw [eq]
  by_cases h : w ≠ 1 ∨ z ≠ 1
  · have hp := mul_pos hβ (dissipation hc hc'.le hs hs' ht hw hz h)
    have hq : 0 ≤ (1+a/b)*(x-1)^2/x := by positivity
    linarith
  · have hx' := hne.resolve_right h
    push Not at h
    obtain ⟨rfl,rfl⟩ := h
    have h0 : E α s t 1 1 = 0 := by simp [E]
    have hp := sq_pos_of_ne_zero (sub_ne_zero.mpr hx')
    rw [h0, mul_zero, sub_zero, neg_lt_zero]
    positivity

#check pairing_neg
#print axioms pairing_neg
end ReducedModel

namespace ReducedModel
open Real
noncomputable section

def L (q : ℝ) := q - 1 - log q

lemma derivL {u : ℝ → ℝ} {d t : ℝ} (hu : 0 < u t) (du : HasDerivAt u (u t * d) t) :
    HasDerivAt (fun s => L (u s)) ((u t - 1) * d) t := by
  apply ((du.sub_const 1).sub (du.log hu.ne')).congr_deriv
  field_simp

lemma derivB {w : ℝ → ℝ} {d t u : ℝ} (hw : 0 < w u)
    (dw : HasDerivAt w (w u * d) u) :
    HasDerivAt (fun v => B t (w v)) (w u ^ t * d) u := by
  by_cases ht : t = 0
  · simp only [B, ht, if_true, rpow_zero, one_mul]
    apply (dw.log hw.ne').congr_deriv
    field_simp
  · simp only [B, if_neg ht]
    apply (((dw.rpow_const (p := t) (Or.inl hw.ne')).sub_const 1).div_const t).congr_deriv
    rw [rpow_sub_one hw.ne']
    field_simp

def energy (b α s t x y w z : ℝ) :=
  L x / b + α * L y + (1 - α) *
    (s * L z + y - z - (s + t) * (z * B t w))

def speed (α t x w z : ℝ) := x / (α + (1 - α) * (z * w ^ t))

lemma collect {s t α y w z P : ℝ} (hs : 0 < s) (ht : 0 ≤ t) (hy : y = z*w^t*w^s) :
    α * ((y - 1) * (P - 1)) + (1 - α) * (s * ((z - 1) * (w - 1)) + y * (P - 1) -
      z * (w - 1) - (s + t) * (z * (w - 1) * B t w + z * (w ^ t * ((P - w) / (s + t))))) =
    (z*w^t*w^s - (α + (1-α)*(z*w^t))) * (P - 1) +
      (1-α)*s*(z-1-z*B t w)*(w-1) := by
  have hst : 0 < s + t := by positivity
  have htB : t * B t w = w^t - 1 := by
    by_cases h : t = 0
    · simp [h]
    · simp [B, h]
      field_simp
  subst y
  generalize B t w = H at *
  generalize w ^ t = R at *
  rw [show R = t * H + 1 by linarith]
  field_simp
  ring

/-- The auxiliary coordinate w is (y/z)^γ. The parameters s,t here are
(1-p)/γ and p/γ. Time is denoted by u. -/
theorem derivative {a b α s t u : ℝ} {x y w z : ℝ → ℝ}
    (hs : 0 < s) (ht : 0 ≤ t) (hx : 0 < x u) (hy : 0 < y u)
    (hw : 0 < w u) (hz : 0 < z u) (he : y u = z u * w u ^ t * w u ^ s)
    (dx : HasDerivAt x (a*(1-x u)+b*(1-x u*y u/(α+(1-α)*(z u*w u^t)))) u)
    (dy : HasDerivAt y (y u * (speed α t (x u) (w u) (z u) - 1)) u)
    (dw : HasDerivAt w (w u * ((speed α t (x u) (w u) (z u) - w u) / (s + t))) u)
    (dz : HasDerivAt z (z u * (w u - 1)) u) :
    HasDerivAt (fun v => energy b α s t (x v) (y v) (w v) (z v))
      (pairing a b α s t (x u) (w u) (z u)) u := by
  have d₁ := ((dx.sub_const 1).sub (dx.log hx.ne')).div_const b
  have d₂ := (derivL hy dy).const_mul α
  have d₃ := ((((derivL hz dz).const_mul s).add dy).sub dz).sub
    ((dz.mul (derivB (t := t) hw dw)).const_mul (s + t))
  apply ((d₁.add d₂).add (d₃.const_mul (1 - α))).congr_deriv
  rw [add_assoc, collect hs ht he]
  unfold pairing speed
  dsimp only
  rw [he]
  ring

#print axioms derivative
end
end ReducedModel
