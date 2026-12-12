import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! A scalar inequality for the logarithmic case of SECANT.md. -/

namespace ReducedModel.Secant
open Real

/-- A logarithmic gap in the squared distance between square roots. -/
theorem log_gap {D : ℝ} (hD : 0 < D) (hd : D < 1) :
    4 * (1 - √D)^2 < (1-D) * (-log D) := by
  have ht : 0 < √D := sqrt_pos.2 hD
  have ht' : √D < 1 := by nlinarith only [hd, sq_sqrt hD.le]
  have h : 0 < (1 - √D) / √D := div_pos (sub_pos.mpr ht') ht
  have hg := lt_log_one_add_of_pos h
  rw [show 1 + (1 - √D) / √D = (√D)⁻¹ by field_simp; ring,
      log_inv, log_sqrt hD.le] at hg
  have he : 2 * ((1 - √D) / √D) / ((1 - √D) / √D + 2) =
      2 * (1 - √D) / (1 + √D) := by
    have hn : 0 < (1 - √D) / √D + 2 := by positivity
    apply (div_eq_div_iff hn.ne' (by positivity : 1 + √D ≠ 0)).mpr
    field_simp
    ring
  rw [he] at hg
  have hm := (div_lt_iff₀ (by positivity : 0 < 1 + √D)).mp hg
  have hmul := mul_lt_mul_of_pos_right hm (sub_pos.mpr ht')
  have heq := congrArg (fun t : ℝ => t * log D) (sq_sqrt hD.le)
  linarith only [hmul, heq]

/-- Complete the square to bound the linear term. -/
theorem square_bound {X t D : ℝ} (ht : 0 < t) (hd : 0 ≤ D) :
    X * (1-D) - D * X^2 / t ≤ (X+t) * (1-√D)^2 := by
  have key : (X+t) * (1-√D)^2 - (X * (1-D) - D * X^2 / t) =
      (t * (1-√D) - X * √D)^2 / t := by
    field_simp
    have he := congrArg (fun u : ℝ => X * (X+t) * u) (sq_sqrt hd)
    linarith only [he]
  exact sub_nonneg.mp (key.symm ▸ div_nonneg (sq_nonneg _) ht.le)

/-- The logarithmic branch of (9) is strictly negative, including equality in the bound on K.
Here X is 1-x and R is the already divided remainder of (4). -/
theorem logarithmic_sign {x D C K R : ℝ} (hx : 0 < x)
    (hd : 0 < D) (hd' : D < 1) (hc : 0 < C) (hk : 0 < K)
    (hbudget : K * ((1-x) + x/C) ≤ 4)
    (hrem : (1-D) * (-log D) / K ≤ R) :
    (1-x)*(1-D) - R - C * D * ((1-x)^2/x) < 0 := by
  have hb := square_bound (X := 1-x) (div_pos hx hc) hd.le
  have he : D * (1-x)^2 / (x/C) = C * D * ((1-x)^2/x) := by
    field_simp
  rw [he] at hb
  have hg := log_gap hd hd'
  have hl : ((1-x) + x/C) * (1-√D)^2 < R := by
    refine lt_of_lt_of_le ?_ hrem
    apply (lt_div_iff₀ hk).mpr
    calc
      _ = K * ((1-x) + x/C) * (1-√D)^2 := by ring
      _ ≤ 4 * (1-√D)^2 := mul_le_mul_of_nonneg_right hbudget (sq_nonneg _)
      _ < _ := hg
  linarith only [hb, hl]

#check logarithmic_sign
#print axioms log_gap
#print axioms square_bound
#print axioms logarithmic_sign

end ReducedModel.Secant
