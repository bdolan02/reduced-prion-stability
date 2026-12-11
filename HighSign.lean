import Above

/-! The correction from the relative entropy of 1/w leaves at least half
of the first summand in the dissipation. This also treats p = 1. -/
namespace Above
open Real

variable {a b β p k t P r z w : ℝ}

lemma J_nonneg (hp : 1 ≤ p) (hk : 0 < k) (ht : 0 < t) :
    0 ≤ J p k t := by
  unfold J
  rcases le_total 1 t with h|h
  · apply intervalIntegral.integral_nonneg h
    intro u hu
    have hu' := gmono hp hk one_pos hu.1
    rw [gone hp] at hu'
    exact hu'
  · rw [intervalIntegral.integral_symm, ← intervalIntegral.integral_neg]
    apply intervalIntegral.integral_nonneg h
    intro u hu
    have hu' := gmono hp hk (lt_of_lt_of_le ht hu.1) hu.2
    rw [gone hp] at hu'
    exact neg_nonneg.mpr hu'

/-- The difference is the sum of the three relative entropies of P/w, w and 1/P. -/
lemma correction_le (hP : 0 < P) (hw : 0 < w) :
    (w - 1) / w * (P - w) ≤ (P - 1)^2 / P := by
  have h₁ := log_le_sub_one_of_pos (div_pos hP hw)
  have h₂ := log_le_sub_one_of_pos hw
  have h₃ := log_le_sub_one_of_pos (inv_pos.mpr hP)
  rw [log_div hP.ne' hw.ne'] at h₁
  rw [log_inv] at h₃
  apply sub_nonneg.mp
  rw [show (P - 1)^2 / P - (w - 1) / w * (P - w) =
      P / w + w + P⁻¹ - 3 by field_simp; ring]
  linarith only [h₁, h₂, h₃]

lemma high_bound (ha : 0 < a) (hb : 0 < b) (hβ : 0 ≤ β) (hp : 1 ≤ p)
    (hk : 0 < k) (hP : 0 < P) (hr : 0 < r) (hz : 0 < z)
    (hw : 0 < w) (hwc : (r/z)^k = w) :
    (a+b)/2 * ((P-1)^2/P) ≤
      loss a b β p k P r z - (a+b)/2 * ((w-1)/w * (P-w)) := by
  have hp' : 0 < p := by linarith
  have hq := sub_nonneg.mpr hp
  have h₁ := log_sign hP (vpos hp hw)
  have h₂ := same_sign hr hz hk
  have h₃ := Isign hp hk (div_pos hr hz)
  rw [hwc] at h₂ h₃
  have hbase : (a+b) * (P-1)^2/P ≤ loss a b β p k P r z := by
    unfold loss
    dsimp only
    rw [hwc]
    apply le_add_of_le_of_nonneg _ (by positivity)
    apply le_add_of_le_of_nonneg _ (by positivity)
    exact le_add_of_nonneg_right (by positivity)
  have hc := mul_le_mul_of_nonneg_left (correction_le hP hw)
    (show (0 : ℝ) ≤ (a+b)/2 by positivity)
  rw [show (a+b) * (P-1)^2/P = 2 * ((a+b)/2 * ((P-1)^2/P)) by ring] at hbase
  linarith only [hbase, hc]

theorem high_sign (ha : 0 < a) (hb : 0 < b) (hβ : 0 ≤ β) (hp : 1 ≤ p)
    (hk : 0 < k) (hP : 0 < P) (hr : 0 < r) (hz : 0 < z)
    (hw : 0 < w) (hwc : (r/z)^k = w) :
    0 ≤ loss a b β p k P r z - (a+b)/2 * ((w-1)/w * (P-w)) :=
  le_trans (by positivity) (high_bound ha hb hβ hp hk hP hr hz hw hwc)

theorem high_eq_zero (ha : 0 < a) (hb : 0 < b) (hβ : 0 ≤ β) (hp : 1 ≤ p)
    (hk : 0 < k) (hP : 0 < P) (hr : 0 < r) (hz : 0 < z)
    (hw : 0 < w) (hwc : (r/z)^k = w)
    (hzero : loss a b β p k P r z - (a+b)/2 * ((w-1)/w * (P-w)) = 0) :
    P = 1 ∧ w = 1 := by
  have h := high_bound ha hb hβ hp hk hP hr hz hw hwc
  rw [hzero] at h
  have hP1 : P = 1 := by
    by_contra hn
    have hs := sq_pos_of_ne_zero (sub_ne_zero.mpr hn)
    exact (not_lt.mpr h) (by positivity)
  refine ⟨hP1, ?_⟩
  by_contra hn
  have hs := sq_pos_of_ne_zero (sub_ne_zero.mpr hn)
  have hl := loss_nonneg ha hb hβ hp hk hP hr hz
  rw [hP1] at hzero hl
  rw [show (w-1)/w * (1-w) = -((w-1)^2/w) by ring] at hzero
  have hpos : 0 < (a+b)/2 * ((w-1)^2/w) := by positivity
  linarith only [hl, hzero, hpos]

#print axioms J_nonneg
#print axioms high_sign
#print axioms high_eq_zero
end Above
