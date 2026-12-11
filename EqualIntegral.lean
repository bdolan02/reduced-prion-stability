import Global

/- The integral term in the equal-rate Lyapunov function. -/
namespace ReducedModel.Equal
open Real MeasureTheory Set
noncomputable section

def kernel (α s t : ℝ) := (t ^ s - 1) / (α + (1-α) * t ^ s)
def primitive (α s Z : ℝ) := ∫ t in (1 : ℝ)..Z, kernel α s t

lemma primitive_one (α s : ℝ) : primitive α s 1 = 0 := by
  simp [primitive]

variable {α s Z : ℝ}

lemma kernel_den_pos (hα : 0 < α) (hα' : α < 1) (s : ℝ) (hZ : 0 < Z) :
    0 < α + (1-α) * Z ^ s :=
  add_pos hα (mul_pos (sub_pos.mpr hα') (rpow_pos_of_pos hZ s))

lemma kernel_cont (hα : 0 < α) (hα' : α < 1) (hZ : 0 < Z) :
    ContinuousAt (kernel α s) Z := by
  have h : ContinuousAt (fun t : ℝ => t ^ s) Z :=
    continuousAt_id.rpow_const (Or.inl hZ.ne')
  exact (h.sub_const 1).div ((h.const_mul (1-α)).const_add α)
    (kernel_den_pos hα hα' s hZ).ne'

lemma primitive_deriv (hα : 0 < α) (hα' : α < 1) (hZ : 0 < Z) :
    HasDerivAt (primitive α s) (kernel α s Z) Z := by
  have hi : IntervalIntegrable (kernel α s) volume 1 Z := by
    apply ContinuousOn.intervalIntegrable
    intro t ht
    exact (kernel_cont hα hα' (lt_of_lt_of_le (lt_min one_pos hZ) ht.1)).continuousWithinAt
  apply intervalIntegral.integral_hasDerivAt_right hi _ (kernel_cont hα hα' hZ)
  exact ContinuousAt.stronglyMeasurableAtFilter isOpen_Ioi
    (fun _ ht => kernel_cont hα hα' ht) Z hZ

lemma primitive_nonneg (hα : 0 < α) (hα' : α < 1) (hs : 0 < s) (hZ : 0 < Z) :
    0 ≤ primitive α s Z := by
  unfold primitive
  rcases le_total 1 Z with h | h
  · apply intervalIntegral.integral_nonneg h
    intro t ht
    exact div_nonneg (sub_nonneg.mpr (one_le_rpow ht.1 hs.le))
      (kernel_den_pos hα hα' s (one_pos.trans_le ht.1)).le
  · rw [intervalIntegral.integral_symm, ← intervalIntegral.integral_neg]
    apply intervalIntegral.integral_nonneg h
    intro t ht
    have h₀ := hZ.trans_le ht.1
    exact neg_nonneg.mpr (div_nonpos_of_nonpos_of_nonneg
      (sub_nonpos.mpr (rpow_le_one h₀.le ht.2 hs.le)) (kernel_den_pos hα hα' s h₀).le)

#print axioms primitive_one
#print axioms primitive_deriv
#print axioms primitive_nonneg
end
end ReducedModel.Equal
