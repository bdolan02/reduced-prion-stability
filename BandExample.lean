import Band

/- Exact example outside the earlier uniform lower bound on δ/μ.
Here V* = 1 and Q* = 1/10, so b = 1/10 and α = 1/2. -/
namespace ReducedModel

lemma band_example_condition :
    inBand (10999/10000) (9999/10000) 1 2 10 (1/100) ∧
    (9999:ℝ)/10000 < 2/(2+(1/100)^3) := by
  norm_num [inBand, Band.condition, Band.coeff, bridgeV, bridgeQ, min_def, abs_of_neg]

/-- Stability and attraction for every nonnegative p at this unequal-rate example. -/
theorem band_example {p : ℝ} (hp : 0 ≤ p) :
    Stable (Forward (10999/10000) (9999/10000) 1 2 10 (1/100) p)
      (center (10999/10000) (9999/10000) 1 2 10) ∧
    Attracts (Forward (10999/10000) (9999/10000) 1 2 10 (1/100) p)
      (center (10999/10000) (9999/10000) 1 2 10) := by
  exact stability_band (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) hp (by norm_num)
    (Or.inr (Or.inr band_example_condition.1))

#print axioms band_example_condition
#print axioms band_example
end ReducedModel
