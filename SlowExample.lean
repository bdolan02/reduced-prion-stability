import SlowGlobal

/- A closed ray of rate ratios for every exponent and saturation strength. -/
namespace ReducedModel

lemma signed_example_condition {a : ℝ} (hl : 67/71 ≤ a) (hu : a < 1) :
    Slower.Bound a (1/10) (1/100) (3/100) (189/200) := by
  refine ⟨hu,by norm_num,by norm_num,by norm_num,by norm_num,by norm_num,?_⟩
  linarith only [hl]

/-- The family has V* = 1 and Q* = 1/10 for all h ≥ 0. -/
lemma signed_example_equilibrium {a h : ℝ} (ha : 0 < a) (hh : 0 ≤ h) :
    bridgeV (a+1/10) a 1 (1+h/10) h = 1 ∧
    bridgeQ (a+1/10) a 1 (1+h/10) h = 1/10 := by
  unfold bridgeV bridgeQ
  constructor
  · rw [div_eq_iff (by positivity)]
    ring
  · rw [div_eq_iff (by positivity)]
    field_simp
    ring

theorem signed_example {a h p : ℝ} (hl : 67/71 ≤ a) (hh : 0 ≤ h) (hp : 0 ≤ p) :
    Stable (Forward (a+1/10) a 1 (1+h/10) h (1/100) p) (center (a+1/10) a 1 (1+h/10) h) ∧
    Attracts (Forward (a+1/10) a 1 (1+h/10) h (1/100) p) (center (a+1/10) a 1 (1+h/10) h) := by
  have ha : 0 < a := lt_of_lt_of_le (by norm_num) hl
  have hr : 1 < (a+1/10)*(1+h/10)/(a*1) := by
    rw [one_lt_div (by positivity)]
    linarith only [hh,mul_nonneg ha.le hh]
  apply stability_signed (by positivity) ha one_pos (by positivity) hh (by norm_num) hp hr
  by_cases hu : a < 1
  · refine Or.inr (Or.inr (Or.inr (Or.inr ⟨3/100,189/200,?_⟩)))
    obtain ⟨hv,hq⟩ := signed_example_equilibrium ha hh
    rw [hv,hq,div_one,div_one]
    exact signed_example_condition hl hu
  · exact Or.inr (Or.inr (Or.inl (le_of_not_gt hu)))

#print axioms signed_example_condition
#print axioms signed_example_equilibrium
#check signed_example
#print axioms signed_example
end ReducedModel
