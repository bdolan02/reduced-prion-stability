import Global

/- The unequal-rate correction uses at most half the positive dissipation. -/
namespace ReducedModel.Band

lemma budget {a b α c S y M A B : ℝ} (hb : 0 < b) (hα : 0 < α) (hc : 0 < c)
    (hm : M = 2 + 2/b) (hx : b*(y-1) ≤ S+1) (ha : |a-1| ≤ 1/8)
    (ha' : 8*b*(a-1)^2 ≤ α*c) (hA : 0 ≤ A) (hB : 0 ≤ B)
    (hn : 0 < S^2/(2*b*α)+A+B) (hbound : y ≤ M → c*(y-1)^2 ≤ A+B) :
    (a-1)*S*(b*(y-1)-S)/(b*α) < S^2/(2*b*α)+A+B := by
  have hd := mul_pos hb hα
  have hAB := mul_nonneg hd.le (add_nonneg hA hB)
  apply lt_of_le_of_lt _ (half_lt_self hn)
  apply (div_le_iff₀ hd).mpr
  have cancel : (S^2/(2*b*α)+A+B)/2*(b*α) = S^2/4 + b*α*(A+B)/2 := by
    field_simp
    ring
  rw [cancel]
  by_cases hy : y ≤ M
  · have h₀ := mul_nonneg hd.le (mul_nonneg hc.le (sq_nonneg (y-1)))
    have h₁ := mul_le_mul_of_nonneg_left (hbound hy) hd.le
    have h₂ := mul_le_mul_of_nonneg_right ha' (mul_nonneg hb.le (sq_nonneg (y-1)))
    have h₃ := mul_le_mul_of_nonneg_right (abs_le.mp ha).1 (sq_nonneg S)
    have h₄ := sq_nonneg (S - 4*b*(a-1)*(y-1))
    linarith only [h₀, h₁, h₂, h₃, h₄]
  · have h₂ : 2 < b*(y-1) := by
      have h := (div_lt_iff₀ hb).mp (show 2/b < y-2 by linarith only [hy, hm])
      linarith only [h, hb]
    have hs : 0 < S := by linarith only [hx, h₂]
    have hu : |b*(y-1)-S| ≤ S :=
      abs_le.mpr ⟨by linarith only [h₂], by linarith only [h₂, hx]⟩
    calc
      _ ≤ |(a-1)*S*(b*(y-1)-S)| := le_abs_self _
      _ = |a-1| * S * |b*(y-1)-S| := by rw [abs_mul, abs_mul, abs_of_pos hs]
      _ ≤ 1/8 * S * S := mul_le_mul (mul_le_mul_of_nonneg_right ha hs.le)
        hu (abs_nonneg _) (by positivity)
      _ ≤ _ := by linarith only [sq_nonneg S, hAB]

#print axioms budget
end ReducedModel.Band
