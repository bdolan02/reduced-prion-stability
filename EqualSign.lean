import Global

/-! Pointwise dissipation when the two rates agree.
The variable x is the signed deviation of the normalized sum. -/
namespace ReducedModel.Equal
open Real

variable {b α γ p x y z D : ℝ}

private lemma power_pair {s t u : ℝ} (ht : 0 < t) (hu : 0 < u)
    (hs : 0 < s) (hn : s ≠ 1) : 0 < (s^t - 1) * (s^u - 1) := by
  rcases lt_or_gt_of_ne hn with h|h
  · exact mul_pos_of_neg_of_neg (sub_neg.mpr (rpow_lt_one hs.le h ht))
      (sub_neg.mpr (rpow_lt_one hs.le h hu))
  · exact mul_pos (sub_pos.mpr (one_lt_rpow h ht)) (sub_pos.mpr (one_lt_rpow h hu))

private lemma power_square (hγ : 0 < γ) (hγ' : γ ≤ 1) (hy : 0 < y) :
    (y^γ-1)^2 ≤ (y^γ-1)*(y-1) := by
  rw [sq]
  rcases le_total y 1 with h|h
  · exact mul_le_mul_of_nonpos_left (sub_le_sub
      (self_le_rpow_of_le_one hy.le h hγ') le_rfl) (sub_nonpos.mpr (rpow_le_one hy.le h hγ.le))
  · exact mul_le_mul_of_nonneg_left (sub_le_sub
      (rpow_le_self_of_one_le h hγ') le_rfl) (sub_nonneg.mpr (one_le_rpow h hγ.le))

/-- The correction controls the logarithmic boundary in z. -/
private lemma correction (hα : 0 < α) (hα' : α < 1)
    (hγ : 0 < γ) (hγ' : γ ≤ 1) (hp : 0 ≤ p) (hp' : p < 1)
    (hy : 0 < y) (hz : 0 < z)
    (hD : 0 < D) (hd : D = α+(1-α)*(y^p*z^(1-p))) :
    (z^γ-1)/z^γ * (y^γ-z^γ) ≤ (y^γ-1)*(y-1)/D := by
  have hZ := rpow_pos_of_pos hz γ
  have hY := rpow_pos_of_pos hy γ
  have hq := sub_pos.mpr hp'
  have hβ := sub_pos.mpr hα'
  have hA := (sq_nonneg _).trans (power_square hγ hγ' hy)
  have h0 := div_nonneg hA hD.le
  rcases le_total z 1 with hz1|hz1
  · have hZ1 := rpow_le_one hz.le hz1 hγ.le
    rcases le_total y z with hyz|hyz
    · have hYZ := rpow_le_rpow hy.le hyz hγ.le
      have hy1 := hyz.trans hz1
      have hyY := self_le_rpow_of_le_one hy.le hy1 hγ'
      have hr := mul_le_mul (rpow_le_one hy.le hy1 hp) (rpow_le_one hz.le hz1 hq.le)
        (rpow_pos_of_pos hz (1-p)).le zero_le_one
      have hd1 : D ≤ 1 := by linarith only [hd, mul_le_mul_of_nonneg_left hr hβ.le]
      have ht : (z^γ-y^γ)/z^γ ≤ 1-y^γ := by
        rw [div_le_iff₀ hZ]
        linarith only [mul_le_mul_of_nonneg_left hZ1 hY.le]
      calc
        _ = (1-z^γ)*((z^γ-y^γ)/z^γ) := by ring
        _ ≤ (1-y)*(1-y^γ) := mul_le_mul (by linarith only [hyY,hYZ]) ht
          (div_nonneg (sub_nonneg.mpr hYZ) hZ.le) (sub_nonneg.mpr hy1)
        _ = (y^γ-1)*(y-1)/1 := by ring
        _ ≤ _ := div_le_div_of_nonneg_left hA hD hd1
    · exact (mul_nonpos_of_nonpos_of_nonneg
        (div_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr hZ1) hZ.le)
        (sub_nonneg.mpr (rpow_le_rpow hz.le hyz hγ.le))).trans h0
  · have hZ1 := one_le_rpow hz1 hγ.le
    rcases le_total z y with hzy|hzy
    · have hZY := rpow_le_rpow hz.le hzy hγ.le
      have hy1 := hz1.trans hzy
      have hYy := rpow_le_self_of_one_le hy1 hγ'
      have hr : y^p*z^(1-p) ≤ y := by
        calc
          _ ≤ y^p*y^(1-p) := mul_le_mul_of_nonneg_left
            (rpow_le_rpow hz.le hzy hq.le) (rpow_pos_of_pos hy p).le
          _ = y := by rw [← rpow_add hy, show p+(1-p)=1 by ring, rpow_one]
      have hdy : D ≤ y := by
        linarith only [hd, mul_le_mul_of_nonneg_left hr hβ.le,
          mul_le_mul_of_nonneg_left hy1 hα.le]
      have ht : (z^γ-1)/z^γ ≤ (y-1)/y := by
        rw [div_le_div_iff₀ hZ hy]
        linarith only [hZY,hYy]
      calc
        _ ≤ (y-1)/y*(y^γ-1) := mul_le_mul ht (by linarith only [hZ1])
          (sub_nonneg.mpr hZY) (div_nonneg (sub_nonneg.mpr hy1) hy.le)
        _ = (y^γ-1)*(y-1)/y := by ring
        _ ≤ _ := div_le_div_of_nonneg_left hA hD hdy
    · exact (mul_nonpos_of_nonneg_of_nonpos
        (div_nonneg (sub_nonneg.mpr hZ1) hZ.le)
        (sub_nonpos.mpr (rpow_le_rpow hy.le hzy hγ.le))).trans h0

private lemma cross_bound (hb : 0 < b) (hα : 0 < α) (hd : α ≤ D)
    (hγ : 0 < γ) (hγ' : γ ≤ 1) (hy : 0 < y) (x : ℝ) :
    (y^γ-1)*x/D ≤ x^2/(b*α)/2+b/2*((y^γ-1)*(y-1)/D) := by
  have hD := hα.trans_le hd
  have h : 2*b*((y^γ-1)*x) ≤ x^2+b^2*((y^γ-1)*(y-1)) := by
    linarith only [sq_nonneg (x-b*(y^γ-1)),
      mul_le_mul_of_nonneg_left (power_square hγ hγ' hy) (sq_nonneg b)]
  have h1 : (y^γ-1)*x/D ≤ x^2/(b*D)/2+b/2*((y^γ-1)*(y-1)/D) := by
    field_simp
    linarith only [h]
  have h2 := div_le_div_of_nonneg_left (sq_nonneg x) (mul_pos hb hα)
    (mul_le_mul_of_nonneg_left hd hb.le)
  linarith only [h1,h2]

private lemma monotone_term {r q D₁ : ℝ}
    (hy : 0 < y) (hq : 0 < q) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : r = y^p*q) (hD : 0 < D) (hD₁ : 0 < D₁)
    (hd : D = α+(1-α)*r) (hd₁ : D₁ = α+(1-α)*q) :
    (q-1)/D₁*(y^γ-1) ≤ (r-1)/D*(y^γ-1) := by
  have he : (r-1)*D₁-(q-1)*D = r-q := by rw [hd,hd₁]; ring
  rcases le_total y 1 with h|h
  · apply mul_le_mul_of_nonpos_right _ (sub_nonpos.mpr (rpow_le_one hy.le h hγ.le))
    rw [div_le_div_iff₀ hD hD₁]
    linarith only [he, hr, mul_le_mul_of_nonneg_right (rpow_le_one hy.le h hp) hq.le]
  · apply mul_le_mul_of_nonneg_right _ (sub_nonneg.mpr (one_le_rpow h hγ.le))
    rw [div_le_div_iff₀ hD₁ hD]
    linarith only [he, hr, mul_le_mul_of_nonneg_right (one_le_rpow h hp) hq.le]

theorem margin (hb : 0 < b) (hα : 0 < α) (hα' : α < 1) (hγ : 0 < γ) (hγ' : γ ≤ 1)
    (hp : 0 ≤ p) (hp' : p < 1) (hy : 0 < y) (hz : 0 < z)
    (hne : x ≠ 0 ∨ y ≠ 1 ∨ z ≠ 1) :
    let Y := y ^ γ
    let Z := z ^ γ
    let r := y ^ p * z ^ (1-p)
    let D := α + (1-α)*r
    let D₁ := α+(1-α)*z^(1-p)
    let A := b/4*((Y-1)*(y-1)/D)
    let B := (1-α)*((z^(1-p)-1)*(Z-1)/D₁)
    0 ≤ A ∧ 0 ≤ B ∧ 0 < x^2/(2*b*α)+A+B ∧
    (Y-1)*((x-b*(y-1)-(1-α)*(r-1))/D) - x^2/(b*α) +
      (1-α)*((z^(1-p)-1)/D₁)*(Y-Z) + b/4 * ((Z-1)/Z*(Y-Z)) ≤ -(x^2/(2*b*α)+A+B) := by
  intro Y Z r D D₁ A B
  have hβ := sub_pos.mpr hα'
  have hq := rpow_pos_of_pos hz (1-p)
  have hr : 0 < r := mul_pos (rpow_pos_of_pos hy p) hq
  have hd : α ≤ D := le_add_of_nonneg_right (mul_pos hβ hr).le
  have hD := hα.trans_le hd
  have hD₁ : 0 < D₁ := add_pos hα (mul_pos hβ hq)
  have h1 := cross_bound hb hα hd hγ hγ' hy x
  have h2 := mul_le_mul_of_nonneg_left
    (correction hα hα' hγ hγ' hp hp' hy hz hD rfl) (show 0 ≤ b/4 by positivity)
  have h3 := mul_le_mul_of_nonneg_left
    (monotone_term (r := r) (α := α) hy hq hγ hp rfl hD hD₁ rfl rfl) hβ.le
  have hx : 0 ≤ x^2/(b*α) := by positivity
  have hA := div_nonneg ((sq_nonneg _).trans (power_square hγ hγ' hy)) hD.le
  have hB : 0 ≤ (z^(1-p)-1)*(Z-1)/D₁ := by
    by_cases hn : z = 1
    · simp only [hn, one_rpow, sub_self, zero_mul, zero_div, le_refl]
    · exact (div_pos (power_pair (sub_pos.mpr hp') hγ hz hn) hD₁).le
  have hstrict : 0 < x^2/(b*α)/2 + b/4*((Y-1)*(y-1)/D) +
      (1-α)*((z^(1-p)-1)*(Z-1)/D₁) := by
    rcases hne with hn|hn|hn
    · have hxx := div_pos (sq_pos_of_ne_zero hn) (mul_pos hb hα)
      exact add_pos_of_pos_of_nonneg (add_pos_of_pos_of_nonneg
        (by positivity) (mul_nonneg (by positivity) hA)) (mul_nonneg hβ.le hB)
    · have hyy := power_pair hγ one_pos hy hn
      rw [rpow_one] at hyy
      exact add_pos_of_pos_of_nonneg (add_pos_of_nonneg_of_pos
        (by positivity) (mul_pos (by positivity) (div_pos hyy hD))) (mul_nonneg hβ.le hB)
    · exact add_pos_of_nonneg_of_pos (add_nonneg
        (by positivity) (mul_nonneg (by positivity) hA))
        (mul_pos hβ (div_pos (power_pair (sub_pos.mpr hp') hγ hz hn) hD₁))
  rw [show x^2/(2*b*α) = x^2/(b*α)/2 by field_simp]
  refine ⟨mul_nonneg (by positivity) hA, mul_nonneg hβ.le hB, hstrict, ?_⟩
  dsimp only [A,B]
  change (Y-1)*x/D ≤ _ at h1
  change b/4 * ((Z-1)/Z*(Y-Z)) ≤ _ at h2
  dsimp only [Y,Z] at *
  simp only [div_eq_mul_inv] at h1 h2 h3 hstrict ⊢
  linarith only [h1,h2,h3]

theorem sign (hb : 0 < b) (hα : 0 < α) (hα' : α < 1) (hγ : 0 < γ) (hγ' : γ ≤ 1)
    (hp : 0 ≤ p) (hp' : p < 1) (hy : 0 < y) (hz : 0 < z)
    (hne : x ≠ 0 ∨ y ≠ 1 ∨ z ≠ 1) :
    let Y := y ^ γ
    let Z := z ^ γ
    let r := y ^ p * z ^ (1-p)
    let D := α + (1-α)*r
    let D₁ := α+(1-α)*z^(1-p)
    (Y-1)*((x-b*(y-1)-(1-α)*(r-1))/D) - x^2/(b*α) +
      (1-α)*((z^(1-p)-1)/D₁)*(Y-Z) + b/4 * ((Z-1)/Z*(Y-Z)) < 0 := by
  obtain ⟨_,_,hs,h⟩ := margin hb hα hα' hγ hγ' hp hp' hy hz hne
  exact lt_of_le_of_lt h (neg_lt_zero.mpr hs)

#print axioms margin

#print axioms sign
end ReducedModel.Equal
