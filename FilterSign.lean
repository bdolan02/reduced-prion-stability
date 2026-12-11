import FilterState
import FilterCross
import FilterBudget

/- Strict dissipation on the region where the filter is positive
and its displacement satisfies the scalar bound used in cross. -/
namespace ReducedModel.Recip
open Real

private lemma coeff_lt_one {β γ p x y z : ℝ} (hβ : 0 < β) (hβ' : β < 1)
    (hp : 0 ≤ p) (hp' : 0 ≤ 1-p) (hx : 0 ≤ x) (hy : 0 < y) (hz : 0 < z) :
    C β γ p x y z < 1 := by
  have hd := dpos hβ hβ' p hy hz
  have hr : 0 < r p y z := mul_pos (rpow_pos_of_pos hy _) (rpow_pos_of_pos hz _)
  have hs : β*r p y z/D β p y z < 1 := by
    apply (div_lt_one hd).mpr
    unfold D
    linarith only [hβ']
  have h : p*(1-x/D β p y z)+(1-p)*(1-y^γ/z^γ) ≤ 1 := by
    have hw := div_pos (rpow_pos_of_pos hy γ) (rpow_pos_of_pos hz γ)
    linarith only [mul_nonneg hp (div_nonneg hx hd.le), mul_nonneg hp' hw.le]
  exact lt_of_le_of_lt (mul_le_of_le_one_right (div_pos (mul_pos hβ hr) hd).le h) hs

private lemma power_pair {γ p u : ℝ} (hγ : 0 < γ) (hp : 0 ≤ p) (hu : 0 < u) :
    0 ≤ (u^p-1)*G γ u := by
  rcases le_total 1 u with h | h
  · exact mul_nonneg (sub_nonneg.mpr (one_le_rpow h hp))
      (sub_nonneg.mpr (one_le_rpow h hγ.le))
  · exact mul_nonneg_of_nonpos_of_nonpos (sub_nonpos.mpr (rpow_le_one hu.le h hp))
      (sub_nonpos.mpr (rpow_le_one hu.le h hγ.le))

private lemma remainder_sign {β γ p y z : ℝ} (hβ : 0 < β) (hβ' : β < 1)
    (hγ : 0 < γ) (hp : 0 ≤ p) (hexp : γ ≤ 1-p) (hy : 0 < y) (hz : 0 < z) :
    0 ≤ R β γ p y z ∧ (z ≠ 1 → 0 < R β γ p y z) := by
  have hq := hγ.trans_le hexp
  have hd := dpos hβ hβ' p hy hz
  have hd₁ := d₁pos hβ hβ' p hz
  have hd' := div_pos hd hd₁
  have h₁ : 0 ≤ (r p y z-z^(1-p))*G γ y/D₁ β p z := by
    apply div_nonneg _ hd₁.le
    unfold r
    linarith only [mul_nonneg (rpow_pos_of_pos hz (1-p)).le (power_pair hγ hp hy)]
  unfold R
  rw [mul_assoc (D β p y z / D₁ β p z)]
  refine ⟨add_nonneg h₁ (mul_nonneg hd'.le (power_pair hγ hq.le hz)), ?_⟩
  intro hne
  apply add_pos_of_nonneg_of_pos h₁
  apply mul_pos hd'
  rcases lt_or_gt_of_ne hne with h | h
  · exact mul_pos_of_neg_of_neg (sub_neg.mpr (rpow_lt_one hz.le h hq))
      (sub_neg.mpr (rpow_lt_one hz.le h hγ))
  · exact mul_pos (sub_pos.mpr (one_lt_rpow h hq)) (sub_pos.mpr (one_lt_rpow h hγ))

private lemma strict_cross {a d β γ p x y z f : ℝ}
    (ha : 1 < a) (hd : 0 < d) (hβ : 0 < β) (hβ' : β < 1)
    (hγ : 0 < γ) (hp : 0 ≤ p) (hexp : γ ≤ 1-p) (hy : 1 < y) (hf : y < f)
    (hz : 0 < z) (hdf : d*(f-1) ≤ 1) (hx : 1-d*(y-1) ≤ x)
    (hc : C β γ p x y z < 1) (hr : 0 ≤ R β γ p y z) :
    0 < loss a d β γ p x y z f := by
  have ha₀ := one_pos.trans ha
  have hy₀ := one_pos.trans hy
  have hA : 0 < A γ y := mul_pos (sub_pos.mpr (one_lt_rpow hy hγ)) (sub_pos.mpr hy)
  have hB : 0 ≤ B γ y f := by
    unfold B G
    rw [sub_sub_sub_cancel_right]
    exact mul_nonneg_of_nonpos_of_nonpos
      (sub_nonpos.mpr (rpow_le_rpow hy₀.le hf.le hγ.le)) (sub_nonpos.mpr hf.le)
  have h₁ := mul_pos hd hA
  have h₂ := mul_nonneg hd.le hB
  have h₃ := mul_nonneg hβ.le hr
  have hcost : d*C β γ p x y z*H γ f ≤ d*A γ y + d*B γ y f + β*R β γ p y z := by
    rcases le_total 0 (C β γ p x y z) with h | h
    · have h₄ := cross hd hβ hβ' hγ hp hexp hy hf hz hdf hx
      have h₅ := mul_le_mul_of_nonneg_left (H_le hγ (hy₀.trans hf) hy₀) (mul_nonneg hd.le h)
      have h₆ := mul_le_mul_of_nonneg_right hc.le h₂
      unfold A at h₄ h₅ ⊢
      linarith only [h₄, h₅, h₆]
    · exact le_trans (mul_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos hd.le h)
        (H_nonneg hγ (hy₀.trans hf))) (add_nonneg (add_nonneg h₁.le h₂) h₃)
  have hη := div_pos (sub_pos.mpr ha) ha₀
  have hη₁ : (a-1)/a < 1 := (div_lt_one ha₀).mpr (sub_lt_self _ one_pos)
  have hη₂ : (a-1)/a ≤ a-1 := div_le_self (sub_nonneg.mpr ha.le) ha.le
  unfold loss
  linarith only [mul_le_mul_of_nonneg_left hcost hη.le,
    mul_lt_mul_of_pos_right hη₁ h₁, mul_le_mul_of_nonneg_right hη₂ h₂,
    mul_le_mul_of_nonneg_right hη₁.le h₃]

theorem change_neg {a b β γ p : ℝ} (ha : 1 < a) (hb : 0 < b) (hβ : 0 < β)
    (hβ' : β < 1) (hγ : 0 < γ) (hp : 0 ≤ p) (hexp : γ ≤ 1-p)
    (v : Triple) (hv : v ∈ region a b γ) (hne : v ≠ unitState) :
    change a b β γ p v < 0 := by
  have hd := div_pos hb (one_pos.trans ha)
  have hy := Equal.y_pos γ hv.2.1
  have hz := hv.2.1.2
  have hf := hv.2.2.1
  have hc := coeff_lt_one (γ := γ) hβ hβ' hp (hγ.trans_le hexp).le hv.1 hy hz
  obtain ⟨hr,hr'⟩ := remainder_sign hβ hβ' hγ hp hexp hy hz
  apply div_neg_of_neg_of_pos _ (dpos hβ hβ' p hy hz)
  apply neg_neg_of_pos
  by_cases hcase : filt a b γ v ≤ Equal.y γ v ∨ Equal.y γ v ≤ 1
  · by_cases hn : Equal.y γ v ≠ 1 ∨ filt a b γ v ≠ 1
    · have hγ' : γ ≤ 1 := by linarith only [hp, hexp]
      have h := budget ha hγ hγ' hy hf hc hcase hn
      exact add_pos_of_pos_of_nonneg (mul_pos hd (sub_pos.mpr h)) (mul_nonneg hβ.le hr)
    · push Not at hn
      have hnz : v.2.2 ≠ 1 := by
        intro he
        have hw := Equal.eq_y hγ hv.2.1
        unfold Equal.Y Equal.Z at hw
        rw [hn.1, he, one_rpow, one_mul] at hw
        have hx := filt_eq ha hb γ v
        rw [hn.1, hn.2] at hx
        simp only [sub_self, mul_zero, sub_zero, add_zero] at hx
        exact hne (Prod.ext hx (Prod.ext hw.symm he))
      have hpos := mul_pos hβ (hr' hnz)
      simpa [loss, hn.1, hn.2, A, B, G, H] using hpos
  · push Not at hcase
    have hx : 1-b/a*(Equal.y γ v-1) ≤ v.1 := by
      have h := mul_nonneg (mul_pos (sub_pos.mpr ha) hd).le (sub_nonneg.mpr hcase.1.le)
      linarith only [h, filt_eq ha hb γ v]
    exact strict_cross ha hd hβ hβ' hγ hp hexp hcase.2 hcase.1 hz hv.2.2.2 hx hc hr

lemma change_zero (a b β γ p : ℝ) : change a b β γ p unitState = 0 := by
  simp [change, loss, A, B, H, G, R, r, filt, Equal.S, Equal.y, unitState]

#print axioms change_neg
#print axioms change_zero
end ReducedModel.Recip
