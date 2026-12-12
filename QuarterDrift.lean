import QuarterDefs

/- Comparison of the delayed-coordinate drift with the two algebraic tests. -/
namespace ReducedModel.Quarter
open Real Recip

private lemma proxy_base_pos {β p z : ℝ} (hβ : 0 < β) (hb : β ≤ 1/2) (hz : 0 < z) :
    0 < 1+2*β*(z^(1-p)-1) := by
  linarith only [hb, mul_pos hβ (rpow_pos_of_pos hz (1-p))]

lemma proxy_pos {β p z : ℝ} (hβ : 0 < β) (hb : β ≤ 1/2) (hz : 0 < z) :
    0 < proxy β p z :=
  rpow_pos_of_pos (proxy_base_pos (p := p) hβ hb hz) _

lemma proxy_four {β p z : ℝ} (hβ : 0 < β) (hb : β ≤ 1/2) (hz : 0 < z) :
    (proxy β p z)^4 = 1+2*β*(z^(1-p)-1) := by
  unfold proxy rt
  rw [← rpow_natCast, ← rpow_mul (proxy_base_pos (p := p) hβ hb hz).le,
    show (1/4 : ℝ)*((4 : ℕ) : ℝ) = 1 by norm_num, rpow_one]

lemma proxy_den {β p z : ℝ} (hβ : 0 < β) (hb : β ≤ 1/2) (hz : 0 < z) :
    D₁ β p z = (1+(proxy β p z)^4)/2 := by
  rw [proxy_four hβ hb hz]
  unfold D₁
  ring

lemma proxy_eq_one {β p z : ℝ} (hβ : 0 < β) (hb : β ≤ 1/2) (hz : 0 < z)
    (hp' : p < 1) (he : proxy β p z = 1) : z = 1 := by
  have h := proxy_four (p := p) hβ hb hz
  rw [he, one_pow] at h
  rcases lt_trichotomy z 1 with hl | hm | hu
  · have hlt := rpow_lt_one hz.le hl (sub_pos.mpr hp')
    linarith only [h, mul_neg_of_pos_of_neg hβ (sub_neg.mpr hlt)]
  · exact hm
  · have hgt := one_lt_rpow hu (sub_pos.mpr hp')
    linarith only [h, mul_pos hβ (sub_pos.mpr hgt)]

private lemma drift_power {γ y z : ℝ} (hy : 0 < y) (hz : 0 < z) :
    y^γ / z^γ = (rt y / rt z)^(4*γ) := by
  have h (s : ℝ) (hs : 0 < s) : (rt s)^(4*γ) = s^γ := by
    unfold rt
    rw [← rpow_mul hs.le, show (1/4 : ℝ)*(4*γ) = γ by ring]
  have ht : 0 < rt y := rpow_pos_of_pos hy _
  have hv : 0 < rt z := rpow_pos_of_pos hz _
  rw [div_rpow ht.le hv.le, h y hy, h z hz]

/-- Below one the normalized power increment dominates the tangent at one. -/
private lemma drift_below {k t v : ℝ} (hk : 1 ≤ k) (ht : 0 < t) (hv : 0 < v) :
    t-v ≤ 1/k*v*((t/v)^k-1) := by
  have hk₀ : 0 < k := one_pos.trans_le hk
  have h := one_add_mul_self_le_rpow_one_add
    (show -1 ≤ t/v-1 by linarith only [div_pos ht hv]) hk
  rw [show 1+(t/v-1) = t/v by ring] at h
  have he : 1/k*v*k = v := by field_simp
  calc
    t-v = 1/k*v*(k*(t/v-1)) := by
      rw [← mul_assoc, he, mul_sub, mul_div_cancel₀ _ hv.ne', mul_one]
    _ ≤ _ := mul_le_mul_of_nonneg_left (by linarith only [h]) (by positivity)

private lemma drift_ref_linear {t w : ℝ} (hw : 0 < w) :
    t-w ≤ refJ t w := by
  unfold refJ
  split
  next h =>
    have hpow := pow_le_pow_left₀ hw.le h.2 3
    have hdiv : t ≤ t^4/w^3 := by
      rw [le_div_iff₀ (pow_pos hw 3), show t^4 = t*t^3 by ring]
      exact mul_le_mul_of_nonneg_left hpow (hw.le.trans h.2)
    exact sub_le_sub hdiv le_rfl
  next => exact le_rfl

/-- Above one use the linear test for t ≤ v and the fourth power for v ≤ t. -/
private lemma drift_above {k t v w : ℝ} (hk : 1 ≤ k) (hu : k ≤ ((4 : ℕ) : ℝ))
    (ht : 0 < t) (hw : 1 ≤ w) (hwv : w ≤ v) :
    v*((t/v)^k-1) ≤ refJ t w := by
  have hw₀ := one_pos.trans_le hw
  have hv := hw₀.trans_le hwv
  rcases le_total t v with h | h
  · have hpow := rpow_le_rpow_of_exponent_ge (div_pos ht hv) ((div_le_one hv).mpr h) hk
    rw [rpow_one] at hpow
    calc
      _ ≤ v*(t/v-1) := mul_le_mul_of_nonneg_left (sub_le_sub hpow le_rfl) hv.le
      _ = t-v := by rw [mul_sub, mul_div_cancel₀ _ hv.ne', mul_one]
      _ ≤ t-w := sub_le_sub le_rfl hwv
      _ ≤ _ := drift_ref_linear hw₀
  · have hpow := rpow_le_rpow_of_exponent_le ((one_le_div hv).mpr h) hu
    rw [rpow_natCast] at hpow
    have he : v*(t^4/v^4) = t^4/v^3 := by field_simp
    calc
      _ ≤ v*((t/v)^4-1) := mul_le_mul_of_nonneg_left (sub_le_sub hpow le_rfl) hv.le
      _ = t^4/v^3-v := by rw [mul_sub, mul_one, div_pow, he]
      _ ≤ t^4/w^3-w := sub_le_sub
        (div_le_div_of_nonneg_left (by positivity) (pow_pos hw₀ 3)
          (pow_le_pow_left₀ hw₀.le hwv 3)) hwv
      _ = _ := by rw [refJ, if_pos (And.intro hw (hwv.trans h))]

lemma drift {β γ p y z : ℝ} (hβ : 0 < β) (hb : β ≤ 1/2) (hg : 1/4 ≤ γ)
    (hu : γ ≤ 1) (hp : 0 ≤ p) (hp' : p < 1) (hy : 0 < y) (hz : 0 < z) :
    (1-1/D₁ β p z) * (refJ (rt y) (proxy β p z) - currentJ γ y z) ≥ 0 := by
  have hk : 1 ≤ 4*γ := by linarith only [hg]
  have ht : 0 < rt y := rpow_pos_of_pos hy _
  have hv : 0 < rt z := rpow_pos_of_pos hz _
  have hq : 0 < (1/4 : ℝ) := by norm_num
  have he : 0 < D₁ β p z := by
    unfold D₁
    exact add_pos (by linarith only [hb]) (mul_pos hβ (rpow_pos_of_pos hz (1-p)))
  have hδ : 0 ≤ 1-2*β := by linarith only [hb]
  have hp₁ := sub_pos.mpr hp'
  have hp₂ : 1-p ≤ 1 := sub_le_self _ hp
  rw [currentJ, drift_power hy hz]
  rcases lt_trichotomy z 1 with hl | hm | hr
  · have hrp := rpow_lt_one hz.le hl hp₁
    have hw : proxy β p z < 1 := by
      unfold proxy rt
      refine rpow_lt_one (proxy_base_pos (p := p) hβ hb hz).le ?_ hq
      linarith only [mul_neg_of_pos_of_neg hβ (sub_neg.mpr hrp)]
    have hvw : rt z ≤ proxy β p z := by
      have h := rpow_le_rpow_of_exponent_ge hz hl.le hp₂
      rw [rpow_one] at h
      unfold proxy rt
      refine rpow_le_rpow hz.le ?_ hq.le
      linarith only [h, mul_nonneg hδ (sub_nonneg.mpr hrp.le)]
    have hD : D₁ β p z ≤ 1 := by
      unfold D₁
      linarith only [mul_neg_of_pos_of_neg hβ (sub_neg.mpr hrp)]
    apply mul_nonneg_of_nonpos_of_nonpos (sub_nonpos.mpr ((one_le_div he).mpr hD))
    have hn : ¬ (1 ≤ proxy β p z ∧ proxy β p z ≤ rt y) :=
      fun h => (not_le.mpr hw) h.1
    rw [refJ, if_neg hn, factor, if_pos hl.le]
    exact sub_nonpos.mpr ((sub_le_sub le_rfl hvw).trans (drift_below hk ht hv))
  · rw [hm, D₁, one_rpow]
    simp
  · have hrp := one_lt_rpow hr hp₁
    have hw : 1 ≤ proxy β p z := by
      unfold proxy rt
      refine one_le_rpow ?_ hq.le
      linarith only [mul_pos hβ (sub_pos.mpr hrp)]
    have hwv : proxy β p z ≤ rt z := by
      have h := rpow_le_rpow_of_exponent_le hr.le hp₂
      rw [rpow_one] at h
      unfold proxy rt
      refine rpow_le_rpow (proxy_base_pos (p := p) hβ hb hz).le ?_ hq.le
      linarith only [h, mul_nonneg hδ (sub_nonneg.mpr hrp.le)]
    have hD : 1 ≤ D₁ β p z := by
      unfold D₁
      linarith only [mul_pos hβ (sub_pos.mpr hrp)]
    apply mul_nonneg (sub_nonneg.mpr ((div_le_one he).mpr hD))
    rw [factor, if_neg (not_le.mpr hr), one_mul]
    have hk' : 4*γ ≤ ((4 : ℕ) : ℝ) := by
      norm_num
      linarith only [hu]
    exact sub_nonneg.mpr (drift_above hk hk' ht hw hwv)

#print axioms proxy_pos
#print axioms proxy_four
#print axioms proxy_den
#print axioms proxy_eq_one
#print axioms drift
end ReducedModel.Quarter
