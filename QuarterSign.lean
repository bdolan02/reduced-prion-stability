import QuarterDrift
import QuarterSectors

/- Compare the actual loss and the reference quadratic at the same signed sum.
The comparison still holds on the face x = 0 of the compact trapping set. -/
namespace ReducedModel.Quarter
open Real Recip
variable {a b β γ p x y z : ℝ}

private lemma same_sign (hy : 0 < y) (hz : 0 < z) (hβ : 0 < β) (hβ' : β < 1) (hp : 0 ≤ p) :
    0 ≤ (y-1)*g (rt y) ∧ 0 ≤ g (rt y)*(1/D₁ β p z - 1/D β p y z) := by
  have hd := dpos hβ hβ' p hy hz
  have he := d₁pos hβ hβ' p hz
  have diff : D β p y z - D₁ β p z = β*z^(1-p)*(y^p-1) := by
    unfold D D₁ r
    ring
  have h := mul_pos hβ (rpow_pos_of_pos hz (1-p))
  rcases le_total 1 y with hl | hl
  · have hg : 0 ≤ g (rt y) := by
      unfold g
      rw [fourth hy]
      have hr : 1 ≤ rt y := one_le_rpow hl (by norm_num)
      linarith only [hr,hl]
    have hle : D₁ β p z ≤ D β p y z := by
      rw [← sub_nonneg,diff]
      exact mul_nonneg h.le (sub_nonneg.mpr (one_le_rpow hl hp))
    exact ⟨mul_nonneg (sub_nonneg.mpr hl) hg,
      mul_nonneg hg (sub_nonneg.mpr (one_div_le_one_div_of_le he hle))⟩
  · have hg : g (rt y) ≤ 0 := by
      unfold g
      rw [fourth hy]
      have hr : rt y ≤ 1 := rpow_le_one hy.le hl (by norm_num)
      linarith only [hr,hl]
    have hle : D β p y z ≤ D₁ β p z := by
      rw [← sub_nonpos,diff]
      exact mul_nonpos_of_nonneg_of_nonpos h.le (sub_nonpos.mpr (rpow_le_one hy.le hl hp))
    exact ⟨mul_nonneg_of_nonpos_of_nonpos (sub_nonpos.mpr hl) hg,
      mul_nonneg_of_nonpos_of_nonpos hg (sub_nonpos.mpr (one_div_le_one_div_of_le hd hle))⟩

namespace Hyp
variable (w : Hyp a b β γ p)
include w

lemma comparison (hx : 0 ≤ x) (hy : 0 < y) (hz : 0 < z) :
    refLoss (rt y) (proxy β p z) (signed b x y) ≤ loss a b β γ p x y z := by
  obtain ⟨h₁,h₂⟩ := same_sign hy hz w.hβ w.hβ' w.hp
  have h₃ := drift w.hβ w.hβ₀ w.hg₀ w.hg₁ w.hp w.hp' hy hz
  have h₄ := div_nonneg (mul_nonneg (sub_nonneg.mpr w.hb₀) h₁) (d₁pos w.hβ w.hβ' p hz).le
  have h₅ := mul_nonneg (sub_nonneg.mpr (one_div_le_one_div_of_le w.he w.he'))
    (sq_nonneg (signed b x y))
  have hn := add_nonneg (add_nonneg (mul_nonneg hx h₂) (mul_nonneg (by norm_num : (0:ℝ) ≤ 6/5) h₃))
    (add_nonneg h₄ (mul_nonneg (by norm_num : (0:ℝ) ≤ 3/4) h₅))
  apply sub_nonneg.mp
  refine le_trans hn (le_of_eq ?_)
  unfold refLoss loss
  rw [fourth hy,← proxy_den w.hβ w.hβ₀ hz]
  unfold signed
  ring

lemma change_neg (v : Triple) (hv : v ∈ Slower.region) (hne : v ≠ unitState) :
    change a b β γ p v < 0 := by
  let y := Equal.y γ v
  have hy : 0 < y := Equal.y_pos γ hv.2
  have hz := hv.2.2
  apply neg_neg_of_pos
  apply lt_of_lt_of_le _ (w.comparison hv.1 hy hz)
  refine ref_pos (rt_pos hy) (proxy_pos w.hβ w.hβ₀ hz) ?_ ?_
  · intro ht
    have h : 1 ≤ y := by
      rw [← fourth hy]
      exact one_le_pow₀ ht
    unfold signed
    rw [fourth hy]
    linarith only [hv.1,mul_nonneg (sub_nonneg.mpr w.hb₀) (sub_nonneg.mpr h)]
  · by_contra! h
    have he := proxy_eq_one w.hβ w.hβ₀ hz w.hp' h.2.1
    have hy' : y = 1 := by rw [← fourth hy,h.1,one_pow]
    have hs := h.2.2
    unfold signed at hs
    rw [hy',sub_self,mul_zero,sub_zero] at hs
    have hw := Equal.eq_y w.hg hv.2
    change y^γ = v.2.2^γ * v.2.1 at hw
    rw [hy',he,one_rpow,one_mul] at hw
    exact hne (Prod.ext (sub_eq_zero.mp hs).symm (Prod.ext hw.symm he))

#print axioms comparison
#print axioms change_neg
end Hyp
end ReducedModel.Quarter
