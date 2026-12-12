import BoxGlobal

/- A family with no restriction on b. The auxiliary rate u can be arbitrarily small. -/
namespace ReducedModel
open Real

lemma Box.family {a b β γ u : ℝ} (hu : 0 < u) (hu' : u ≤ 1/2)
    (ha : u ≤ a) (hb : 0 < b) (hg : 1-u ≤ γ)
    (hβ : 0 ≤ β) (hβ' : β ≤ 2*u^2/3) :
    boxCondition a b β γ := by
  have hγ : 1/2 ≤ γ := by linarith only [hg,hu']
  have hg₀ : 0 < γ := by linarith only [hγ]
  have hs : β ≤ 1/6 := by
    linarith only [hβ',mul_nonneg (sub_nonneg.mpr hu') (show 0 ≤ 1/2+u by positivity)]
  let N := 2/u
  let M := 9/(4*u)
  let L := 1+3/2*(b/u)
  have hn : 4 ≤ N := (le_div_iff₀ hu).mpr (by linarith only [hu'])
  have hnm : N < M := by
    unfold N M
    field_simp
    norm_num
  have hl : 1 < L := lt_add_of_pos_right _ (by positivity)
  have he : a+b < a*L := by
    have h := mul_lt_mul_of_pos_right (show u < 3/2*a by linarith only [hu,ha]) hb
    unfold L
    field_simp
    linarith only [h]
  have hcap : β*M ≤ a*(1+γ)*(1-β+β*M) := by
    have hi : β*M ≤ u*(1+1/2) := by
      unfold M
      field_simp
      linarith only [hβ']
    have hc : 1 ≤ 1-β+β*M := by
      linarith only [mul_nonneg hβ (show 0 ≤ M-1 by linarith only [hn,hnm])]
    have hj := mul_le_mul ha (add_le_add_right hγ 1)
      (show 0 ≤ 1+1/2 by norm_num) (hu.le.trans ha)
    exact (hi.trans hj).trans (le_mul_of_one_le_right
      (mul_pos (hu.trans_le ha) (add_pos one_pos hg₀)).le hc)
  have hid : b*N = 2*(b/u) := by unfold N; ring
  have hα : 0 < 1-β := by linarith only [hs]
  refine ⟨by linarith only [ha,hg],?_⟩
  rcases le_or_gt (b/u) (1/3) with h | h
  · refine ⟨4,L,N,M,by norm_num,by linarith only [hn],hnm,he,?_,?_,hcap⟩
    · have h₂ : (2:ℝ) ≤ (4:ℝ)^γ := by
        have hh : (4:ℝ)^((1:ℝ)/2) = 2 := by
          rw [← sqrt_eq_rpow, show (4:ℝ) = (2:ℝ)^2 by norm_num,
            Real.sqrt_sq (show (0:ℝ) ≤ 2 by norm_num)]
        exact hh.ge.trans (rpow_le_rpow_of_exponent_le (by norm_num) hγ)
      unfold L
      linarith only [h,hs,mul_le_mul_of_nonneg_left h₂ hα.le]
    · unfold L
      linarith only [hid, div_pos hb hu, mul_le_mul_of_nonneg_left hn hβ]
  · let T := (2*L)^(1/γ)
    have hT : 1 < T := one_lt_rpow (by linarith only [hl]) (div_pos one_pos hg₀)
    refine ⟨T,L,N,M,hT,by linarith only [hn],hnm,he,?_,?_,hcap⟩
    · have ht : T^γ = 2*L := by
        unfold T
        rw [one_div, rpow_inv_rpow (by linarith only [hl]) hg₀.ne']
      rw [ht]
      linarith only [hl,mul_le_mul_of_nonneg_right hs (one_pos.trans hl).le]
    · have hv := mul_nonneg (div_nonneg hβ (one_pos.trans hT).le)
        (show 0 ≤ N by linarith only [hn])
      unfold L
      linarith only [hid,hs,h,hv]

theorem stability_family {l δ μ τ h γ p u : ℝ} (hl : 0 < l) (hδ : 0 < δ) (hμ : 0 < μ)
    (hτ : 0 < τ) (hh : 0 ≤ h) (hγ : 0 < γ) (hp : 0 ≤ p)
    (hr : 1 < l*τ/(δ*μ)) (hu : 0 < u) (hu' : u ≤ 1/2)
    (ha : u ≤ δ/μ) (hg : 1-u ≤ γ)
    (hβ : 1-1/(1+h*bridgeQ l δ μ τ h) ≤ 2*u^2/3) :
    Stable (Forward l δ μ τ h γ p) (center l δ μ τ h) ∧
    Attracts (Forward l δ μ τ h γ p) (center l δ μ τ h) := by
  obtain ⟨hv,hq,_,_⟩ := bridge_equilibrium hl hδ hμ hτ hh hr
  have ht : 1 ≤ 1+h*bridgeQ l δ μ τ h := le_add_of_nonneg_right (mul_nonneg hh hq.le)
  exact stability_box hl hδ hμ hτ hh hγ hp hr (Or.inr (Or.inr (Or.inr
    (Box.family hu hu' ha (div_pos hq hv) hg (sub_nonneg.mpr (one_div_le_one_div_of_le
      one_pos ht |>.trans (by norm_num))) hβ))))

#print axioms Box.family
#print axioms stability_family
end ReducedModel
