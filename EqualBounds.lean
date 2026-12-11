import EqualDefs

/- A compact trap in the coordinates (S, Y, Z). The first coordinate
of the state may take either sign. -/
namespace ReducedModel.Equal
open Real Set
noncomputable section

variable {b α γ p : ℝ} {v : Triple}

private lemma y_strict (γ : ℝ) (hv : v ∈ domain) : 0 < y γ v :=
  mul_pos hv.2 (rpow_pos_of_pos hv.1 _)

private lemma Y_strict (γ : ℝ) (hv : v ∈ domain) : 0 < Y γ v :=
  rpow_pos_of_pos (y_strict γ hv) γ

private lemma Z_strict (γ : ℝ) (hv : v ∈ domain) : 0 < Z γ v :=
  rpow_pos_of_pos hv.2 γ

def unpack (b γ : ℝ) (q : Triple) : Triple :=
  (q.1 + 1 - b * (q.2.1 ^ γ⁻¹ - 1), q.2.1 / q.2.2, q.2.2 ^ γ⁻¹)

lemma unpack_cont (b γ : ℝ) : ContinuousOn (unpack b γ) domain := by
  intro q hq
  have hS : ContinuousAt (fun t : Triple => t.1) q := continuous_fst.continuousAt
  have hY : ContinuousAt (fun t : Triple => t.2.1) q := continuous_snd.fst.continuousAt
  have hZ : ContinuousAt (fun t : Triple => t.2.2) q := continuous_snd.snd.continuousAt
  have h₁ := (hS.add_const 1).sub
    (((hY.rpow_const (p := γ⁻¹) (Or.inl hq.1.ne')).sub_const 1).const_mul b)
  have h₂ := hY.div hZ hq.2.ne'
  have h₃ := hZ.rpow_const (p := γ⁻¹) (Or.inl hq.2.ne')
  exact (h₁.prodMk (h₂.prodMk h₃)).continuousWithinAt

lemma unpack_state (b : ℝ) (hγ : 0 < γ) (hv : v ∈ domain) :
    unpack b γ (S b γ v, Y γ v, Z γ v) = v := by
  have hw : Y γ v / Z γ v = v.2.1 := by
    apply (div_eq_iff (Z_strict γ hv).ne').mpr
    unfold Y y Z
    rw [one_div, Real.mul_rpow hv.2.le (rpow_pos_of_pos hv.1 _).le,
      Real.rpow_inv_rpow hv.1.le hγ.ne', mul_comm]
  have hy : Y γ v ^ γ⁻¹ = y γ v := Real.rpow_rpow_inv (y_strict γ hv).le hγ.ne'
  have hz : Z γ v ^ γ⁻¹ = v.2.2 := Real.rpow_rpow_inv hv.2.le hγ.ne'
  simp only [unpack, hy, hw, hz]
  exact Prod.ext (by dsimp [S]; ring) rfl

private lemma sublevel_bounds (hb : 0 < b) (hα : 0 < α) (hα' : α < 1)
    (hγ : 0 < γ) (hp' : p < 1) (hv : v ∈ domain) {C : ℝ}
    (he : energy b α γ p v ≤ C) :
    S b γ v ^ 2 ≤ C * (2*b*α) ∧ L (Y γ v) ≤ C*γ ∧ L (Z γ v) ≤ C/(b/(4*γ)) := by
  have h₁ := div_nonneg (L_nonneg (Y_strict γ hv)) hγ.le
  have h₂ := div_nonneg (sq_nonneg (S b γ v)) (show 0 ≤ 2*b*α by positivity)
  have h₃ := mul_nonneg (div_nonneg (sub_nonneg.mpr hα'.le) hγ.le)
    (primitive_nonneg hα hα' (div_pos (sub_pos.mpr hp') hγ) (Z_strict γ hv))
  have h₄ := mul_nonneg (show 0 ≤ b/(4*γ) by positivity) (L_nonneg (Z_strict γ hv))
  unfold energy at he
  refine ⟨(div_le_iff₀ (by positivity)).mp ?_, (div_le_iff₀ hγ).mp ?_,
    (le_div_iff₀ (by positivity)).mpr ?_⟩
  · linarith only [he, h₁, h₃, h₄]
  · linarith only [he, h₂, h₃, h₄]
  · linarith only [he, h₁, h₂, h₃]

lemma energy_pos (hb : 0 < b) (hα : 0 < α) (hα' : α < 1) (hγ : 0 < γ) (hp' : p < 1)
    (hv : v ∈ domain) (hne : v ≠ unitState) : 0 < energy b α γ p v := by
  by_contra! he
  obtain ⟨hs,hy,hz⟩ := sublevel_bounds hb hα hα' hγ hp' hv he
  simp only [zero_mul, zero_div] at hs hy hz
  have hs' : S b γ v = 0 := by nlinarith only [hs]
  have hy' : Y γ v = 1 := by
    by_contra hn
    exact (L_pos (Y_strict γ hv) hn).not_ge hy
  have hz' : Z γ v = 1 := by
    by_contra hn
    exact (L_pos (Z_strict γ hv) hn).not_ge hz
  apply hne
  rw [← unpack_state b hγ hv, hs', hy', hz']
  simp [unpack, unitState]

lemma trap (hb : 0 < b) (hα : 0 < α) (hα' : α < 1) (hγ : 0 < γ) (hp' : p < 1)
    (C : ℝ) : ∃ K : Set Triple, IsCompact K ∧ K ⊆ domain ∧
      ∀ q ∈ domain, energy b α γ p q ≤ C → q ∈ K := by
  let M := C * (2*b*α) + 1
  let A : Set Triple := Icc (-M) M ×ˢ box (C*γ) ×ˢ box (C/(b/(4*γ)))
  have hA : IsCompact A := isCompact_Icc.prod (isCompact_Icc.prod isCompact_Icc)
  have hin : A ⊆ domain := by
    intro q hq
    exact ⟨(exp_pos _).trans_le hq.2.1.1, (exp_pos _).trans_le hq.2.2.1⟩
  refine ⟨unpack b γ '' A, hA.image_of_continuousOn ((unpack_cont b γ).mono hin), ?_, ?_⟩
  · rintro _ ⟨q,hq,rfl⟩
    have h := hin hq
    exact ⟨div_pos h.1 h.2, rpow_pos_of_pos h.2 _⟩
  · intro q hq he
    obtain ⟨hs,hy,hz⟩ := sublevel_bounds hb hα hα' hγ hp' hq he
    refine ⟨(S b γ q, Y γ q, Z γ q), ⟨?_, L_box (Y_strict γ hq) hy,
      L_box (Z_strict γ hq) hz⟩, unpack_state b hγ hq⟩
    change -M ≤ S b γ q ∧ S b γ q ≤ M
    unfold M
    constructor
    · nlinarith only [hs, sq_nonneg (S b γ q + 1)]
    · nlinarith only [hs, sq_nonneg (S b γ q - 1)]

#print axioms unpack_cont
#print axioms unpack_state
#print axioms energy_pos
#print axioms trap
end
end ReducedModel.Equal
