import SlowGlobal

/- A pointwise obstruction to extending the signed-square proof by tuning m.
The normalized states use (x,W,z), so y = W^(1/γ) when z = 1. -/
namespace ReducedModel.Slower
open Real Recip
noncomputable section

def testState (w : ℝ) : Triple := (1/5,w,1)

lemma test_orthant {w : ℝ} (hw : 0 < w) : testState w ∈ orthant :=
  ⟨by norm_num [testState],hw,one_pos⟩

lemma test_power {γ : ℝ} (hg : 0 < γ) :
    Equal.y γ (testState (1/4)) ^ γ = 1/4 := by
  change (1 * ((1:ℝ)/4) ^ (1/γ)) ^ γ = _
  rw [one_mul, one_div γ, rpow_inv_rpow (by norm_num) hg.ne']

private lemma obstruction_algebra {m y : ℝ} (hm : 0 ≤ m) (hy : 0 < y) (hu : y ≤ 1) :
    let S := 1/5-1+(y-1)/20
    3/5 ≤ -(1/20*(-3/4)*(y-1)-S*(-3/4-m*(y-1))-35/18*m*S^2) := by
  intro S
  have hn : S ≤ -(4/5) := by unfold S; linarith only [hu]
  have he : 0 < (y-1)-35/18*S := by linarith only [hy,hn]
  have hi := mul_nonpos_of_nonneg_of_nonpos hm
    (mul_nonpos_of_nonpos_of_nonneg (show S ≤ 0 by linarith only [hn]) he.le)
  unfold S at hi ⊢
  linarith only [hi]

/-- Every nonnegative weight gives a strictly positive rate at the same
normalized state, independently of the positive exponent γ. -/
theorem adverse {γ m : ℝ} (hg : 0 < γ) (hm : 0 ≤ m) :
    3/5 ≤ change (1/10) (1/20) (1/2) γ 0 m (testState (1/4)) := by
  have ht := test_power hg
  let y := Equal.y γ (testState (1/4))
  have hy : 0 < y := Equal.y_pos γ (v := testState (1/4)) (test_orthant (by norm_num)).2
  have hu : y ≤ 1 := by
    by_contra! h
    have h' := one_lt_rpow h hg
    change y^γ = _ at ht
    linarith only [ht,h']
  have he : change (1/10) (1/20) (1/2) γ 0 m (testState (1/4)) =
      (let S := 1/5-1+(y-1)/20; -(1/20*(-3/4)*(y-1)-S*(-3/4-m*(y-1))-35/18*m*S^2)) := by
    unfold change loss A G C R D D₁ r Equal.S
    simp only [G,ht,Real.rpow_zero,show (testState (1/4)).2.2 = 1 from rfl,
      show (testState (1/4)).1 = 1/5 from rfl,one_rpow]
    dsimp only [y]
    ring
  rw [he]
  exact obstruction_algebra hm hy hu

theorem obstruction {γ : ℝ} (hg : 0 < γ) (m : ℝ) :
    0 < change (1/10) (1/20) (1/2) γ 0 m (testState (1/4)) ∨
    0 < change (1/10) (1/20) (1/2) γ 0 m (testState 1) := by
  rcases le_or_gt 0 m with hm | hm
  · exact Or.inl (lt_of_lt_of_le (by norm_num) (adverse hg hm))
  · right
    norm_num [change,loss,A,G,C,R,D,D₁,r,Equal.S,Equal.y,testState]
    linarith only [hm]

#print axioms test_orthant
#print axioms adverse
#print axioms obstruction
end
end ReducedModel.Slower
