import Global

/- A pointwise obstruction for the family of constant quadratic weights.
At z=1 and p=0 the denominator equals one. Take a=b=1/10, γ=1/100.
The z-only term may be any differentiable function stationary at 1. -/
namespace ReducedModel.BandLimit
open Real
noncomputable section

def trial (k : ℝ) (φ : ℝ → ℝ) (x y z : ℝ) :=
  100 * L (y ^ ((1:ℝ)/100)) + k/2 * (x-1+(y-1)/10)^2 + φ z

def slope (k x w : ℝ) :=
  (w-1)*(x-1) + k*(x-1+(w^100-1)/10)*((1-x)/10+(1-w^100)/10)

theorem derivative {x y z φ : ℝ → ℝ} {u w : ℝ} (k : ℝ)
    (hw : 0 < w) (hy : y u = w^100) (hz : z u = 1)
    (dx : HasDerivAt x ((1-x u)/10+(1-y u*x u)/10) u)
    (dy : HasDerivAt y (y u*(x u-1)) u)
    (dz : DifferentiableAt ℝ z u) (dφ : HasDerivAt φ 0 1) :
    HasDerivAt (fun t => trial k φ (x t) (y t) (z t)) (slope k (x u) w) u := by
  have h : 0 < y u := hy.symm ▸ pow_pos hw 100
  have hpow : (y u) ^ ((1:ℝ)/100) = w := by
    rw [hy, ← rpow_natCast, ← rpow_mul hw.le]
    norm_num
  let Y := fun t => y t ^ ((1:ℝ)/100)
  have dY : HasDerivAt Y (w/100*(x u-1)) u := by
    apply (dy.rpow_const (p := 1/100) (Or.inl h.ne')).congr_deriv
    rw [rpow_sub_one h.ne', hpow]
    field_simp
  have hY : 0 < Y u := Real.rpow_pos_of_pos h _
  have d₁ : HasDerivAt (fun t => 100 * L (Y t)) ((w-1)*(x u-1)) u := by
    apply ((Above.derivL (u := Y) (t := u) hY dY).const_mul 100).congr_deriv
    unfold Y
    rw [hpow]
    field_simp
  have d₂ := ((((dx.sub_const 1).add ((dy.sub_const 1).div_const 10)).pow 2).const_mul (k/2))
  have d₃ := (show HasDerivAt φ 0 (z u) by rw [hz]; exact dφ).comp u dz.hasDerivAt
  apply ((d₁.add d₂).add d₃).congr_deriv
  norm_num [Pi.add_apply, hy, slope]
  ring

/-- No constant k gives a nonpositive slope at both positive states.
The separating value k=1 is convenient and need not be sharp. -/
theorem obstruction (k : ℝ) :
    0 < slope k (17/20) (1/2) ∨ 0 < slope k (13/10) (99/100) := by
  rcases le_total k 1 with hk | hk
  · left
    norm_num [slope]
    linarith only [hk]
  · right
    norm_num [slope]
    linarith only [hk]

#print axioms derivative
#print axioms obstruction
end
end ReducedModel.BandLimit
