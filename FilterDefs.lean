import Band
import Joint

/- Scalar quantities for the reciprocal-denominator argument. -/
namespace ReducedModel.Recip
open Real
noncomputable section

def G (γ u : ℝ) := u^γ - 1
def H (γ u : ℝ) := (u * G γ u - γ*(u-1))/(1+γ)
def r (p y z : ℝ) := y^p*z^(1-p)
def D (β p y z : ℝ) := (1-β)+β*r p y z
def D₁ (β p z : ℝ) := (1-β)+β*z^(1-p)
def C (β γ p x y z : ℝ) :=
  β*r p y z / D β p y z *
    (p*(1-x/D β p y z)+(1-p)*(1-y^γ/z^γ))
def R (β γ p y z : ℝ) :=
  (r p y z-z^(1-p))*G γ y / D₁ β p z +
  D β p y z / D₁ β p z * (z^(1-p)-1) * G γ z
def A (γ y : ℝ) := G γ y*(y-1)
def B (γ y f : ℝ) := (G γ y-G γ f)*(y-f)

end
end ReducedModel.Recip
