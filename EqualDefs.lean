import EqualIntegral

/- The normalized first coordinate may be any real number in this certificate.
For the actual solutions all three original coordinates are positive. -/
namespace ReducedModel.Equal
open Real Set
noncomputable section

def domain : Set Triple := {v | 0 < v.2.1 ∧ 0 < v.2.2}
def y (γ : ℝ) (v : Triple) := v.2.2 * v.2.1 ^ (1/γ)
def S (b γ : ℝ) (v : Triple) := v.1 - 1 + b * (y γ v - 1)
def Y (γ : ℝ) (v : Triple) := y γ v ^ γ
def Z (γ : ℝ) (v : Triple) := v.2.2 ^ γ
def energy (b α γ p : ℝ) (v : Triple) :=
  L (Y γ v) / γ + S b γ v ^ 2 / (2*b*α) +
  (1-α)/γ * primitive α ((1-p)/γ) (Z γ v) + b/(4*γ)*L (Z γ v)

def rate (b α γ p : ℝ) (v : Triple) :=
  let x := S b γ v
  let r := y γ v ^ p * v.2.2 ^ (1-p)
  let D := α+(1-α)*r
  let D₁ := α+(1-α)*v.2.2^(1-p)
  (Y γ v-1)*((x-b*(y γ v-1)-(1-α)*(r-1))/D) - x^2/(b*α) +
  (1-α)*((v.2.2^(1-p)-1)/D₁)*(Y γ v-Z γ v) +
  b/4 * ((Z γ v-1)/Z γ v*(Y γ v-Z γ v))

end
end ReducedModel.Equal
