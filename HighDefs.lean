import Forward
import Above

/- State functions for the energy at p ≥ 1. -/
namespace ReducedModel.High
noncomputable section

def y (γ : ℝ) (v : Triple) := v.2.2 * v.2.1 ^ (1/γ)
def r (γ p : ℝ) (v : Triple) := v.2.2 * v.2.1 ^ (p/γ)
def d (β γ p : ℝ) (v : Triple) := Above.D β (r γ p v)
def speedX (β γ p : ℝ) (v : Triple) := v.1 / d β γ p v
def cost (a b β γ p : ℝ) (v : Triple) :=
  Above.energy a b β p (γ/p) v.1 (y γ v) (r γ p v) v.2.2 +
    (a+b)/(2*γ) * Above.L (1/v.2.1)
def change (a b β γ p : ℝ) (v : Triple) :=
  -Above.loss a b β p (γ/p) (speedX β γ p v) (r γ p v) v.2.2 +
    (a+b)/2*((v.2.1-1)/v.2.1*(speedX β γ p v-v.2.1))
def aux (β γ p : ℝ) (v : Triple) :=
  (v.1 - d β γ p v) * (y γ v - 1)
def auxRate (a b β γ p : ℝ) (v : Triple) :=
  let P := speedX β γ p v
  let Y := y γ v
  let R := r γ p v
  (Above.xRate a b β P Y R - β * Above.rRate p (γ/p) P R v.2.2) * (Y - 1)
    + (v.1 - d β γ p v) * (Y * (P - 1))

end
end ReducedModel.High
