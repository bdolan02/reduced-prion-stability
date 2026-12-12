import UniJ

namespace ReducedModel.Uniform
open Real Recip Set
noncomputable section

def offset (b γ k : ℝ) (v : Triple) := -Equal.S b γ v / (b/k)

def value (a b β γ p k : ℝ) (v : Triple) :=
  L (Equal.Y γ v)/γ + (b/k)/a * (J γ (offset b γ k v) / D β p (Equal.y γ v) v.2.2) +
    β/γ * Equal.primitive (1-β) ((1-p)/γ) (Equal.Z γ v)

def cost (γ k y F c : ℝ) :=
  k*A γ y + F*G γ y - (y-1)*j γ F + F*j γ F - c*(1+1/k)*J γ F

def change (b β γ p k : ℝ) (v : Triple) :=
  let y := Equal.y γ v
  let z := v.2.2;
  -((b/k)*cost γ k y (offset b γ k v) (C β γ p v.1 y z) + β*R β γ p y z)/D β p y z

structure Hyp (a b β γ p k : ℝ) : Prop where
  ha : a < 1
  ha₀ : 0 < a
  hb : 0 < b
  hβ : 0 < β
  hβ' : β < 1
  hg : 0 < γ
  hp : 0 ≤ p
  hexp : γ ≤ 1-p
  hk : 0 < k
  hk₁ : 1 ≤ k*γ
  hka : k*(1-a) = a

end
end ReducedModel.Uniform
