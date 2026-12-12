import FilterGlobal

/- At slower first-coordinate rates a signed sum replaces the positive filter.
Its quadratic coefficient is divided by the saturation denominator. -/
namespace ReducedModel.Slower
open Real Set Recip
noncomputable section

def region : Set Triple := {v | 0 ≤ v.1 ∧ v ∈ Equal.domain}

def value (a b β γ p m : ℝ) (v : Triple) :=
  L (Equal.Y γ v) / γ +
  m/(2*((1-a)*b)) * (Equal.S b γ v ^ 2 / D β p (Equal.y γ v) v.2.2) +
  β/γ * Equal.primitive (1-β) ((1-p)/γ) (Equal.Z γ v)

def loss (a b β γ p m x y z S : ℝ) :=
  b*A γ y - S*(G γ y-m*(y-1)) +
  m/(2*((1-a)*b))*(2*a-C β γ p x y z)*S^2 + β*R β γ p y z

def change (a b β γ p m : ℝ) (v : Triple) :=
  -(loss a b β γ p m v.1 (Equal.y γ v) v.2.2 (Equal.S b γ v)) /
    D β p (Equal.y γ v) v.2.2

structure Bound (a b γ m h : ℝ) : Prop where
  ha : a < 1
  hgm : γ ≤ m
  hm : m ≤ 1
  hh : 0 < h
  hlo : (m-γ*b/(1+b))^2 ≤ h*(γ*b/(1+b))
  hhi : (1-m)^2 ≤ h
  budget : h*(1-a) ≤ 2*m*(2*a-1)

structure Hyp (a b β γ p m h : ℝ) : Prop extends Bound a b γ m h where
  hb : 0 < b
  hβ : 0 < β
  hβ' : β < 1
  hg : 0 < γ
  hp : 0 ≤ p
  hexp : γ ≤ 1-p

end
end ReducedModel.Slower
