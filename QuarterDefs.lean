import BoxFamily

namespace ReducedModel.Quarter
open Real Recip
noncomputable section

def rt (y : ℝ) := y^(1/4 : ℝ)
def proxy (β p z : ℝ) := rt (1+2*β*(z^(1-p)-1))
def refJ (t w : ℝ) := if 1 ≤ w ∧ w ≤ t then t^4/w^3-w else t-w
def factor (γ z : ℝ) := if z ≤ 1 then 1/(4*γ) else 1
def currentJ (γ y z : ℝ) := factor γ z * rt z * (y^γ / z^γ - 1)
def g (t : ℝ) := (t^4-1+(t-1))/2
def ell (a b : ℝ) := b*(1-a)/a
def signed (b x y : ℝ) := 1-x-b*(y-1)
def refLoss (t w s : ℝ) := g t * (1-(1-1/10*(t^4-1)-s)/((1+w^4)/2)) +
  3/4*(s^2/(9/10)-s*(t^4-1))-6/5*(1-1/((1+w^4)/2))*refJ t w

def correction (β γ p z : ℝ) :=
  factor γ z * (4*β*Equal.primitive (1-β) (4*(1-p)) (rt z))

def value (a b β γ p : ℝ) (v : Triple) :=
  L (Equal.y γ v)/2 + 2*L (rt (Equal.y γ v)) +
    3/4 * (signed b v.1 (Equal.y γ v))^2 / (2*a*ell a b) +
    6/5 * correction β γ p v.2.2

def loss (a b β γ p x y z : ℝ) :=
  g (rt y)*(1-x/D β p y z) + 3/4*((signed b x y)^2 / ell a b - signed b x y*(y-1)) -
    6/5*(1-1/D₁ β p z)*currentJ γ y z

def change (a b β γ p : ℝ) (v : Triple) :=
  -loss a b β γ p v.1 (Equal.y γ v) v.2.2

structure Hyp (a b β γ p : ℝ) : Prop where
  ha : a < 1
  ha₀ : 0 < a
  hb : 0 < b
  hb₀ : 1/10 ≤ b
  hβ : 0 < β
  hβ' : β < 1
  hβ₀ : β ≤ 1/2
  hg : 0 < γ
  hg₀ : 1/4 ≤ γ
  hg₁ : γ ≤ 1
  hp : 0 ≤ p
  hp' : p < 1
  he : 0 < ell a b
  he' : ell a b ≤ 9/10

lemma rt_pos {y : ℝ} (h : 0 < y) : 0 < rt y := rpow_pos_of_pos h _
lemma rt_one : rt 1 = 1 := one_rpow _
lemma fourth {y : ℝ} (h : 0 < y) : (rt y)^4 = y := by
  unfold rt
  rw [← rpow_natCast, ← rpow_mul h.le, show (1/4 : ℝ)*((4 : ℕ) : ℝ) = 1 by norm_num, rpow_one]

end
end ReducedModel.Quarter
