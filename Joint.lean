import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Algebraic parts of the joint filter and slow-coordinate arguments. -/
namespace Joint

/-- Pair the gradient with the normalized rates. Y is y - 1, F the
centered linear average, h the logarithmic rate, and T the z rate.
A is the coefficient of T inside the beta contribution. -/
theorem pairing {D h b Y l F β r T A : ℝ}
    (hrate : D * h = -b * Y - l * F - β * (r - 1)) :
    D * Y * h + |l| * F * (Y - F) + β * A * T =
    -(b + min l 0) * Y^2 - |l| * (if 0 ≤ l then F else F - Y)^2
      - β * ((r - 1) * Y - T * A) := by
  rw [mul_right_comm D, hrate]
  by_cases hl : 0 ≤ l
  · rw [abs_of_nonneg hl, if_pos hl, min_eq_right hl]
    ring
  · rw [abs_of_neg (lt_of_not_ge hl), if_neg hl, min_eq_left (le_of_not_ge hl)]
    ring

theorem coefficient {a b : ℝ} (ha : 0 < a) (hb : 0 < b) :
    b + min (b * (1 - a) / a) 0 = b / max 1 a := by
  rcases le_total a 1 with h | h
  · rw [min_eq_right (div_nonneg (mul_nonneg hb.le (sub_nonneg.mpr h)) ha.le),
        max_eq_left h]
    ring
  · rw [min_eq_left (div_nonpos_of_nonpos_of_nonneg
        (mul_nonpos_of_nonneg_of_nonpos hb.le (sub_nonpos.mpr h)) ha.le),
        max_eq_right h]
    field_simp
    ring

/-- The mixed quadrant z < 1 < y. H = y - 1 - g(y), Z = z - 1,
and G = g(z). The last hypothesis is the bound after transfer. -/
theorem mixed {k γ Z Y G H E : ℝ} (hk : 0 < k)
    (hz : -1 ≤ Z) (hz' : Z ≤ 0) (hg : G ≤ Z)
    (hh : H ≤ (1 - γ) * Y^2 / 2) (hγ : γ ≤ 1)
    (he : k*Z*G + (1-k)*Z*Y + k*Z*H - γ*Y^2 ≤ E) :
    -((1-k)^2/(4*k) + k*(1-γ)/2 + γ) * Y^2 ≤ E := by
  have h₁ := mul_le_mul_of_nonpos_left hg (mul_nonpos_of_nonneg_of_nonpos hk.le hz')
  have h₂ := mul_le_mul_of_nonpos_left hh (mul_nonpos_of_nonneg_of_nonpos hk.le hz')
  have h₃ := mul_le_mul_of_nonneg_right hz
    (show 0 ≤ k * ((1 - γ) * Y^2 / 2) from by
      have : 0 ≤ 1 - γ := sub_nonneg.mpr hγ
      positivity)
  have hs : 0 ≤ k*Z^2 + (1-k)*Z*Y + (1-k)^2/(4*k)*Y^2 := by
    field_simp
    nlinarith only [sq_nonneg (2*k*Z+(1-k)*Y)]
  linarith only [h₁, h₂, h₃, he, hs]

/-- Pointwise frozen derivative. The terms are respectively the x
entropy and the integral in log y. The equilibrium balance is A+B=S. -/
theorem frozen {A B S u v d : ℝ} (hu : 0 < u) (hd : 0 < d)
    (hab : A + B = S) :
    (1 - 1/u) * (A*(1-u) + B*(1-v*u/d)) + B*(v-d)*(u/d-1) =
    -S*(u-1)^2/u - B*(d-1)*(v/d-1) := by
  rw [← hab]
  field_simp
  ring

/-- Strictification by the square of the deviation of x + b y. -/
theorem strictify {c ε a ξ n loss : ℝ}
    (hε : 0 < ε) (hc : ε*(1-a)^2 ≤ c) (hl : loss ≤ -c*ξ^2) :
    loss + ε*n*(-n+(1-a)*ξ) ≤ -c*ξ^2/2 - ε*n^2/2 := by
  linarith only [hl, mul_le_mul_of_nonneg_right hc (sq_nonneg ξ),
    mul_nonneg hε.le (sq_nonneg (n - (1-a)*ξ))]

end Joint

#print axioms Joint.pairing
#print axioms Joint.coefficient
#print axioms Joint.mixed
#print axioms Joint.frozen
#print axioms Joint.strictify

namespace Reciprocal

/-- The pairing in the rate range a ≥ 1. G and J denote G(y) and G(f).
Y and Z are the two powers. C is the negative logarithmic rate of D.
Both filter identities are supplied as hypotheses. -/
theorem pairing {D D₁ a d β h C H y f r r₁ G J Y Z : ℝ}
    (hd₁ : 0 < D₁) (ha : 0 < a)
    (hr : D * h = -d*(y-1) - (a-1)*d*(y-f) - β*(r-1))
    (hid : (r-1)*D₁ - D*(r₁-1) = r-r₁)
    (hy : G = Y - 1) :
    - (G*(D*h) + (a-1)*d*J*(y-f) + (a-1)*d/a*C*H
       + β * D*(r₁-1)/D₁*(Y-Z)) =
    d*(G*(y-1) + (a-1)*((G-J)*(y-f)) - (a-1)/a*C*H)
       + β*((r-r₁)*G/D₁ + D/D₁*(r₁-1)*(Z-1)) := by
  rw [hr, ← hid, hy]
  field_simp
  ring

/-- A and B are the nonnegative power pairings. The weighted budget
holds for every nonnegative cross term t with t² ≤ A B. -/
theorem budget {a A B t : ℝ} (ha : 1 ≤ a) (hA : 0 ≤ A) (hB : 0 ≤ B) (ht : t^2 ≤ A*B) :
    (a-1)/a * (A+B+2*t) ≤ A+(a-1)*B := by
  have ha' : 0 < a := by linarith
  rcases hB.eq_or_lt with hz | hb
  · subst B
    have : t = 0 := by nlinarith
    subst t
    -- At the endpoint B = 0 the separate nonnegativity of A is used.
    rw [div_mul_eq_mul_div, div_le_iff₀ ha']
    linarith
  · rw [div_mul_eq_mul_div, div_le_iff₀ ha']
    apply le_of_mul_le_mul_right _ hb
    linarith only [ht, sq_nonneg ((a-1)*B - t)]

/-- The last adverse branch, with X = G(y) (f-y), t = (1-W)₊. -/
theorem long_tail {B X t C : ℝ} (hx : 0 ≤ X) (hb : X ≤ B)
    (hc : C ≤ 1) (ht : 2*C-1 ≤ t) :
    C*(B+X) ≤ B+t*X := by
  linarith only [mul_nonneg (sub_nonneg.mpr hc) (sub_nonneg.mpr hb),
    mul_le_mul_of_nonneg_right ht hx]

end Reciprocal
#print axioms Reciprocal.pairing
#print axioms Reciprocal.budget
#print axioms Reciprocal.long_tail

namespace LogFilter

/-- Scalar comparisons after applying the logarithm bound.
The three inputs correspond to y below z, and the two orders
of y - 1 versus 1 - z when z < 1 < y. -/
theorem squares (u v : ℝ) :
    -(v^2)/3 ≤ u*(u-2*v)/3 ∧
    -(v^2)/3 ≤ -u*v + u*(u+v)/3 ∧
    -3*v^2/8 ≤ -u*v + 2*u^2/3 := by
  refine ⟨?_, ?_, ?_⟩
  · linarith only [sq_nonneg (u-v)]
  · linarith only [sq_nonneg (u-v)]
  · linarith only [sq_nonneg (4*u-3*v)]

/-- The loss bound for the common rate interval. -/
theorem loss {a : ℝ} (ha : 0 < a) (hu : a^2 ≤ 1/10) :
    let r := (1+2*a)*a/(a+1/5)
    r*(1+r)/(2*a) ≤ 16/5 := by
  dsimp
  have ha' : a ≤ 8/25 := by nlinarith
  have poly : 0 ≤ 7/125 + 4*a/25 + 2*a^2/5 - 4*a^3 := by
    have h : 0 ≤ (8/25-a)*(4*a^2+22*a/25+76/625) := by
      exact mul_nonneg (sub_nonneg.mpr ha') (by positivity)
    linarith only [h]
  field_simp
  nlinarith only [poly, ha, mul_nonneg ha.le poly]

end LogFilter

#print axioms LogFilter.squares
#print axioms LogFilter.loss
