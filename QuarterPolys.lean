import QuarterDefs

/- The discriminant and the two face tests are scaled by 27. -/
namespace ReducedModel.Quarter
noncomputable section

def A (_t v : ℝ) := 27*(1+v^4)
def B (t v : ℝ) := 9*(4*(t-1) - (3*(v^4-1)+2)*(t^4-1))
def C (t v : ℝ) := 4*((t^4-1)+(t-1))*(t^4-1)+20*(v^4-1)*(t^4-1) -
  28*(v^4-1)*(t-1)+48*(v^4-1)*(v-1)
def P (t v : ℝ) := 4*A t v*C t v-(B t v)^2
def slope (t v : ℝ) := 2*A t v*(10-(t^4-1))+9*B t v
def Q (t v : ℝ) := A t v*(10-(t^4-1))^2+9*B t v*(10-(t^4-1))+81*C t v
def C4 (t v : ℝ) := v^3*C t v-48*(v^4-1)*(t^4-t*v^3)
def R4 (t v : ℝ) := 4*A t v*C4 t v-v^3*(B t v)^2
def L4 (t v : ℝ) := 81*C4 t v+v^3*(9*B t v*(10-(t^4-1))+A t v*(10-(t^4-1))^2)
def quad (t v f : ℝ) := A t v*f^2+B t v*f+C t v
def strongQuad (t v f : ℝ) := v^3*(A t v*f^2+B t v*f)+C4 t v

end
end ReducedModel.Quarter
