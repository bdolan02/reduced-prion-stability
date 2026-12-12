import PackExpr
import QuarterPolys

/- Clear positive denominators in the four signed tests before computing
any coefficients. The input points are t/d and v/e. -/
namespace ReducedModel.Quarter
open Packed Expr

def aForm (v e : Expr) := 27*(e^4+v^4)
def bForm (t d v e : Expr) := 9*(4*(t-d)*d^3*e^4-(3*(v^4-e^4)+2*e^4)*(t^4-d^4))
def cForm (t d v e : Expr) :=
  4*((t^4-d^4)+(t-d)*d^3)*(t^4-d^4)*e^5+20*(v^4-e^4)*(t^4-d^4)*d^4*e -
  28*(v^4-e^4)*(t-d)*d^7*e+48*(v^4-e^4)*(v-e)*d^8

def pForm (t d v e : Expr) := 4*aForm v e*cForm t d v e-e*(bForm t d v e)^2
def cStrong (t d v e : Expr) :=
  v^3*cForm t d v e-48*(v^4-e^4)*(t^4*e^3-t*v^3*d^3)*d^4*e
def rForm (t d v e : Expr) := 4*aForm v e*cStrong t d v e-e*v^3*(bForm t d v e)^2
def uForm (t d : Expr) := 10*d^4-(t^4-d^4)
def lForm (t d v e : Expr) :=
  81*cStrong t d v e+e*v^3*(9*bForm t d v e*uForm t d+aForm v e*(uForm t d)^2)
def sForm (t d v e : Expr) := 0-(2*aForm v e*uForm t d+9*bForm t d v e)

variable {x y : ℝ} {t d v e : Expr}

lemma pTest (hd : 0 < ev x y d) (he : 0 < ev x y e)
    (h : 0 < ev x y (pForm t d v e)) :
    0 < P (ev x y t/ev x y d) (ev x y v/ev x y e) := by
  have hEq : ev x y (pForm t d v e) = ((ev x y d)^8*(ev x y e)^9) *
      (P (ev x y t/ev x y d) (ev x y v/ev x y e)) := by
    simp only [pForm,aForm,bForm,cForm,evSub,evMul,evAdd,evPow,evNum,P,A,B,C]
    push_cast
    field_simp
  rw [hEq] at h
  exact pos_of_mul_pos_right h (by positivity)
#print axioms pTest

lemma rTest (hd : 0 < ev x y d) (he : 0 < ev x y e)
    (h : 0 < ev x y (rForm t d v e)) :
    0 < R4 (ev x y t/ev x y d) (ev x y v/ev x y e) := by
  have hEq : ev x y (rForm t d v e) = ((ev x y d)^8*(ev x y e)^12) *
      (R4 (ev x y t/ev x y d) (ev x y v/ev x y e)) := by
    simp only [rForm,cStrong,aForm,bForm,cForm,evSub,evMul,evAdd,evPow,evNum,R4,C4,A,B,C]
    push_cast
    field_simp
  rw [hEq] at h
  exact pos_of_mul_pos_right h (by positivity)
#print axioms rTest

lemma lTest (hd : 0 < ev x y d) (he : 0 < ev x y e)
    (h : 0 < ev x y (lForm t d v e)) :
    0 < L4 (ev x y t/ev x y d) (ev x y v/ev x y e) := by
  have hEq : ev x y (lForm t d v e) = ((ev x y d)^8*(ev x y e)^8) *
      (L4 (ev x y t/ev x y d) (ev x y v/ev x y e)) := by
    simp only [lForm,uForm,cStrong,aForm,bForm,cForm,evSub,evMul,evAdd,evPow,evNum,L4,C4,A,B,C]
    push_cast
    field_simp
  rw [hEq] at h
  exact pos_of_mul_pos_right h (by positivity)
#print axioms lTest

lemma sTest (hd : 0 < ev x y d) (he : 0 < ev x y e)
    (h : 0 < ev x y (sForm t d v e)) :
    slope (ev x y t/ev x y d) (ev x y v/ev x y e) < 0 := by
  have hEq : ev x y (sForm t d v e) = ((ev x y d)^4*(ev x y e)^4) *
      (-slope (ev x y t/ev x y d) (ev x y v/ev x y e)) := by
    simp only [sForm,uForm,aForm,bForm,evSub,evMul,evAdd,evPow,evNum,slope,A,B]
    push_cast
    field_simp
    ring
  rw [hEq] at h
  apply neg_pos.mp
  exact pos_of_mul_pos_right h (by positivity)
#print axioms sTest

end ReducedModel.Quarter
