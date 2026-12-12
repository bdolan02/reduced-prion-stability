import QuarterForms

/- Each test uses 22 digits of 256 bits per row and at most 14 rows.
These bounds are checked along with the signs. -/
namespace ReducedModel.Quarter
open Packed Expr

def pass (strict : Bool) (e : Expr) := check (2^256) (2^5632) 22 14 strict e

lemma tested {x y : ℝ} {e : Expr} {strict : Bool} (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hp : strict = true → 0 < x) (h : pass strict e = true) : 0 < ev x y e :=
  positive hx hy hp h

def radial (f : Expr → Expr → Expr → Expr → Expr) (a d p q : Expr) :=
  f (d+a) d (d*q+a*p) (d*q)

lemma test_ll : pass true ((pForm 1 (1+X) 1 (1+Y))*(1+Y)^3) = true := by
  decide +kernel
#print axioms test_ll

lemma test_lhi : pass true (pForm 1 (1+X) ((1+X)*(1+Y)+X*Y) ((1+X)*(1+Y))) = true := by
  decide +kernel
#print axioms test_lhi

lemma test_lho : pass true (pForm 1 (1+X) (1+2*X+(1+X)*Y) (1+X)) = true := by
  decide +kernel
#print axioms test_lho

lemma test_hli : pass true (pForm ((1+X)*(1+Y)+X*Y) ((1+X)*(1+Y)) 1 (1+X)) = true := by
  decide +kernel
#print axioms test_hli

lemma test_hlm : pass true (pForm ((1+X)*(1+Y)+X*(1+2*Y)) ((1+X)*(1+Y)) 1 (1+X)) = true := by
  decide +kernel
#print axioms test_hlm

lemma test_hlo : pass true (pForm (1+3*X+(1+X)*Y) (1+X) 1 (1+X)) = true := by
  decide +kernel
#print axioms test_hlo

lemma test_r0 : pass true (radial rForm (55*X) (100*(1+X)) Y (4*(1+Y))) = true := by
  decide +kernel
#print axioms test_r0

lemma test_s0 : pass false (radial sForm (55+100*X) 100 Y (4*(1+Y))) = true := by
  decide +kernel
#print axioms test_s0

lemma test_l0 : pass false (radial lForm (55+100*X) 100 Y (4*(1+Y))) = true := by
  decide +kernel
#print axioms test_l0

lemma test_r1 : pass true (radial rForm (46*X) (100*(1+X)) (1+2*Y) (4*(1+Y))) = true := by
  decide +kernel
#print axioms test_r1

lemma test_s1 : pass false (radial sForm (46+100*X) 100 (1+2*Y) (4*(1+Y))) = true := by
  decide +kernel
#print axioms test_s1

lemma test_l1 : pass false (radial lForm (46+50*X) (100*(1+X)) (1+2*Y) (4*(1+Y))) = true := by
  decide +kernel
#print axioms test_l1

lemma test_l1b : pass false (radial lForm (50+100*X) 100 (1+2*Y) (4*(1+Y))) = true := by
  decide +kernel
#print axioms test_l1b

lemma test_r2 : pass true (radial rForm (46*X) (100*(1+X)) (2+4*Y) (4*(1+Y))) = true := by
  decide +kernel
#print axioms test_r2

lemma test_s2 : pass false (radial sForm (46+100*X) 100 (2+4*Y) (4*(1+Y))) = true := by
  decide +kernel
#print axioms test_s2

lemma test_l2 : pass false (radial lForm (46+100*X) 100 (2+4*Y) (4*(1+Y))) = true := by
  decide +kernel
#print axioms test_l2

end ReducedModel.Quarter
