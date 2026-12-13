"""Rational endpoint checks for PROOF.md with Taylor enclosures.

Monotonicity, the reduction to endpoints and trajectory arguments are in the
proof. All operations here use Python 3 standard library exact arithmetic.
"""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("Enable assertions")


def exp_box(x):
    # For t >= 0 sum through degree 14. Starting at degree 15 the next
    # term is at most t/16 times the current term.
    t = F(x)
    assert 0 <= t < 16
    lo = sum(t**n/factorial(n) for n in range(15))
    hi = lo + t**15/factorial(15)/(1-t/16)
    return lo, hi


def check(label, value, limit, strict=False):
    assert isinstance(value,F) and isinstance(limit,F)
    assert (value < limit if strict else value <= limit), (label,value,limit)
    print(label, value, "<" if strict else "<=", limit, "margin", limit-value)


def main():
    l,h = F(3,4),F(5,4)
    b,c,beta = F(1,6),F(1,4),F(2,3)
    a = h*b
    z = F(3,2)
    v = F(41,100)
    assert F(8,3)<exp_box(1)[0]<exp_box(1)[1]<3
    assert exp_box(F(11,10))[0]>3
    assert exp_box(F(8,3))[0]>14
    assert exp_box(v)[0]>z
    assert exp_box(F(7,5))[0]>4
    assert exp_box(F(7,4))[1]<6
    assert exp_box(F(39,100))[1]<F(37,25)
    print("PASS all exponential bounds from degree 14 with geometric tail")
    assert a == F(5,24) and b*c == F(1,24)
    assert (1+1/l)/b == 14 and (1+1/h)/b>3
    up = b*F(8,3)
    assert up == F(4,9) and h*up==F(5,9)
    # Convex in lambda on the compact interval.
    for lam in [l,h]:
        check("3.1 H(Z), lambda="+str(lam),c*(1+1/lam+up*lam),F(2,3))
    assert F(1,27)>(F(2,3)-F(1,2))**2
    D = 1+beta*(z-1)
    d = beta*z
    K = h*D
    C = D-1
    assert D==F(4,3) and d==1 and d/D==F(3,4) and K==F(5,3)
    assert C/d==F(1,3) and h*C-1==-F(7,12)
    assert (1+F(3,4)/h)/D==F(6,5)
    deficit = 1-F(1,5)*F(7,4)
    assert deficit==F(13,20)
    down = b*F(7,5)+deficit/l
    assert down==F(11,10)
    assert 1-a-h*up>0
    R = F(7,4)
    check("(5) R",1+deficit+a*(F(7,5)-1),R,True)
    check("(5) exponent radius",c*(down+up),F(39,100),True)
    q = c*(1+F(37,25))/2
    assert q==F(31,100)
    # Cubic estimate and both Jensen weights.
    assert F(4,6) >= F(3,4)**2
    assert F(1,2)+F(3,4)==F(5,4)
    w = F(2,5)
    base = F(4,5)
    assert base/l==F(16,15)
    mixed = max(beta*base/(w*w),base/(l*(1-w)**2))
    assert mixed==F(10,3)
    prefactor = R*(1+d/D)*q*q/(2*l)
    check("(9) mixed cubic",prefactor*mixed,F(2,3))
    check("(9) positive v cubic",prefactor*base,F(1,6))
    assert -1+a*(F(1,4)+2)<0
    assert -1+a/4+F(5,4)*h*up<0
    assert 2*a+h*up==F(35,36)
    assert beta*(1+F(3,8))<=1
    assert 1-(1+h*beta)/3==F(7,18)
    check("(10) G^2 charge",q*F(3,8)*F(18,7)**2,F(4,5))
    check("(11) mixed average",-1/h+b*(-1+h*F(21,10)+5),F(1,3),True)
    assert F(9,8)**2>=F(9,8)  # (9/8)^2 >= (3/(2 sqrt(2)))^2
    assert 3*beta==2 and F(3,2)*F(9,8)/l==F(9,4)
    mixed_cost = q*F(1,3)*F(9,4)
    assert mixed_cost==F(93,400)
    check("5.3 N0",h*C-1+K*(a*(1+v+C/d)+h*up),F(1),True)
    assert d/D<=l and q*2==F(31,50)
    check("5.3 lower tail",h*C-1+a*(h*C-1+K*(v+C/d)+z),F(0),True)
    check("5.3 reversed segment",C-1/h+b*(h*C-1+K*(1+2*v+C/d)+(2+v)*z),
          F(2,3),True)
    assert 2*d/D*2<=4 and 2*z/l==4 and c*4*F(2,3)==F(2,3)
    cases = [F(2,3),F(2,3)+mixed_cost,F(31,50)+F(1,6)]
    check("(12) largest KT charge", max(cases),F(9,10),True)
    assert 1-max(cases)==F(121,1200)
    assert b<1/h and c/l<1 and beta<1/h
    # The square identity is checked separately by identities.py.
    assert b*(1+l)*504==12**2+3 and (1-b*l)*504==21**2
    print("PASS rate overlaps at b=1/6 and b=1/lambda")
    print("Retained at least 1/5 of G^2 and 1/10 of KT in (12).")


if __name__=="__main__":
    main()
