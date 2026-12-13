"""Independent rational enclosures of the monotone integrands, no logs."""
from fractions import Fraction as F
import sys

if not __debug__:
    sys.exit("run with assertions enabled")

N = 500_000
S = 10**12


def enclose(h):
    p, q = h.numerator, h.denominator
    # f1(v)=x(1+h)v / [(1-Xv)(1+hv)] and
    # f2(v)=xv / [(1+h)-(h+X)v], after a variable change for I2.
    a = b = 0
    for i in range(N):
        a += 2*(p+q)*i*N*S // ((5*N-3*i)*(q*N+p*i))
        b += 2*q*i*S // (5*(q+p)*N-(5*p+3*q)*i)
    return tuple((F(k, N*S), F(k+N+S, N*S)) for k in (a,b))


x = F(2,5)
X = 1-x
lam = 3
k = 1 + lam*X
assert k == F(14,5) and k**19 < (1+lam)**18 and k > 1 and k < 1+lam
assert X + F(1,lam) == F(14,15) # not used in the derivative
brackets = {}
for h in (F(0), F(3,2), F(9,5)):
    brackets[h] = enclose(h)
    print("h =",h,"I1, I2 endpoint enclosures")
    for lo,hi in brackets[h]:
        print(" ",lo,"to",hi)
        assert 0 < lo < hi < 1
for n,eta,left,right,a,c,claim in (
    (19,1,F(0),F(3,2),F(351,1000),F(225,1000),F(881,48000)),
    (19,1,F(3,2),F(9,5),F(436,1000),F(2117,10000),F(114193,60000000)),
    (22,0,F(0),F(9,5),F(0),F(2117,10000),F(1707017,30000000)),
):
    pi = n*F(199,400)
    assert 0 <= eta < pi
    assert a <= brackets[left][0][0]
    assert c <= brackets[right][1][0]
    A = eta*a + (pi-eta)*c - 1/(lam*X)
    assert X*A-1 == claim and claim > 0
    assert A > 1 and A*x/(A-1) < 1
    print("n >=",n,"eta >=",eta,"h",left,right,"normalized drift >=",claim)
# Negative cases for this specific test at h=9/5 and gamma=1/200.
for n,eta in ((18,1),(21,0)):
    hi1,hi2 = (pair[1] for pair in brackets[F(9,5)])
    upper = X*(eta*hi1+(n*F(199,400)-eta)*hi2)-F(4,3)
    assert upper < 0
    print("n =",n,"eta =",eta,"h = 9/5, gamma = 1/200, drift <=",upper)
# Same x=2/5 and h panel already verified. Change lambda slightly.
lam = F(5,2)
assert lam*X == F(3,2) and 1+lam*X == F(5,2)
assert F(5,2)**21 < F(7,2)**20
gain = X*21*F(199,400)*F(225,1000) - 1 - 1/lam
assert gain > 0
print("lambda = 5/2, n >= 21, eta >= 0, normalized drift >=",gain)
