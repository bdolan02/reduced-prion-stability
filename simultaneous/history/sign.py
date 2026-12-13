"""Rational constant checks for SIGN.md. Python 3 standard library only."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("Enable assertions")


def exp_bounds(x, n=20):
    """Bound exp(x) by the series and a geometric majorant of its tail."""
    x = F(x)
    assert 0 < x < n+2
    lo = sum(x**j / factorial(j) for j in range(n+1))
    hi = lo + x**(n+1) / factorial(n+1) / (1-x/(n+2))
    return lo, hi


# Global bounds in Section 1.  The function a*log(2/a) is increasing up to 1/14.
a = F(1, 14)
D = F("1.15")
assert exp_bounds(1)[1] < 28 < exp_bounds("3.5")[0]
assert a*F("3.5") <= F(".25")
assert 1 + F("2.25") / 16 < D
assert exp_bounds("1.4")[0] > 4 and a*F("1.4") <= F(".10")
assert 3*(1-1/exp_bounds(".03")[0]) >= a
base = F("1.73")
assert 1+F(3, 4)-a/4 >= base and base-D == F(".58")
assert exp_bounds(1)[1] < base / (base-D)
assert F(".10")+F(".03")+1-(base-D)/D < F(".63")
assert F(".63")*2/16 < F(".08")
q = F(".068")
assert exp_bounds(".08")[1]/16 < q
assert q/2 == F(".034")
print("Section 1 bounds accepted")

# Scalar errors in Section 3.
K = D/2
cost = F(".702")
assert a+F(".63") < cost
assert a <= F(".072") and K*cost <= F(".404")
assert q/2*2*cost <= F(".048")
print("Section 3 bounds accepted")

# Integral costs in Section 4.
assert a+F(".25")/2 <= F(".2") and 1+F(".63")/2 < F(4, 3)
L = 3*D/2-1
assert L == F(".725") < 1
assert L/2-1+F(".2")*3 < 0
assert D*(D-1) < 1
assert (D+F(1, 3))*9 <= F("13.5")
assert F(".2")*q*F("13.5") <= F(".184")
assert exp_bounds(1)[1] < 3 < exp_bounds("1.1")[0]
assert 1-1/exp_bounds(1)[0] > F(".62")
assert F(".62")*5 == F("3.1") and F(3, 2) < F("3.1")
assert D*6 < 7
assert F(".2")*q*7*4 <= F(".381")
assert 4*2*D == F("9.2")
assert F(4, 3)*q*q*F("9.2")*2 <= F(".114")
print("Section 4 bounds accepted")

g = 1 - F(".072") - F(".184")
t = 1 - F(".404") - F(".048") - F(".381") - F(".114")
assert g == F(".744") > 0 and t == F(".053") > 0
print("Guaranteed multipliers of G^2 and K*T", g, t)
