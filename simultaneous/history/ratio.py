"""Endpoint checks for LARGER_RATIO.md. Python 3 standard library only."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("Enable assertions")


def exp_bounds(x, n=20):
    x = F(x)
    assert 0 < x < n+2
    low = sum(x**j / factorial(j) for j in range(n+1))
    high = low + x**(n+1)/factorial(n+1)/(1-x/(n+2))
    return low, high


a = F(1, 14)
D = F("1.03")
C = F(".0225")
assert exp_bounds(1)[1] < 28 < exp_bounds("3.5")[0]
assert a*F("3.5") == F(".25")
assert 1+F("2.25")/100 == 1+C < D
assert 3*(1-1/exp_bounds(".03")[0]) > a
assert F(".75")-a/4 > F(".73") > C
assert 4 < exp_bounds("1.4")[0] and F("1.4")*a == F(".10")
assert F("1.13")+F(".25") == F("1.38") < F(".014")*100
q = F(".0102")
assert exp_bounds(".014")[1]/100 < q
print("Section 1 bounds accepted")

cost = F("1.202")
assert a+F("1.13") < cost
assert 5*a/2 < F(".179") and F(5, 8)*D*cost < F(".774")
assert q/2 == F(".0051") and q*cost < F(".013")
print("Section 3 bounds accepted")

assert 1/a-1 == 13 and D-1 < 1
assert 1+F("1.13") == F("2.13")
assert 4*D*2 < F("9.2")
assert F("2.13")*q*q*F("9.2")*2 < F(".005")
assert -F(1, 2)+F("1.5")*C+2*a < 0
assert 2 < exp_bounds(1)[0] <= exp_bounds(1)[1] < 3 < exp_bounds("1.1")[0]
assert (1+F("1.1"))**2 < 5
assert 3*F("3.1")+D*2*5 < 20
assert 1-1/exp_bounds(1)[0] > F(".62")
assert 2*D/F(".62") < F("3.4")
assert q*20*a*F("3.4")*2 < F(".100")
assert D*(D-1) < 1 and D*4 == F("4.12")
assert D*q*a*F("7.12")*9 < F(".049")
print("Section 4 bounds accepted")

g = 1 - F(".179") - F(".049")
t = 1 - F(".774") - F(".013") - F(".005") - F(".100")
assert g == F(".772") > 0 and t == F(".108") > 0
print("Guaranteed multipliers of G^2 and K*T", g, t)
