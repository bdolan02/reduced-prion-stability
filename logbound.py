"""Exact constants for LOGBOUND.md. No numerical ODE solving."""
from fractions import Fraction as F
from math import factorial


def exp_lower(q):
    return sum(q**j / factorial(j) for j in range(7))


assert exp_lower(F(16, 5)) > 10
assert exp_lower(F(17, 10)) > 5
assert (F(16, 5)+F(17, 10))/(1-F(1, 50)) == 5
assert F(8, 25)**2 > F(1, 10)
# Equality of two cubic polynomials at four distinct points.
for a in map(F, (0, 1, 2, 3)):
    left = F(32, 5)*(a+F(1, 5))**2-(1+2*a)*(F(1, 5)+2*a+2*a**2)
    right = F(267, 15625)+(F(8, 25)-a)*(4*a*a+F(22, 25)*a+F(76, 625))
    assert left == right
print("Logarithm bounds and cubic identity passed")
a, b, beta = F(1, 10), F(1, 5), F(1, 2)
r = (1+beta*a/b)/(1+4*b/(5*a))
loss = r/a*(F(1, 2)+r/6+r*r/3)
assert r == F(25, 52) and loss == F(222125, 70304) < F(16, 5)
print("Second bound on log loss", loss)
for lower_b, upper_gamma in [(F(1, 4), F(1, 8)), (b, F(1, 40))]:
    margin = lower_b/beta-F(3, 8)-upper_gamma
    assert margin == 0
    print("Equality of endpoint coefficients at b =", lower_b, "and gamma =", upper_gamma)
