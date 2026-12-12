"""Rational comparisons used in GAIN.md. The inequalities are proved in the guide."""

from fractions import Fraction as R
from math import factorial


def partial(x, n):
    return sum(x**j / factorial(j) for j in range(n + 1))


assert partial(R(7, 10), 3) > 2
assert partial(R(1), 4) > R(8, 3)
x = R(9, 4)
upper = partial(x, 10) + x**11 / factorial(11) / (1 - x / 12)
assert upper < R(19, 2)
assert R(4, 5)**5 < R(1, 2)
assert R(49, 100) < R(4, 5) * R(5, 8)
print(f"Taylor upper bound for exp(9/4) = {upper} < 19/2")

gamma = R(1, 4)
theta = gamma * (1 - gamma) / 5
# The guide proves log 4 > 4/3.
rho_upper = 1 - theta * (1 + R(4, 3))
a = rho_upper / (rho_upper + gamma)
assert gamma * a / (1 - a) == rho_upper == R(73, 80)
assert a == R(73, 93) < 1 / (1 + gamma)
print(f"gamma={gamma} theta={theta} rho<{rho_upper} sufficient a>={a}")
