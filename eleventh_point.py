"""A point at which the candidate energy increases, in normalized coordinates.
No claim of recurrence. Run with assertions enabled.
"""

from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Assertions required")


def log_bounds(v):
    assert 1 <= v <= 6
    q = (v - 1) / (v + 1)
    low = sum(2 * q**j / j for j in range(1, 81, 2))
    return low, low + 2 * q**81 / (81 * (1 - q * q))


t = Q(5, 4)
x = Q(7, 20)
u = Q(107, 100)
z = u**11
beta = Q(99, 100)
lam = 10
y = t**11
D = 1 + beta * (z - 1)
c = Q(86, 21) + Q(11, 20) * (t - Q(21, 20))
F = t * c
eta = 1 + t * Q(11, 20) / c
P = 11 * y / (y - 1) - t / (t - 1)
g = F * (t - 1) / (y - 1)
X = 1 - x
h = lam * X * g
J = 1 + h
w = h / J
# I1 from partial fractions. I2 uses log J - log x.
lx = log_bounds(1 / x)
lj = log_bounds(J)
assert P > eta and D > x and t > 1
bounds = []
for i in (0, 1):
    I1 = x * J / (X + h) * (lx[i] / X - lj[1 - i] / h)
    I2 = x * J / (X + h) * ((lx[i] + lj[i]) / (X + h) - 1 / J)
    A = eta * I1 + (P - eta) * I2 - 1 / (lam * X)
    B = (
        (1 - x / D) * A
        - x * g * (y - 1) / D
        - 1
        - x * F * (1 - 1 / D) * (u - 1) / (w * X)
    )
    bounds.append(B)
assert Q(848, 100000) < bounds[0] <= bounds[1] < Q(850, 100000)
print("p=0, beta=99/100, a=gamma=1/11, a/b=10")
print("x=7/20, y=(5/4)^11, z=(107/100)^11")
print("0.00848 < V'/(lambda H_* Q) < 0.00850")
