"""Exact illustrative checks for Section 7 and OBSTRUCTIONS.md."""
from fractions import Fraction as F
from itertools import product
from math import factorial


def test_rates():
    trials = [(4, F(23, 25), 5), (2, F(19, 20), 1), (1, F(4, 5), 1)]
    grid = list(map(F, ("1/100", "1/5", "1/2", "9/10", "1", "11/10", "2", "20")))
    count = 0
    for n, a, c in trials:
        g = F(1, n)
        k = a/(1-a)
        eta = 1-1/(a*(1+g))
        cost = max(1/(4*g*eta), c, c/(4*eta), ((1+1/(c*eta))**n-1)/4)
        assert eta > 0 and k > cost
        for u, v in product(grid, repeat=2):
            y, f = u**n, v**n
            Y, Z = y-1, f-1
            A, B = Y*(u-1), Z*(v-1)
            H = (f*v-1)/(1+g)-Z
            assert B-(1+g)*H == 1+g*Z-v >= 0
            m = 1 if f <= 1 else c
            Q = k*A+m*eta*B+Z*(u-1)-m*Y*(v-1)
            assert Q >= 0 and (Q == 0) == (y == f == 1)
            count += 1
        print("gamma", g, "a", a, "c", c, "margin", k-cost)
    print(count, "exact scalar comparisons")


def test_obstructions():
    a, b, g = F(1, 4), F(1, 1000), F(1, 2)
    u, v = F(1, 100), F(10)
    y, f = u**2, v**2
    Y, Z = y-1, f-1
    k = a/(1-a)
    H = (f*v-1)/(1+g)-Z
    C = (1-u)/2
    assert 1-b*Y-b/k*Z == F(7039999, 10000000)
    constant = (k*Y+Z)*(u-1)
    slope = (Z-Y)*(v-1)-C*H/a
    assert constant == -F(97680033, 1000000)
    assert slope == -F(2226609, 10000)
    print("Rescaled loss, constant and slope", constant, slope)
    # Piecewise-linear forcing. Use log 2 > 2/3, exp(4) > 50.
    lo, hi, mid = -F(1, 100), F(1, 2), F(1, 5)
    assert (51+102)*(hi+lo)/2+F(7497, 2)*lo == 0
    assert (1+lo)-F(1, 2)/(1+lo) > 0
    assert mid-F(1, 2)/(1+mid) == -F(13, 60)
    assert sum(F(4**i, factorial(i)) for i in range(8)) > 50
    gain = F(13, 60)*(F(2, 3)-F(1, 50))
    cost = F(1, 6*50)+F(1, 100)+F(1, 100)+F(4, 50**6)
    assert cost < F(3, 100) < F(14, 100) < gain
    print("Upper bound for the driven period integral is below -11/100")


if __name__ == "__main__":
    test_rates()
    test_obstructions()
