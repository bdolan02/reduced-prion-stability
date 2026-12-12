"""Rational checks for SECANT.md. Run with python3 -I -B secant.py."""
from fractions import Fraction as F
from itertools import product
from math import factorial

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

A, s, B = F(2, 7), F(3, 5), F(18, 25)


def log_bounds(q):
    """The positive series for log(q) with a geometric tail bound."""
    z = (F(q) - 1) / (F(q) + 1)
    assert 0 <= z < 1
    lo = sum(2 * z**i / i for i in range(1, 81, 2))
    return lo, lo + 2 * z**81 / (81 * (1 - z*z))


def constants():
    assert 2*A + (1-A)*s == 1 and (2-s)*A == F(2, 5)
    assert F(6, 5)*s == B and s/5 < F(1, 7)
    assert F(5, 8) + F(5, 36) + F(5, 48) < 1
    assert 51**2 < 4*18*45
    assert log_bounds(5)[1] < F(12, 7)
    lo, hi = log_bounds(6)
    assert F(16, 9) < lo < hi < 2
    assert 6**2 < 2**7 and F(3, 14) > F(1, 5)
    assert s*log_bounds(F(6, 5))[0] > F(2)**2/24 - F(2, 14) == F(1, 42)
    assert F(6, 5)*lo > F(32, 15) and F(32, 15)**5 > F(7, 2)**3
    assert F(5, 2)*log_bounds(F(7, 2))[1] < F(63, 20)
    assert sum(F(63, 20)**i/factorial(i) for i in range(12)) > 22
    assert F(63, 20)*F(22, 21) == F(33, 10)
    assert log_bounds(F(9, 4))[1] < F(41, 50)
    assert F(33, 10)+F(5, 2)*(F(41, 50)-1) < 4*B
    assert F(5, 2)*F(4, 9) < 4*(1-B)
    print("Exact constant checks passed")


def derivative():
    # Rational powers are exact by using y and z that are nth powers.
    # For identity (8), H and -y U_y can be independent algebraic inputs.
    n = 0
    lower = 0
    roots = [F(1, 4), F(2, 3), F(1), F(5, 4), F(3)]
    for (N, i, j), a, b, beta, x, v, w in product(
        [(4, 1, 0), (4, 1, 2), (7, 5, 1), (10, 1, 8)],
        [A, F(1, 2), F(9, 10)], [F(1, 100), F(1, 3)],
        [F(1, 10), F(1, 2), F(99, 100)],
        [F(1, 10), F(9, 10), F(1), F(11, 10), F(4)], roots, roots
    ):
        gamma = F(i, N)
        assert i+j < N and gamma <= 1-A
        y, z = v**N, w**N
        Y, Z = v**i, w**i
        D1 = 1-beta+beta*w**(N-j)
        D = 1-beta+beta*v**j*w**(N-j)
        m = gamma if y == 1 else (Y-1)/(y-1)
        R = (D/D1-1)*(Y-1)+(D/D1)*(D1-1)*(Z-1)
        assert R >= 0 and (R or z == 1)
        if D > 1:
            assert R >= gamma*(D-1)**2/D
        if D < 1 and y >= 1:
            assert R >= gamma*(1-D)**2
        if D < 1 and y < 1 and not (y < z < 1):
            assert R >= m*(1-D)**2
        if y < z < 1:
            # Exceptional logarithmic comparison, using exact enclosures.
            assert R*log_bounds(1/y)[0] >= m*(1-D)*(1-y)*log_bounds(1/D)[1]
            lower += 1
        h = x/D-1
        dx = a+b-a*x-b*x*y/D
        dv0 = (Y-1)*h+(D1-1)*(Y-Z)/D1
        X = 1-x
        Q = X**2/x
        lam = a/b
        assert D*dv0 == -X*(Y-1)-R
        if x >= 1:
            dv = dv0+gamma*(1-1/x)*dx/b
            assert D*dv == -R-X*(Y-1-gamma*(y-D))-gamma*(1+lam)*D*Q
            assert dv < 0 if x > 1 else dv <= 0
        else:
            H, transport = F(2, 7)+D1, F(1, 5)+Q
            dv = dv0-(X*H*dx/x+transport*h)/b
            J = m/H
            assert D*dv/H == (-R/H+X*(1-D)+X*(J-1)*(1-y)
                              -(1+lam)*D*Q+(D-x)*transport/(b*H))
            k = 1+lam*X
            r = (1+lam)/k
            assert (1-X)/k == 1-r*X
            assert 1+lam-B*lam*x == k*(B+(1-B)*r)
        n += 1
    print(n, "exact derivative substitutions including", lower, "logarithmic cases")


if __name__ == "__main__":
    constants()
    derivative()
