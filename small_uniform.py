"""Exact checks for SMALL_UNIFORM.md. Run python3 -I -B small_uniform.py."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def cutoff(A, n):
    """Compare A / 10^(-n) with Lambda(A), clearing positive powers."""
    eta = A*A/2
    lam = A*10**n
    assert 0 < A <= F(2, 7) and lam >= 1
    # lam^(A/2) * A^(3-A) * eta^4 >= 18
    u, v = A.numerator, A.denominator
    assert lam**u * A**(6*v-2*u) * eta**(8*v) >= 18**(2*v)
    # Independently compare F <= A eta^4/9 at the boundary.
    left = (1+lam)**(2*v-u)
    right = A**(4*v-2*u) * lam**(2*v) * (A*eta**4/9)**(2*v)
    assert left <= right
    print("A =", A, "b = 10^(-%s) passes both sufficient inequalities" % n)


def comparisons():
    # Monotone upper bounds for all 0 < A <= 2/7.
    A = F(2, 7)
    eta = A*A/2
    assert eta == F(2, 49) and 1+eta/2 < 2-A
    assert (A+2)*eta**4/9 < 4
    assert 9 > 2*A**2*eta**3 + 4*A*eta
    assert 1/(2+eta)**2 > F(1, 9)
    # Test the branch inequalities on rational inputs, including the seams.
    count = 0
    for A, x, lam, j in product(
        (F(1, 100), F(1, 10), F(1, 4), F(2, 7)),
        (F(1, 10000), F(1, 3), F(2, 3), F(99, 100)),
        (F(1), F(5, 4), F(100), F(10**6)),
        (F(1, 10), F(1, 2), F(1), F(10))
    ):
        X, k = 1-x, 1+lam*(1-x)
        s, eta = 1-A/2, A*A/2
        D = 1+eta*j
        assert lam*X**2/k <= k/lam
        assert 1+lam-s*lam*x >= (1-s)*lam
        assert 1-s == eta/A
        if D >= 1+eta/2:
            assert (D-1)**2/D**2 > eta**2/9
        elif x < (1-eta)*D and x > eta**2:
            assert X > eta/2
            assert 2*s/eta**2 > D/x
        count += 1
    print(count, "rational comparisons passed")


if __name__ == "__main__":
    cutoff(F(1, 10), 280)
    cutoff(F(1, 5), 110)
    cutoff(F(1, 4), 80)
    comparisons()
