"""Check (4) and (6) in KINETIC.md using outward-rounded integer endpoints.

The first two columns give the Q interval in tenths. The third is True
for negative t, and the fourth counts the accepted terminal rectangles.
The code uses tau for the normalized ratio T and rho for its band cap.
"""

if not __debug__:
    raise RuntimeError("Use ordinary Python with assertions enabled")

from functools import lru_cache
from fractions import Fraction as F
from math import isqrt, factorial

R = 10**18


def up(n, d):
    return -((-n) // d)


class Interval:
    def __init__(self, lo, hi=None):
        self.lo = lo
        self.hi = lo if hi is None else hi
        assert self.lo <= self.hi

    def __add__(self, t):
        return Interval(self.lo + t.lo, self.hi + t.hi)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, t):
        return self + -t

    def __mul__(self, t):
        v = (self.lo * t.lo, self.hi * t.lo, self.lo * t.hi, self.hi * t.hi)
        return Interval(min(v) // R, up(max(v), R))

    def __truediv__(self, t):
        assert t.lo > 0
        return self * Interval((R * R) // t.hi, up(R * R, t.lo))

    def sq(self):
        hi = max(abs(self.lo), abs(self.hi))
        lo = max(0, self.lo, -self.hi)
        return Interval(lo * lo // R, up(hi * hi, R))


def ratio(n, d=1):
    return Interval(n * R // d, up(n * R, d))


one = ratio(1)
half = ratio(1, 2)
a = ratio(1, 100)
hundred = ratio(100)


@lru_cache(None)
def exp_scalar(x):
    """Enclose exp(x/R), with a Taylor remainder bound before squaring."""
    if x < 0:
        return one / exp_scalar(-x)
    assert x <= 64 * R
    term = one
    val = one
    for j in range(1, 22):
        term = term * Interval(x) / ratio(64 * j)
        val = val + term
    val = Interval(val.lo, val.hi + 1)
    for _ in range(6):
        val = val.sq()
    return val


def exp(x):
    return Interval(exp_scalar(x.lo).lo, exp_scalar(x.hi).hi)


def inter(Q, T):
    return hundred * exp(a * Q) * (one - exp(-a * T)) - T


def ji(Q, T):
    """Enclose the integral of j, which has its maximum in time at Q."""
    q1, q2 = Interval(Q.lo), Interval(Q.hi)
    t1, t2 = Interval(T.lo), Interval(T.hi)
    tc = Interval(min(T.hi, max(T.lo, Q.hi)))
    return Interval(min(inter(q1, t1).lo, inter(q1, t2).lo), inter(q2, tc).hi)


def delta(Q, T):
    return exp(a * (Q - T)) - one + a * (one - exp(-T))


Rmax = ratio(100, 9)
kappa = ratio(1, 99)
d0 = ratio(99, 100)


def minimum(A, B, r):
    """Lower bound on A/x+B*x for positive x up to r, in scaled units."""
    # A, B are lower integer enclosures, r is an upper endpoint.
    if A * R * R >= B * r * r:
        return (A * R) // r + (B * r) // R
    return isqrt(4 * A * B)


def passes(Q, T, chi, rho, negative):
    rq = Rmax * exp(-Q)
    J0 = exp(a * Q) - one
    if negative:
        # The branch with positive Delta uses inequality (4).
        A = a * (exp(T) - one)
        j = exp(a * (Q + T)) - one
        if (j - A).hi <= 0:
            return True
        d = one / (one + kappa * exp(T))
        bound = chi * J0 + (one + rho) * T * j
        return (d * (ratio(2) / rq * A.sq() + j.sq()) - (j - A) * bound).lo > 0
    # Nonnegative t. Enclose Delta by monotonicity, then apply (6).
    D = Interval(
        delta(Interval(Q.lo), Interval(T.hi)).lo,
        delta(Interval(Q.hi), Interval(T.lo)).hi,
    )
    if D.lo >= 0 and chi.hi == 0:
        return True
    B = rho * (one + one / rq)
    X = a * (one - exp(-T))
    j = exp(a * (Q - T)) - one
    IX = Interval(
        (a * (Interval(T.lo) + exp(-Interval(T.lo)) - one)).lo,
        (a * (Interval(T.hi) + exp(-Interval(T.hi)) - one)).hi,
    )
    IJ = ji(Q, T)
    loss = d0 * j.sq() - D * chi * J0
    linear = loss + D * B * IJ
    # Each error endpoint is affine in the normalized ratio.
    for tau in (ratio(2), ratio(11, 5)):
        A = d0 * tau * X.sq()
        hi = kappa * (a * tau + (ratio(2) + rho) * J0)
        lo = kappa * (a * half * B * tau + a * (ratio(2) + rho) * exp(-Q))
        total = A + loss + D * (tau * (one - B) * IX + IJ - Interval(-lo.hi, hi.hi))
        if total.lo + minimum(A.lo, linear.lo, rq.hi) <= 0:
            return False
    return True


def subdivide(Q, T, chi, rho, negative, depth=0):
    if passes(Q, T, chi, rho, negative):
        return 1
    if depth >= 31:
        raise AssertionError(
            (Q.lo / R, Q.hi / R, T.lo / R, T.hi / R, chi.lo / R, rho.lo / R, negative)
        )
    if Q.hi - Q.lo > T.hi - T.lo:
        m = (Q.hi + Q.lo) // 2
        args = [(Interval(Q.lo, m), T), (Interval(m, Q.hi), T)]
    else:
        m = (T.hi + T.lo) // 2
        args = [(Q, Interval(T.lo, m)), (Q, Interval(m, T.hi))]
    return sum(subdivide(q, t, chi, rho, negative, depth + 1) for q, t in args)


def check_constants():
    """Check the strict numerical comparisons with rational Taylor bounds."""

    def enclosure(x):
        x = F(x)
        assert 0 <= x <= 16
        term = total = F(1)
        for order in range(1, 81):
            term *= x / order
            total += term
        return total, total + term * x / 81 / (1 - x / 82)

    def lower(x):
        return enclosure(x)[0]

    def upper(x):
        return enclosure(x)[1]

    # Histories and the two small-value excursions.
    assert F(100, 99) + 1 / F(".0825") < 14
    assert F(".98") ** 100 > F(".1")
    assert lower("2.7") > 14
    assert (1 + F(".9") / 12) * (1 - 1 / lower("2.8")) - F(".0012") > 1
    assert lower(3) > F("12.1") and F(".78") * 370 > 286
    assert F(".1") / upper("3.7") > F(".0024")
    assert 2 * F(".0024") / (F(100, 9) + F(220, 99)) == F(
        ".00036"
    )  # f is strictly larger
    # Bound log(1/.00036) above by exponentiating the desired upper bound.
    assert lower(8 * (1 - F(".00036")) ** 2) > 1 / F(".00036")
    r_hi = F(100, 9) / lower("3.5")
    assert F(".016") * (1 + F(9, 100) * upper("5.5")) < F(".37")
    assert F(".016") * (1 + r_hi) < F(".022")
    assert F(".99") * (upper(F("5.5") / 99) - 1) < F(".057")
    assert F(".01") / (1 + r_hi) > F(".0074") > 8 * F(".016") * F(".057")
    # Negative and positive t outside the rectangles.
    assert lower(5) > 121 and 1 / (1 + upper(".1") / 99) > F(".988")
    assert F(50, 9) / lower("14.6") < F(".000003") < F(".45") * F(".0001") * F(".3")
    assert lower(".25") > F(5, 4) and F(".01") * upper(".0025") < F(".011")
    assert F(".99") * F(".008") ** 2 > F(".000155") / 4
    assert 1 - 1 / lower(".03") > F(".029")
    assert F(100, 9) / lower(15) * (F(".18") + F(".005") * 225 * upper(".15")) < F(
        ".00001"
    )
    assert 100 * upper(".15") * (1 - 1 / upper(".5")) - 50 < -4
    assert F(3, factorial(22)) < F(1, R)


def main():
    check_constants()

    for left, right in ((0, 26), (26, 35), (35, 55), (55, 65), (65, 150)):
        chi = ratio(85 if 26 <= left < 65 else 0, 100)
        rho = ratio(16 if left == 35 else 0, 1000)
        Q = Interval(left * R // 10, right * R // 10)
        for neg, T in (
            (True, Interval(R // 10, 5 * R)),
            (False, Interval(0 if chi.hi else R // 4, 50 * R)),
        ):
            print(left, right, neg, subdivide(Q, T, chi, rho, neg))


if __name__ == "__main__":
    main()
