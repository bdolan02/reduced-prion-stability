"""Prove the interval part of (1) in ZWEIGHT.md.

Run from the repository root with python3 -I -B zweight/interval.py.
"""

from functools import lru_cache
from math import factorial


if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

SCALE = 1 << 56
MAX_DEPTH = 42


def ceil_div(numerator, denominator):
    """Round toward positive infinity, including for negative numerators."""
    return -((-numerator) // denominator)


class Interval:
    """Closed interval [lo/SCALE, hi/SCALE], with integer endpoints."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = lo
        self.hi = lo if hi is None else hi
        assert isinstance(lo, int) and isinstance(self.hi, int) and lo <= self.hi

    def __add__(self, other):
        if isinstance(other, int):
            return Interval(self.lo + other * SCALE, self.hi + other * SCALE)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, int):
            other = Interval(other * SCALE)
        products = (
            self.lo * other.lo, self.lo * other.hi,
            self.hi * other.lo, self.hi * other.hi,
        )
        return Interval(min(products) // SCALE, ceil_div(max(products), SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, int):
            other = Interval(other * SCALE)
        assert other.lo > 0
        reciprocal = Interval(
            SCALE**2 // other.hi, ceil_div(SCALE**2, other.lo)
        )
        return self * reciprocal

    def square(self):
        left, right = self.lo**2, self.hi**2
        low = 0 if self.lo <= 0 <= self.hi else min(left, right)
        return Interval(low // SCALE, ceil_div(max(left, right), SCALE))

    def split(self):
        mid = (self.lo + self.hi) // 2
        assert self.lo < mid < self.hi
        return Interval(self.lo, mid), Interval(mid, self.hi)


@lru_cache(maxsize=60000)
def exp_endpoint(t):
    """Enclose exp(t/SCALE) using a reduced argument and seven squarings."""
    assert -16 * SCALE <= t <= 16 * SCALE
    x = Interval(t) / 128
    # |x| <= 1/8. The degree-12 remainder is at most 2/(8^13 * 13!).
    assert 2 * SCALE < 8**13 * factorial(13)
    result = Interval(SCALE)
    for k in range(12, 0, -1):
        result = 1 + (x * result) / k
    result = result + Interval(-1, 1)
    for _ in range(7):
        result = result.square()
    return result


def exp(x):
    return Interval(exp_endpoint(x.lo).lo, exp_endpoint(x.hi).hi)


def entropy(u):
    """L(exp(u)) decreases up to zero and increases from zero onward."""
    left = exp_endpoint(u.lo) - 1 - Interval(u.lo)
    right = exp_endpoint(u.hi) - 1 - Interval(u.hi)
    low = 0 if u.lo <= 0 <= u.hi else min(left.lo, right.lo)
    return Interval(low, max(left.hi, right.hi))


def rational(numerator, denominator):
    return Interval(numerator * SCALE) / denominator


TENTH = rational(1, 10)
TWENTIETH = rational(1, 20)
K_INTERCEPT = rational(85, 1000)
K_SLOPE = rational(26, 100)


def lower_bound(u, v, p, one_minus_rho, square_coeff):
    """Return the scaled lower endpoint for E, or None to request a split."""
    Y = exp(u) - 1
    z = exp(v)
    Z = z - 1
    q = (exp((u - v) / 100) - 1) * 100
    k = K_INTERCEPT + K_SLOPE * z
    denominator = 1 - TWENTIETH * q
    if denominator.lo <= 0:
        return None

    # The ratio G_p(y)/L(y) is an average of exp(p*w) between 0 and u.
    # Keep both endpoints of this enclosure because q can have either sign.
    w = Interval(min(0, u.lo), max(0, u.hi))
    factor = 1 + (2 - p) * exp((1 - p) * v + p * w)
    r_minus_z = z * (exp(p * (u - v)) - 1)
    base = (
        TENTH * Y.square() + one_minus_rho * Z * Y + r_minus_z * Y
        - k * Z * q - factor * q * entropy(u) / 100
    )
    linear = Z - TENTH * q * (2 * z - 1)
    return (base - square_coeff * linear.square() / denominator).lo


def prove_slab(p, floor, one_minus_rho, square_coeff):
    """Bisect the longer side. Keep the cut in both closed children."""
    positive = local = max_depth = 0
    stack = [(Interval(floor * SCALE, 3 * SCALE),
              Interval(floor * SCALE, 3 * SCALE // 4), 0)]
    while stack:
        u, v, depth = stack.pop()
        if 1000 * max(abs(u.lo), abs(u.hi), abs(v.lo), abs(v.hi)) <= SCALE:
            local += 1  # Entire box is covered by the analytic argument.
            continue
        bound = lower_bound(u, v, p, one_minus_rho, square_coeff)
        if bound is not None and bound > 0:
            positive += 1
            max_depth = max(max_depth, depth)
            continue
        if depth >= MAX_DEPTH:
            raise ValueError("Unproved scaled box", u.lo, u.hi, v.lo, v.hi, bound)
        if u.hi - u.lo >= v.hi - v.lo:
            stack.extend((child, v, depth + 1) for child in u.split())
        else:
            stack.extend((u, child, depth + 1) for child in v.split())
    return positive, local, max_depth


def main():
    positive = local = max_depth = 0
    for j in range(16):
        print("slab", j, flush=True)
        p = Interval(j * SCALE // 16, (j + 1) * SCALE // 16)
        # The last two arguments are 1-rho and rho^2/3.6.
        if j < 8:
            counts = prove_slab(p, -13, rational(3, 10), rational(49, 360))
        else:
            counts = prove_slab(p, -6, rational(1, 2), rational(5, 72))
        positive += counts[0]
        local += counts[1]
        max_depth = max(max_depth, counts[2])
    print("positive leaves, local leaves, max tested depth", [positive, local, max_depth])


if __name__ == "__main__":
    main()
