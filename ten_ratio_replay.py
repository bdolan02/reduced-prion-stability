"""Independent rational replay for the lambda <= 10 comparison.

Run python3 -I -B ten_ratio_replay.py. No imports from the integer verifier.
Uses adaptive subdivision for the lower test and a distinct bisection
policy for the upper tests. All endpoints are exact fractions. Chord and
Jensen samples have outward rounding to multiples of 10**(-14).
"""

from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt

if not __debug__:
    raise RuntimeError("Run without -O")

ZERO, ONE = Q(0), Q(1)
LIMIT = 10
KNOTS = (ZERO, Q(2, 5), ONE, Q(5, 4), Q(2))
SCALE = 10**14


def series(x, terms=14):
    term = total = ONE
    for j in range(1, terms + 1):
        term = term * x / j
        total += term
    ratio = x / (terms + 2)
    assert 0 < ratio < 1
    return total, total + term * x / (terms + 1) / (1 - ratio)


def history():
    # t <= 3/5 implies -log(y) > 5.  L >= 50/9 and 1-a <= 9/10.
    assert series(Q(1, 2))[1] < Q(5, 3)
    lag = Q(5, 2)
    rate = Q(9, 50)
    cost = Q(39, 50)
    assert 1 - rate - (1 - (lag + 1) * rate) / series(lag)[0] > cost
    decay = 1 / series(cost)[0]
    tail = 1 / series(5 - Q(9, 10) * lag)[0]
    assert decay + (1 - decay) * tail < Q(1, 2)
    assert Q(539, 500)**9 < 2
    assert 10 * (1 + LIMIT) < 2**10
    print("History and upper cutoff passed", flush=True)


def middle(t):
    u = 1 - t
    val = 4 - Q(44, 5) * u + Q(71, 20) * u**2 + Q(3, 10) * u**3 + Q(8, 5) * u**4
    deriv = Q(44, 5) - Q(71, 10) * u - Q(9, 10) * u**2 - Q(32, 5) * u**3
    second = Q(71, 10) + Q(9, 5) * u + Q(96, 5) * u**2
    return val, deriv, second


AT_FIRST = middle(KNOTS[1])[0]


@lru_cache(maxsize=8192)
def weight(t):
    if t < KNOTS[1]:
        return AT_FIRST * (t / KNOTS[1])**4
    if t < 1:
        return middle(t)[0]
    if t < KNOTS[3]:
        return 6 * t - 2
    return Q(22, 5) * t


def elasticity():
    # F'' is positive and decreasing between 2/5 and 1. Bound the
    # numerator of -eta' on adaptive intervals inside that piece.
    assert AT_FIRST > 0 and middle(KNOTS[1])[1] > 0
    assert middle(ONE)[0] == 6 * ONE - 2 == 4
    assert 6 * KNOTS[3] - 2 == Q(22, 5) * KNOTS[3]
    assert middle(ONE)[1] / weight(ONE) >= Q(1, 2)
    pending = [(KNOTS[1], ONE)]
    leaves = 0
    while pending:
        left, right = pending.pop()
        _, slope, curvature = middle(left)
        value, maximum_slope, _ = middle(right)
        if left * slope**2 > value * (maximum_slope + right * curvature):
            leaves += 1
        else:
            assert right - left > Q(1, 10**6)
            mid = (left + right) / 2
            pending.extend(((left, mid), (mid, right)))
    # eta on the other open pieces is 4, 6t/(6t-2), 1, respectively.
    print("Elasticity leaves", leaves, flush=True)


def lower():
    # F(s^18)/s increases because 18 eta >= 9. Its right-end value
    # works even on the interval containing 0.
    pending = [(ZERO, ONE)]
    volume = ZERO
    leaves = 0
    while pending:
        left, right = pending.pop()
        lo, hi = left**18, right**18
        midpoints = (1 - lo**10) / (9 * (1 - left**2))
        factor = Q(539, 500) if hi <= Q(3, 5) else ONE
        if factor * (midpoints - weight(hi) / right) > max(0, Q(5, 2) - weight(lo)) * right**19:
            volume += right - left
            leaves += 1
        else:
            assert right - left > Q(1, 10**7)
            mid = (left + right) / 2
            pending.extend(((left, mid), (mid, right)))
    assert volume == 1
    print("Lower leaves", leaves, "total length", volume, flush=True)


@lru_cache(maxsize=8192)
def root_up(y):
    assert y >= 0
    result = Q(isqrt(y.numerator * SCALE**2 // y.denominator) + 1, SCALE)
    assert result * result > y
    return result


@lru_cache(maxsize=8192)
def moments(t):
    powers = [t**i for i in range(10)]
    total = sum(powers)
    mean = sum(j * v for j, v in enumerate(powers)) / total
    r = root_up(t)
    return total, min(Q(10), mean + max(Q(1, 2), r / (1 + r)))


def sampled(X, w, exponent, p, q, upper):
    # Evaluate the factor of v in I_exponent at v=p/q.
    # The parameters X and w are independent exact fractions.
    a, b = X.numerator, X.denominator
    c, d = w.numerator, w.denominator
    num = SCALE * (b - a) * (d - c)**(exponent - 1) * d * q**(exponent + 1)
    den = (b * q - a * p) * ((d - c) * q + c * p)**exponent
    assert den > 0
    return num // den + int(upper)


@lru_cache(maxsize=16384)
def chord_high(X, w, exponent, n):
    assert X < 1 and w < 1
    cap = root_up(1 - X)
    if exponent == 2:
        cap = min(cap, root_up(1 - w))
    left = sampled(X, w, exponent, 0, n, True)
    total = 0
    for i in range(n):
        right = sampled(X, w, exponent, i + 1, n, True)
        total += (3 * i + 1) * left + (3 * i + 2) * right
        left = right
    return min(cap, Q(total, 6 * n**2 * SCALE))


@lru_cache(maxsize=8192)
def barycenters(n):
    result = []
    for j in range(n):
        lo, hi = Q(j, n), Q(j + 1, n)
        mass = (hi**2 - lo**2) / 2
        mean = (hi**3 - lo**3) / (3 * mass)
        assert lo < mean < hi
        result.append((mass, mean.numerator, mean.denominator))
    return result


@lru_cache(maxsize=16384)
def jensen_low(X, w, n):
    assert w < 1
    if X == 1:
        return ZERO
    return sum(mass * sampled(X, w, 2, p, q, False)
               for mass, p, q in barycenters(n)) / SCALE


@lru_cache(maxsize=8192)
def parameters(l, r):
    mlo, _ = moments(l)
    mhi, elasticity_hi = moments(r)
    fl, fr = weight(l), weight(r)
    if r <= ONE:
        if r <= KNOTS[1]:
            eta = Q(4)
        else:
            assert l >= KNOTS[1]
            eta = l * middle(l)[1] / fl
        # Upper-bound 1/sqrt(r) directly by sqrt(1/r).
        ratio = fr * root_up(1 / r)
        lower_g, upper_g = fl / mhi, ratio / mlo
        G = ratio * (1 - l)
    else:
        assert l >= 1
        eta = 6 * l / fl if r <= KNOTS[3] else ONE
        assert r <= KNOTS[3] or l >= KNOTS[3]
        lower_g = 2 * fl / ((1 + r) * mhi)
        upper_g = (fr if r <= KNOTS[3] else fl) / mlo
        G = -2 * fl * (l - 1) / (1 + l)
    return fl, lower_g, upper_g, G, eta, elasticity_hi


def classify(box, n):
    (X, U), (l, r), (w, W) = box
    fl, lower_g, upper_g, G, eta, elast = parameters(l, r)
    hcap = LIMIT * U * upper_g
    W = min(W, hcap / (1 + hcap))
    if W < w:
        return "empty"
    assert 0 < W < 1
    # Use eta*(I1-I2)+elast*I2. The coefficient of I2 after expansion
    # can be negative, in which case a lower Jensen bound is needed.
    I1 = chord_high(X, W, 1, n)
    I2 = chord_high(X, w, 2, n) if elast >= eta else jensen_low(U, W, n)
    A = eta * I1 + (elast - eta) * I2 - max(1 / (LIMIT * U), lower_g * (1 - W) / W)
    if A <= 1:
        return "direct"
    if G >= 1 or not fl:
        return None
    gap = A - G
    E = fl / (10 * W * U)
    C = gap
    if l >= 1:
        C = min(gap, gap / r**10 + (-G / (W * U)) * (1 - r**-10))
    if C >= 6 * E:
        if A - 1 < (1 - U) * 2 * E:
            return "endpoint"
    elif (A - 1 + (1 - U) * (C + 8 * E))**2 < (1 - U)**2 * 32 * E * (C + 2 * E):
        return "interior"
    return None


def upper(l, r):
    pending = [((ZERO, ONE), (l, r), (ZERO, ONE))]
    covered = ZERO
    counts = Counter()
    while pending:
        box = pending.pop()
        widths = [hi - lo for lo, hi in box]
        axis = widths.index(max(widths))
        result = classify(box, 24)
        if result is None and max(widths) <= Q(1, 8):
            result = classify(box, 80)
        if result:
            counts[result] += 1
            covered += widths[0] * widths[1] * widths[2]
            continue
        assert max(widths) > Q(1, 10**6) and sum(counts.values()) < 300000, box
        lo, hi = box[axis]
        mid = (lo + hi) / 2
        for half in ((lo, mid), (mid, hi)):
            pending.append(box[:axis] + (half,) + box[axis + 1:])
    assert covered == r - l
    print("Upper", l, r, "volume", covered, "counts", sorted(counts.items()), flush=True)
    return sum(counts.values())


if __name__ == "__main__":
    history()
    elasticity()
    lower()
    print("Upper total", sum(upper(l, r) for l, r in zip(KNOTS, KNOTS[1:])))
