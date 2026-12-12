"""Independent rational replay for 1/10 <= a <= 1/8 and 10 <= lambda <= 20.

The lower-sector test retains transport. The upper tests use two
rational bounds for the logarithm. All comparisons use fractions or
directed integer bounds on the grid 10**(-14). This extends the prior
independent replay of the ratio-ten argument and imports neither main
verifier. Run python3 -I -B ratio_twenty_replay.py.
"""

from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt

if not __debug__:
    raise RuntimeError("Run without -O")

ZERO, ONE = Q(0), Q(1)
LIMIT = 20
KNOTS = (ZERO, ONE, Q(5, 4), Q(2))
SCALE = 10**14


def weight(t):
    if t <= 1:
        return 4 * t**2
    if t <= KNOTS[2]:
        return 6 * t - 2
    return Q(22, 5) * t


def setup():
    assert 11**9 < Q(87, 10) ** 10
    assert 10 * (1 + LIMIT) < 2**10
    assert weight(ONE) == 6 * ONE - 2
    assert weight(KNOTS[2]) == Q(22, 5) * KNOTS[2]
    # On 0<t<=1, G_upper = 4 t^(3/2) (1-t) < 1 by its maximum at 3/5.
    assert 16 * Q(3, 5) ** 3 * Q(2, 5) ** 2 < 1
    # Degree at most four. Equality at five rationals certifies the
    # identity behind the tangent for all s. The RHS is nonnegative.
    for i in range(5):
        s = Q(i, 4)
        assert 54 * (1 - s) ** 4 - (6 - 10 * s) * (1 + s) ** 3 == (
            16 * (2 * s - 1) ** 2 * ((s - 1) ** 2 + 2)
        )
    print("Cutoffs, joins, weight maximum and tangent identity passed", flush=True)


@lru_cache(maxsize=8192)
def lower_data(s):
    # s=t^(1/4). m0=s*P(s)/2, G=8s^7/P(s).
    # P(s)>8s^7 on [0,1] by AM-GM for the first eight terms.
    t = s**4
    powers = tuple(t**j for j in range(10))
    mean = sum(j * q for j, q in enumerate(powers)) / sum(powers)
    poly = sum(s ** (2 * j) for j in range(20))
    assert poly == (1 + s * s) * sum(powers)
    return poly, mean


def lower_status(box):
    (X, U), (l, r) = box
    # For any point of this box the history estimate requires
    # X <= .87 t - .05. Only the feasible subinterval is tested.
    U = min(U, (87 * r**4 - 5) / 100)
    if U < X:
        return "history"
    poly, mean = lower_data(l)
    M = l * poly / 2
    G = 8 * r**7 / poly
    if G >= 1:
        return None
    # x/(1-2X/3) decreases with X and X/(1+(20/3)XG) increases.
    transport = (
        4 * min(2, mean) * (1 - U) * X / ((1 - Q(2, 3) * U) * (1 + Q(20, 3) * X * G))
    )
    B = max(ZERO, 1 - transport)
    C = 10 * (1 - G) / (1 + 10 * U * G)
    # H=B*(B+C*X)/(B+C) increases with B and X, decreases with C.
    if 5 * B * (B + C * U) < 2 * M * (B + C):
        return "transport"
    return None


def lower():
    pending = [((ZERO, ONE), (ZERO, ONE))]
    covered = ZERO
    counts = Counter()
    while pending:
        box = pending.pop()
        (a, b), (l, r) = box
        result = lower_status(box)
        if result:
            counts[result] += 1
            covered += (b - a) * (r - l)
            continue
        assert max(b - a, r - l) > Q(1, 10**8) and sum(counts.values()) < 300000, box
        axis = 1 if 3 * (r - l) > b - a else 0
        lo, hi = box[axis]
        mid = (lo + hi) / 2
        for half in ((lo, mid), (mid, hi)):
            pending.append(box[:axis] + (half,) + box[axis + 1 :])
    assert covered == ONE
    print("Lower area", covered, "counts", sorted(counts.items()), flush=True)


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
    num = SCALE * (b - a) * (d - c) ** (exponent - 1) * d * q ** (exponent + 1)
    den = (b * q - a * p) * ((d - c) * q + c * p) ** exponent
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
    return (
        sum(mass * sampled(X, w, 2, p, q, False) for mass, p, q in barycenters(n))
        / SCALE
    )


@lru_cache(maxsize=8192)
def parameters(l, r):
    mlo, _ = moments(l)
    mhi, elasticity_hi = moments(r)
    fl, fr = weight(l), weight(r)
    if r <= ONE:
        eta = Q(2)
        # F(t)/sqrt(t) is increasing, and we upper-bound 1/sqrt(r).
        ratio = fr * root_up(1 / r)
        lower_g, upper_g = fl / mhi, ratio / mlo
        G = ratio * (1 - l)
    else:
        assert l >= 1
        eta = 6 * l / fl if r <= KNOTS[2] else ONE
        assert r <= KNOTS[2] or l >= KNOTS[2]
        lower_g = 2 * fl / ((1 + r) * mhi)
        upper_g = (fr if r <= KNOTS[2] else fl) / mlo
        v = (l - 1) / (l + 1)
        # log(l) >= 2(v + v^3/3) for l >= 1.
        G = -2 * fl * (v + v**3 / 3)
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
    if C <= 0 or E <= 0:
        return None
    # First lower C and E in the original nonnegative terms. Only
    # then replace the quartic term by its tangent, which can be negative.
    # For s>=1, evaluating at 1 is sufficient for both tests.
    for test, slope, offset in (
        ("basic", C, ZERO),
        ("tangent", C - 10 * E / 81, 6 * E / 81),
    ):
        if slope <= 0:
            continue
        if slope >= 6 * E:
            if A - 1 < (1 - U) * (2 * E + offset):
                return test + " endpoint"
        else:
            lhs = A - 1 + (1 - U) * (slope + 8 * E - offset)
            assert lhs > 0
            if lhs**2 < (1 - U) ** 2 * 32 * E * (slope + 2 * E):
                return test + " interior"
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
            pending.append(box[:axis] + (half,) + box[axis + 1 :])
    assert covered == r - l
    print(
        "Upper", l, r, "volume", covered, "counts", sorted(counts.items()), flush=True
    )
    return sum(counts.values())


if __name__ == "__main__":
    setup()
    lower()
    print("Upper total", sum(upper(l, r) for l, r in zip(KNOTS, KNOTS[1:])))
