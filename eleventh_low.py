"""Exact comparisons on x < 1 and y <= 1 in the one-eleventh proof.
The separate two-variable check for all t>=3 follows the low-side checks.

Run python3 -I -B eleventh_low.py with assertions enabled. The logarithmic
integral enclosures follow the upper replay in the one-tenth theorem.
All endpoints are scaled integers or exact fractions.
"""

from functools import lru_cache
from fractions import Fraction as Q
from math import isqrt


if not __debug__:
    raise RuntimeError("Assertions required")

S = 10**14
LOG = 10**33
# c in thousandths at 1/5,1/4,...,1. Continue constantly below 1/5.
PIECES = (
    (
        400,
        400,
        400,
        400,
        400,
        400,
        720,
        1140,
        1560,
        1960,
        2330,
        2670,
        3000,
        3300,
        3575,
        3812,
        4000,
    ),
    (
        650,
        650,
        700,
        990,
        1290,
        1610,
        1910,
        2190,
        2460,
        2703,
        2930,
        3142,
        3340,
        3530,
        3705,
        3865,
        4000,
    ),
    (
        1000,
        1250,
        1490,
        1750,
        1990,
        2200,
        2390,
        2570,
        2740,
        2900,
        3060,
        3215,
        3370,
        3530,
        3690,
        3850,
        4000,
    ),
    (
        2160,
        2320,
        2460,
        2540,
        2600,
        2656,
        2716,
        2784,
        2866,
        2963,
        3073,
        3194,
        3330,
        3482,
        3650,
        3825,
        4000,
    ),
    (
        1740,
        1850,
        1980,
        2110,
        2245,
        2380,
        2512,
        2645,
        2777,
        2910,
        3042,
        3176,
        3320,
        3475,
        3640,
        3815,
        4000,
    ),
)
BANDS = ((0, 6), (6, 16), (16, 40), (40, None), (0, None))


def ceil(a, b):
    assert b > 0
    return -((-a) // b)


def atanh_bounds(a, b):
    # For 0 <= v=a/b <= 1/3, bound 2 atanh(v) on the LOG grid.
    assert 0 <= 3 * a <= b
    p, q = a, b
    lower = 0
    terms = 40
    for j in range(terms):
        lower += 2 * LOG * p // ((2 * j + 1) * q)
        p *= a * a
        q *= b * b
    # The next term times the geometric tail is an upper bound.
    tail = ceil(2 * LOG * p * b * b, (2 * terms + 1) * q * (b * b - a * a))
    return lower, lower + terms + tail


LOG_TWO = atanh_bounds(1, 3)


@lru_cache(16384)
def minus_log(n):
    # Return a pair enclosing -log(n/S) on the LOG grid.
    assert 0 < n <= S
    if n == S:
        return 0, 0
    m, k = n, 0
    while 2 * m < S:
        m *= 2
        k += 1
    lo, hi = atanh_bounds(S - m, S + m)
    return lo + k * LOG_TWO[0], hi + k * LOG_TWO[1]


@lru_cache(32768)
def i1_upper(X, w):
    # x=1-X, u=1-w, k=1-xu and L(v)=-log(v)/(1-v).
    # I1=x/k [L(x)-uL(u)]. Use L(1)=1 and 0 L(0)=0.
    x, u = S - X, S - w
    assert 0 < x <= S and 0 <= u <= S
    k = S * S - x * u
    if k == 0:
        return S // 2
    first = ceil(S * minus_log(x)[1], X) if X else LOG
    second = (u * minus_log(u)[0] // w if u else 0) if w else LOG
    return min(S, ceil(S * S * x * (first - second), k * LOG))


@lru_cache(32768)
def i2_bound(X, w, up):
    # I2=xu/k [L(xu)-1]. Both endpoint limits are included.
    x, u = S - X, S - w
    assert 0 <= x <= S and 0 <= u <= S
    if x * u == 0:
        return 0
    k = S * S - x * u
    if k == 0:
        return S // 2
    logsum = minus_log(x)[up] + minus_log(u)[up]
    num = S * x * u * (logsum * S * S - k * LOG)
    den = k * k * LOG
    return min(S, ceil(num, den)) if up else max(0, num // den)


@lru_cache(65536)
def endpoint(t, j, i):
    # Use exact c with denominator 1000*S. n, M scaled separately.
    p = PIECES[j]
    assert (i + 4) * S // 20 <= t <= (i + 5) * S // 20
    dc = p[i + 1] - p[i]
    c = p[i] * S + dc * (20 * t - (i + 4) * S)
    eta = S + ceil(20 * t * dc * S, c)
    F = t * c // (1000 * S)
    powers = [t**k * S ** (10 - k) for k in range(11)]
    m = sum(powers)
    n = ceil(S * sum(i * a for i, a in enumerate(powers)), m)
    minus = minus_log(t)[1]
    # bound S*(-log t)/(1-t^11) with removable limit.
    ratio = ceil(S**12 * minus, (S**11 - t**11) * LOG) if t < S else ceil(S, 11)
    return c, eta, F, m, n, minus, ratio


@lru_cache(32768)
def enclosure(l, r, j, i):
    _, a, F, m_left, _, _, q = endpoint(l, j, i)
    c, b, f, m, N, logr, _ = endpoint(r, j, i)
    eta = max(a, b)
    if j == 4:
        G = ceil((f + 1) * (S - l), S)
        g = F // 11
        gu = ceil((f + 1) * S**10, m_left)
        P = N
    else:
        # Concave t*(-log t), tangent at r.
        G = ceil(c * (r * logr + max(0, LOG - logr) * (r - l)), 1000 * S * LOG)
        g = F * S**10 // m
        gu = ceil((f + 1) * q, S)
        P = N + S // 2
    return eta, P, g, gu, G, F


def classify(X, U, t, T, w, W, j, i):
    lo, hi = BANDS[j]
    eta, P, g, gu, G, F = enclosure(t, T, j, i)
    # Interval for h from lambda and g, and history support.
    if hi is not None:
        W = min(W, ceil(S * hi * U * gu, S * S + hi * U * gu))
    w = max(w, S * lo * X * g // (S * S + lo * X * g))
    if w > W:
        return 1
    assert 0 <= w <= W <= S and W > 0 and w < S
    # The history inequality implies X < t. In b=lambda X the
    # remaining necessary condition is increasing for b+11X >= 10.
    if X >= T:
        return 1
    U = min(U, T)
    if w > 0:
        b = S * S * w // ((S - w) * gu)
        if b + 11 * X >= 10 * S and X**10 * (S + b) ** 11 > T**11 * (X + b) ** 10:
            return 1
    if G >= S:
        return 0
    # First increase eta and P in the positive decomposition.
    # The new coefficient of I2 can have either sign.
    I1 = i1_upper(X, W)
    I2 = i2_bound(X, w, True) if P >= eta else i2_bound(U, W, False)
    sub = g * (S - W) // W
    if hi:
        sub = max(sub, S * S // (hi * U))
    A = ceil(eta * I1 + (P - eta) * I2, S) - sub
    if A <= S:
        return 2
    C = A - G
    E = F * S * S // (11 * W * U)
    assert C > 0 and E > 0
    # Basic and tangent tests after substituting upper A and G.
    for code, slope, e, offset, scale in (
        (3, C, E, 0, 1),
        (4, 81 * C - 10 * E, 81 * E, 6 * E, 81),
    ):
        if slope <= 0:
            continue
        lhs = scale * S * (A - S)
        if slope >= 6 * e:
            if lhs < (S - U) * (2 * e + offset):
                return code
        elif (lhs + (S - U) * (slope + 8 * e - offset)) ** 2 < 32 * (S - U) ** 2 * e * (
            slope + 2 * e
        ):
            return code
    return 0


def upper(j):
    p = PIECES[j]
    assert len(p) == 17 and p[-1] == 4000 and min(p) > 0 and sorted(p) == list(p)
    assert p[0] <= 2200 and 2200**2 < 5 * 1000**2
    count = [0] * 5
    volume = 0
    for i in reversed(range(16)):
        stack = [(0, S, (4 + i) * S // 20, (5 + i) * S // 20, 0, S)]
        while stack:
            box = stack.pop()
            X, U, t, T, w, W = box
            hit = classify(*box, j, i)
            if hit:
                count[hit] += 1
                volume += (U - X) * (T - t) * (W - w)
                continue
            spans = [U - X, 2 * (T - t), W - w]
            idx = 2 * spans.index(max(spans))
            if max(spans) < S // 10**6 or sum(count) > 400000:
                raise ArithmeticError((j, i, box, count))
            mid = (box[idx] + box[idx + 1]) // 2
            assert box[idx] < mid < box[idx + 1]
            stack.append(box[:idx] + (mid,) + box[idx + 1 :])
            stack.append(box[: idx + 1] + (mid,) + box[idx + 2 :])
    assert volume == 4 * S**3 // 5
    print(j, *count[1:], sum(count), flush=True)
    return sum(count)


START = S // 256


def constants():
    from math import factorial

    def exp_lb(x):
        return sum(x**k / factorial(k) for k in range(20))

    assert Q(107, 100) ** 10 < 2
    assert Q(121, 10) * Q(minus_log(31 * S // 50)[0], LOG) > Q(50, 9)
    assert 11 * Q(minus_log(31 * S // 50)[0], LOG) - Q(25, 11) > Q(11, 4)
    assert exp_lb(Q(5, 2)) > 12
    assert 1 - Q(9, 50) - (1 - Q(9, 50) * (1 + Q(5, 2))) / 12 > Q(78, 100)
    assert exp_lb(Q(78, 100)) > Q(100, 46)
    assert exp_lb(Q(11, 4)) > Q(1000, 64)
    assert Q(46, 100) + Q(54, 100) * Q(64, 1000) < Q(1, 2)
    assert max(p[0] for p in PIECES) <= 2200
    assert 2 * Q(22, 10) / 64 < Q(7, 100)
    assert 1 + (Q(256, 255) + Q(7, 100)) / (1 - Q(7, 100)) < 3
    assert 33 * Q(1, 4) ** 3 < 2


@lru_cache(16384)
def data(v, j, i):
    t = Q(v, S)
    p = PIECES[j]
    if i < 0:
        c = Q(p[0], 1000)
        slope = Q(0)
    else:
        assert i + 4 <= 20 * t <= i + 5
        slope = Q(p[i + 1] - p[i], 50)
        c = Q(p[i], 1000) + slope * (t - Q(i + 4, 20))
    F = t * c
    eta = 1 + t * slope / c
    powers = [t**k for k in range(11)]
    M = sum(powers)
    n = sum(k * r for k, r in enumerate(powers)) / M
    L = (1 - t**11) * LOG / minus_log(v)[1] if v < S else Q(11)
    return F, eta, M, n, L


def check(j, i, l, u, left, right):
    assert START <= l < u <= S and 0 <= left < right <= S
    T, X, U = map(lambda v: Q(v, S), (u, left, right))
    f, e, m, n, L = data(l, j, i)
    F, E, M, N, _ = data(u, j, i)
    # The scalar criterion for two profiles needs no X subdivision.
    if j in (0, 4):
        K = Q(11, 4) if j == 0 else Q(125, 44)
        A = L if j == 0 else m
        gain = Q(107, 100) if 50 * u <= 31 * S else Q(1)
        return (
            2 if A > F and ((A - F) * gain) ** 10 > max(0, K - F) ** 10 * T**11 else 0
        )
    # At fixed X, (1+lambda X)^11/(1+lambda)^10 has its minimum
    # at the stationary point or at the closest band endpoint.
    lo, hi = BANDS[j]
    factor = 2 if 50 * u <= 31 * S else 1
    if X >= T or 11 * X >= 10 or factor * 11**11 * (1 - X) * X**10 > 10**10 * T**11:
        return 1
    if (
        hi
        and X * (hi + 11) <= 10
        and factor * (1 + hi * X) ** 11 > T**11 * (1 + hi) ** 10
    ):
        return 1
    if X * (lo + 11) >= 10 and factor * (1 + lo * X) ** 11 > T**11 * (1 + lo) ** 10:
        return 1
    z = T * (Q(100, 107) if factor == 2 else 1)
    if X >= z:
        return 1
    U = min(U, z)
    gl, gu = f / M, F / L
    if gu >= 1:
        return 0
    assert 0 < gl <= gu
    # Both transport coefficients below use the minimum eta on the piece.
    eta = min(e, E)
    # q bounds 1/lambda via k/N <= z.
    q = Q(1, lo) if z == 1 else min(Q(1, lo), (z - X) / (1 - z))
    b = X / q
    C = (1 - gu) / (q + U * gu)

    # In g the function below has its minimum at an endpoint.
    def psi(g):
        return g * (b / (1 + 3 * b * g / 4)) ** 2

    k1 = Q(5, 11) * min(n, eta) * (1 - U) / (1 - 2 * U / 3) * b / (1 + 2 * b * gu / 3)
    k2 = Q(10, 33) * max(0, eta - N) * (1 - U) / (1 - 3 * U / 4) * min(psi(gl), psi(gu))
    B = max(0, 1 - k1 - k2)
    assert C > 0
    return 2 if 11 * B * (B + C * U) < 4 * L * (B + C) else 0


def lower(j):
    counts = [0] * 3
    area = 0
    for i in range(-1, 16):
        l = START if i < 0 else (i + 4) * S // 20
        u = (i + 5) * S // 20
        stack = [(l, u, 0, S)]
        while stack:
            l, u, X, U = stack.pop()
            hit = check(j, i, l, u, X, U)
            if hit:
                counts[hit] += 1
                area += (u - l) * (U - X)
                continue
            dt, dx = u - l, U - X
            if dt < 10000 or sum(counts) > 20000:
                raise ArithmeticError((j, i, (l, u, X, U), counts))
            if j in (0, 4) or 4 * dt > dx:
                m = (l + u) // 2
                stack.extend(((l, m, X, U), (m, u, X, U)))
            else:
                m = (X + U) // 2
                stack.extend(((l, u, X, m), (l, u, m, U)))
    assert area == S * (S - START)
    print(j, *counts[1:], sum(counts), flush=True)
    return sum(counts)


def tail():
    # Use F>=12, log(t)>=1, and 11 ell<=11 to remove t and gamma.

    n = 0
    area = 0
    stack = [(0, S, 0, S)]
    while stack:
        X, U, w, W = stack.pop()
        A = i1_upper(X, W) + 10 * i2_bound(X, w, True)
        L = A + 12 * S
        E = 12 * S**3 // (11 * W * U)
        if A <= S or 4 * (S - U) * L * E > S * (A - S) * (4 * E + L):
            n += 1
            area += (U - X) * (W - w)
            continue
        if n > 200000 or max(U - X, W - w) < S // 100000:
            raise ValueError((X, U, w, W))
        if U - X > W - w:
            m = (X + U) // 2
            assert X < m < U
            stack.extend([(X, m, w, W), (m, U, w, W)])
        else:
            m = (w + W) // 2
            assert w < m < W
            stack.extend([(X, U, w, m), (X, U, m, W)])
    assert area == S * S
    print("Tail t>=3 total", n)


if __name__ == "__main__":
    assert S % 256 == 0 and S % 50 == 0 and len(PIECES) == len(BANDS) == 5
    constants()
    print("Lower profile history strict total")
    print("Lower total", sum(lower(j) for j in range(5)))
    print("Upper profile excluded direct phi psi total")
    print("Upper total", sum(upper(j) for j in range(5)))

    tail()
