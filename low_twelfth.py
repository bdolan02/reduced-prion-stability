"""Exact comparisons on x < 1 and y <= 1 in the one-twelfth proof.

Run python3 -I -B low_twelfth.py with assertions enabled. The logarithmic
integral enclosures follow the upper replay in the one-tenth theorem.
All endpoints are scaled integers or exact fractions.
"""

from functools import lru_cache
from fractions import Fraction as Q


if not __debug__:
    raise RuntimeError("Assertions required")

S = 10**14
LOG = 10**33
# ENDS gives 1000*c(1). GAMMA lists 600*gamma at each boundary.
ENDS = (4000, 4400, 4850, 5100, 5250, 5250)
GAMMA = (0, 15, 27, 39, 51, 75, 600)
# fmt: off
# For 0 < gamma <= 1/40 these rows give 1000*c(t).
SMALL=(
    (125, 125, 125, 125, 125, 190, 350, 585, 1000, 1510, 2020, 2510, 2965, 3365, 3690, 3910, 4000),
    (125, 125, 245, 445, 725, 1020, 1370, 1745, 2120, 2485, 2825, 3140, 3425, 3670, 3860, 3975, 4000),
    (530, 615, 850, 1150, 1450, 1765, 2085, 2375, 2645, 2890, 3120, 3335, 3535, 3715, 3865, 3975, 4000),
    (870, 1120, 1400, 1700, 1990, 2250, 2470, 2665, 2845, 3017, 3186, 3355, 3521, 3682, 3832, 3944, 4000),
    (1650, 1850, 2050, 2245, 2425, 2570, 2700, 2820, 2938, 3060, 3186, 3320, 3461, 3612, 3762, 3895, 4000),
    (2100, 2315, 2465, 2560, 2630, 2692, 2755, 2825, 2905, 2998, 3105, 3226, 3360, 3510, 3670, 3833, 4000),
)
SMALL_RATIOS=((0, 4), (4, 8), (8, 15), (15, 30), (30, 80), (80, None))
# For all other bands these rows give 10000*c(t)/c(1).
COEFF=(
    (1000, 1000, 1100, 1250, 1470, 1720, 2020, 2430, 3150, 4030, 5030, 6130, 7162, 8121, 8954, 9604, 10000),
    (1300, 1800, 2400, 3030, 3760, 4550, 5340, 5980, 6560, 7090, 7580, 8050, 8513, 8968, 9396, 9766, 10000),
    (2400, 3190, 4070, 4820, 5450, 5970, 6393, 6782, 7131, 7468, 7806, 8153, 8520, 8911, 9324, 9698, 10000),
    (3890, 4300, 4640, 4970, 5260, 5550, 5790, 6010, 6200, 6380, 6536, 6683, 6812, 6930, 7042, 7153, 7264, 7378, 7497, 7624, 7759, 7902, 8053, 8214, 8385, 8565, 8756, 8956, 9162, 9370, 9581, 9790, 10000),
    (4812, 5174, 5499, 5787, 6034, 6244, 6420, 6564, 6683, 6782, 6860, 6925, 6985, 7046, 7108, 7179, 7259, 7350, 7451, 7563, 7684, 7816, 7958, 8112, 8278, 8455, 8645, 8848, 9062, 9284, 9514, 9752, 10000),
)
RATIOS=((0,5),(5,20),(20,50),(50,150),(150,None))
# fmt: on
SETUP = tuple((0, j) for j in range(len(SMALL))) + tuple(
    (i, j) for i in range(1, len(ENDS)) for j in range(len(RATIOS))
)
BANDS = tuple((RATIOS if i else SMALL_RATIOS)[j] for i, j in SETUP)
PIECES = tuple(
    tuple(ENDS[i] * k for k in COEFF[j]) if i else tuple(k * 10000 for k in SMALL[j])
    for i, j in SETUP
)
DENOM = 10**7


def density(j):
    return 20 if len(PIECES[j]) == 17 else 40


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


@lru_cache(32768)
def curve(t, k):
    # q=k/50=12*gamma. Return scaled brackets for W=(1-t^q)/(q(1-t^12))
    # and P_q=q*t^q/(1-t^q)-12*t^12/(1-t^12), then upper W*(1-t^12).
    assert 0 < t <= S and 0 <= k <= 600
    if k == 600:
        return S // 12, ceil(S, 12), 0, 0, ceil(S**12 - t**12, 12 * S**11)
    if t == S:
        return S // 12, ceil(S, 12), (600 - k) * S // 100, (600 - k) * S // 100, 0
    if k == 0:
        lower, upper = minus_log(t)
        den = S**12 - t**12
        return (
            lower * S**13 // (LOG * den),
            ceil(upper * S**13, LOG * den),
            max(0, LOG * S // upper - ceil(12 * S * t**12, den)),
            ceil(LOG * S, lower) - 12 * S * t**12 // den,
            ceil(S * upper, LOG),
        )
    R = S**3
    # Bound (t/S)^(k/50) on the S^3 grid by raising to power 50.
    assert k <= 150
    target = t**k * S ** (150 - k)
    left, right = 0, R
    while right - left > 1:
        m = (left + right) // 2
        if m**50 <= target:
            left = m
        else:
            right = m
    assert left**50 <= target < right**50 < R**50
    y = t**12
    den = S**12 - y
    Wl = (R - right) * 50 * S**13 // (R * k * den)
    Wu = ceil((R - left) * 50 * S**13, R * k * den)
    Pl = k * left * S // (50 * (R - left)) - ceil(12 * y * S, den)
    Pu = ceil(k * right * S, 50 * (R - right)) - 12 * y * S // den
    assert 0 < Wl <= Wu and Pu >= max(0, Pl)
    return Wl, Wu, max(0, Pl), Pu, ceil((R - left) * 50 * S, R * k)


@lru_cache(65536)
def endpoint(t, j, i):
    p = PIECES[j]
    v = density(j)
    a = i + v // 5
    assert a * S // v <= t <= (a + 1) * S // v
    dc = p[i + 1] - p[i]
    c = p[i] * S + dc * (v * t - a * S)
    eta = S + ceil(v * t * dc * S, c)
    return eta, t * c // (DENOM * S)


@lru_cache(32768)
def enclosure(l, r, j, i):
    a, F = endpoint(l, j, i)
    b, f = endpoint(r, j, i)
    k = SETUP[j][0]
    _, high, _, _, gg = curve(l, GAMMA[k])
    low = curve(r, GAMMA[k + 1])[0]
    P = curve(r, GAMMA[k])[3]
    return max(a, b), P, F * low // S, ceil((f + 1) * high, S), ceil((f + 1) * gg, S), F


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
    # remaining necessary condition is increasing for b+12X >= 11.
    if X >= T:
        return 1
    U = min(U, T)
    if w > 0:
        b = S * S * w // ((S - w) * gu)
        if b + 12 * X >= 11 * S and X**11 * (S + b) ** 12 > T**12 * (X + b) ** 11:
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
    E = F * S * S // (12 * W * U)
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
    assert (
        len(p) in (17, 33)
        and p[-1] == ENDS[SETUP[j][0]] * 10000
        and min(p) > 0
        and sorted(p) == list(p)
    )
    assert p[0] <= 27700000 and 2770**2 * 16 < 125 * 1000**2
    count = [0] * 5
    volume = 0
    v = density(j)
    for i in reversed(range(len(p) - 1)):
        a = i + v // 5
        stack = [(0, S, a * S // v, (a + 1) * S // v, 0, S)]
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

    assert Q(106, 100) ** 11 < 2
    assert Q(144, 11) * Q(minus_log(13 * S // 20)[0], LOG) > Q(50, 9)
    assert 12 * Q(minus_log(13 * S // 20)[0], LOG) - Q(55, 24) > Q(11, 4)
    assert exp_lb(Q(5, 2)) > 12
    assert 1 - Q(9, 50) - (1 - Q(9, 50) * (1 + Q(5, 2))) / 12 > Q(78, 100)
    assert exp_lb(Q(78, 100)) > Q(100, 46)
    assert exp_lb(Q(11, 4)) > Q(1000, 64)
    assert Q(46, 100) + Q(54, 100) * Q(64, 1000) < Q(1, 2)
    assert max(p[0] for p in PIECES) <= 27700000
    assert 2 * Q(277, 100) / 64 < Q(9, 100)
    assert 1 + (Q(256, 255) + Q(9, 100)) / (1 - Q(9, 100)) < 3
    assert 36 * Q(1, 4) ** 3 < 2


@lru_cache(16384)
def data(endpoint_t, j, i):
    t = Q(endpoint_t, S)
    p = PIECES[j]
    if i < 0:
        c = Q(p[0], DENOM)
        slope = Q(0)
    else:
        v = density(j)
        a = i + v // 5
        assert a <= v * t <= a + 1
        slope = Q((p[i + 1] - p[i]) * v, DENOM)
        c = Q(p[i], DENOM) + slope * (t - Q(a, v))
    return t * c, 1 + t * slope / c


def scalar(j):
    return BANDS[j][0] == 0


def check(j, i, l, u, left, right):
    assert START <= l < u <= S and 0 <= left < right <= S
    T, X, U = map(lambda v: Q(v, S), (u, left, right))
    f, e = data(l, j, i)
    F, E = data(u, j, i)
    lo, hi = BANDS[j]
    gi = SETUP[j][0]
    k, K = GAMMA[gi : gi + 2]
    factor = 2 if 20 * u <= 13 * S else 1
    gain = Q(106, 100) if factor == 2 else Q(1)
    A = Q(S, curve(l, k)[1])
    # A/cost is a lower bound for the coefficient in the square test.
    cost = 3 * (1 + Q(k, 300) ** 2)
    if scalar(j):
        if A <= F:
            return 0
        rhs = max(0, cost - F) * T
        return 2 if ((A - F) * gain) ** 11 > rhs**11 * T else 0
    n = Q(curve(l, K)[2], S)
    N = Q(curve(u, K)[3], S)
    gl = f * Q(curve(u, K)[0], S)
    gu = F / A
    # At fixed X, (1+lambda X)^12/(1+lambda)^11 has its minimum
    # at the stationary point or at the closest band endpoint.
    if X >= T or 12 * X >= 11 or factor * 12**12 * (1 - X) * X**11 > 11**11 * T**12:
        return 1
    if (
        hi
        and X * (hi + 12) <= 11
        and factor * (1 + hi * X) ** 12 > T**12 * (1 + hi) ** 11
    ):
        return 1
    if X * (lo + 12) >= 11 and factor * (1 + lo * X) ** 12 > T**12 * (1 + lo) ** 11:
        return 1
    z = T / gain
    if X >= z:
        return 1
    U = min(U, z)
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

    k1 = Q(11, 24) * min(n, eta) * (1 - U) / (1 - 2 * U / 3) * b / (1 + 2 * b * gu / 3)
    k2 = Q(11, 36) * max(0, eta - N) * (1 - U) / (1 - 3 * U / 4) * min(psi(gl), psi(gu))
    B = max(0, 1 - k1 - k2)
    assert C > 0
    return 2 if cost * B * (B + C * U) < A * (B + C) else 0


def lower(j):
    counts = [0] * 3
    area = 0
    v = density(j)
    for i in range(-1, len(PIECES[j]) - 1):
        a = i + v // 5
        l = START if i < 0 else a * S // v
        u = (a + 1) * S // v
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
            if scalar(j) or 4 * dt > dx:
                m = (l + u) // 2
                stack.extend(((l, m, X, U), (m, u, X, U)))
            else:
                m = (X + U) // 2
                stack.extend(((l, u, X, m), (l, u, m, U)))
    assert area == S * (S - START)
    print(j, *counts[1:], sum(counts), flush=True)
    return sum(counts)


if __name__ == "__main__":
    assert S % 256 == 0 and S % 100 == 0 and S % 40 == 0
    assert len(PIECES) == len(BANDS) == 31 and len(COEFF) == len(RATIOS) == 5
    assert len(GAMMA) == len(ENDS) + 1 == 7 and sorted(GAMMA) == list(GAMMA)
    assert len(SMALL) == len(SMALL_RATIOS) == 6
    assert GAMMA[0] == 0 and GAMMA[-1] == 600
    for ratios in (RATIOS, SMALL_RATIOS):
        assert ratios[0][0] == 0 and ratios[-1][1] is None
        assert all(a[1] == b[0] for a, b in zip(ratios, ratios[1:]))
    constants()
    print("Lower profile history strict total")
    print("Lower total", sum(lower(j) for j in range(len(BANDS))))
    print("Upper profile excluded direct phi psi total")
    print("Upper total", sum(upper(j) for j in range(len(BANDS))))
