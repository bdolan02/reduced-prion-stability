"""Independent low-side verification using directed integer enclosures.

No source checker imports, no floating arithmetic. Run with Python 3.9+.
"""

from functools import lru_cache
from math import isqrt, factorial
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Assertions required")

S = 15 * (1 << 56)
assert S % (3 * 256) == S % (3 * 20) == 0
# c values in thousandths, ordered by the knots (4+i)/20.
PROFILES = (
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
RANGES = ((0, 6), (6, 16), (16, 40), (40, None), (0, None))


def up(n, d):
    assert d > 0
    return (n + d - 1) // d


def constants():
    for j, profile in enumerate(PROFILES):
        assert len(profile) == 17 and profile[-1] == 4000
        assert 0 < profile[0] <= 2200 and list(profile) == sorted(profile)
        for k, p in enumerate(profile):
            knot = (k + 4) * S // 20
            left = endpoint(j, k - 1, knot)
            assert left[0] == p * S and left[4] >= left[3] >= S
            if k < 16:
                right = endpoint(j, k, knot)
                assert left[:3] == right[:3] and right[4] >= right[3] >= S
            else:
                assert left[1] == left[2] == 4 * S
    assert 22**2 < 5 * 10**2
    assert RANGES[0][0] == 0 and RANGES[3][1] is None
    assert all(RANGES[j][1] == RANGES[j + 1][0] for j in range(3))
    assert RANGES[4] == (0, None)

    # Independent exponential comparisons by positive Taylor sums.
    def exp_bracket(q):
        n = 18
        partial = sum(q**j / factorial(j) for j in range(n))
        return partial, partial + q**n / factorial(n) / (1 - q / (n + 1))

    assert exp_bracket(Q(1))[0] > Q(1000, 368)
    assert exp_bracket(Q(1))[1] < Q(1000, 367)
    # -log(31/50) >= 2(1-t)/(1+t).
    L = Q(38, 81)
    assert Q(121, 10) * L > Q(50, 9)
    assert 11 * L - Q(25, 11) > Q(11, 4)
    assert exp_bracket(Q(5, 2))[0] > 12
    assert 1 - Q(9, 50) - (1 - Q(9, 50) * Q(7, 2)) / 12 > Q(39, 50)
    assert exp_bracket(Q(39, 50))[0] > Q(50, 23)
    assert exp_bracket(Q(11, 4))[0] > Q(125, 8)
    assert Q(23, 50) + (1 - Q(23, 50)) * Q(8, 125) < Q(1, 2)
    assert 107**10 < 2 * 100**10
    assert Q(44, 10) / 64 < Q(7, 100)
    assert 1 + (Q(256, 255) + Q(7, 100)) / (1 - Q(7, 100)) < 3
    assert 33 < 2 * 4**3


@lru_cache(8192)
def poly(t):
    # Exact simultaneous Horner evaluation at t/S, scaled by S^10.
    m, n, power = 1, 10, 1
    for i in range(9, -1, -1):
        power *= S
        m, n = t * m + power, t * n + i * power
    return m, n * S // m, up(n * S, m)


@lru_cache(8192)
def log_data(t):
    # -log(t/S) <= 512 (1/r - r), where r^1024 <= t/S.
    assert 0 < t <= S
    if t == S:
        return 11 * S, 0
    r = t
    for _ in range(10):
        r = isqrt(r * S)
    assert 0 < r < S
    loss = 512 * (S * S - r * r)
    # S times lower bound for M0 and upper bound for -log(t/S).
    return (S**11 - t**11) * r // (S**9 * loss), up(loss, r)


@lru_cache(32768)
def endpoint(j, i, t):
    p = PROFILES[j]
    if i < 0:
        assert S // 256 <= t <= S // 5
        slope, cnum = 0, S * p[0]
    else:
        assert (i + 4) * S <= 20 * t <= (i + 5) * S
        slope = 20 * (p[i + 1] - p[i])
        cnum = p[i] * S + slope * (t - (i + 4) * S // 20)
    return (
        cnum,
        t * cnum // (1000 * S),
        up(t * cnum, 1000 * S),
        S + t * slope * S // cnum,
        S + up(t * slope * S, cnum),
    )


def thirds(i):
    start = (i + 4) * S // 20 if i >= 0 else S // 256
    stop = (i + 5) * S // 20
    assert (stop - start) % 3 == 0
    step = (stop - start) // 3
    return [(start + k * step, start + (k + 1) * step) for k in range(3)]


def refined(t):
    return 50 * t <= 31 * S


def lower_test(j, i, t, T, X, U):
    assert S // 256 <= t < T <= S and 0 <= X < U <= S
    _, f, _, eta1, _ = endpoint(j, i, t)
    _, _, F, eta2, _ = endpoint(j, i, T)
    m, n, _ = poly(t)
    M, _, N = poly(T)
    L = log_data(t)[0]
    if j in (0, 4):
        A = L if j == 0 else m // S**9
        K = up(11 * S, 4) if j == 0 else up(125 * S, 44)
        gain = 107 if refined(T) else 100
        return (
            2
            if (
                A > F
                and ((A - F) * gain) ** 10 * S**11 > (100 * max(0, K - F)) ** 10 * T**11
            )
            else 0
        )
    lo, hi = RANGES[j]
    factor = 2 if refined(T) else 1
    if X >= T or 11 * X >= 10 * S:
        return 1
    # Use the exact minimizer projected onto the parameter interval.
    if (lo + 11) * X >= 10 * S:
        left = factor * (S + lo * X) ** 11
        right = T**11 * (1 + lo) ** 10
    elif hi is not None and (hi + 11) * X <= 10 * S:
        left = factor * (S + hi * X) ** 11
        right = T**11 * (1 + hi) ** 10
    else:
        left = factor * 11**11 * (S - X) * X**10
        right = 10**10 * T**11
    if left > right:
        return 1
    z = up(100 * T, 107) if factor == 2 else T
    if X >= z:
        return 1
    U = min(U, z)
    g0 = f * S**10 // M
    g1 = up(F * S, L)
    if g1 >= S:
        return 0
    assert 0 < g0 <= g1
    q = up(S, lo)
    if z < S:
        q = min(q, up(S * (z - X), S - z))
    b = S * X // q
    C = S * S * (S - g1) // (S * q + U * g1)
    assert C > 0
    eta = min(eta1, eta2)
    K1 = (
        45
        * min(n, eta)
        * (S - U)
        * b
        * S
        // (11 * (3 * S - 2 * U) * (3 * S * S + 2 * b * g1))
    )

    def psi(g):
        return g * (4 * b * S) ** 2 // (4 * S * S + 3 * b * g) ** 2

    K2 = (
        40
        * max(0, eta - N)
        * (S - U)
        * min(psi(g0), psi(g1))
        // (33 * (4 * S - 3 * U) * S)
    )
    B = max(0, S - K1 - K2)
    return 2 if 11 * B * (S * B + C * U) < 4 * L * S * (B + C) else 0


def lower(j):
    counts = [0, 0, 0]
    area = 0
    for i in range(-1, 16):
        stack = [(t, T, 0, S) for t, T in thirds(i)]
        while stack:
            box = stack.pop()
            t, T, X, U = box
            hit = lower_test(j, i, *box)
            if hit:
                counts[hit] += 1
                area += (T - t) * (U - X)
                continue
            assert T - t > S // 10**7 and sum(counts) < 35000, (j, i, box)
            if j in (0, 4) or 3 * (T - t) >= U - X:
                m = (t + T) // 2
                assert t < m < T
                stack.extend(((t, m, X, U), (m, T, X, U)))
            else:
                m = (X + U) // 2
                assert X < m < U
                stack.extend(((t, T, X, m), (t, T, m, U)))
    assert area == S * (S - S // 256)
    print(j, *counts[1:], sum(counts), flush=True)
    return sum(counts)


@lru_cache(8192)
def limit_one(X, N):
    # At w=1 the first integrand extends to x/(1-Xv).
    assert X < S
    value = 0
    for i in range(N + 1):
        factor = 1 if i in (0, N) else 2
        value += up(factor * S * (S - X) * N, S * N - X * i)
    return up(value, 2 * N)


@lru_cache(32768)
def first(X, w, N):
    # Integrate the chords of x/[(1-Xv)(1-w+wv)] against v dv.
    assert 0 <= X < S and 0 <= w <= S
    cap = limit_one(X, N)
    if w == S:
        return cap
    total = 0
    base = S * S * (S - X) * N * N
    for i in range(N + 1):
        wt = 6 * i if 0 < i < N else (1 if i == 0 else 3 * N - 1)
        total += up(wt * base, (S * N - X * i) * ((S - w) * N + w * i))
    return min(cap, up(total, 6 * N * N))


@lru_cache(32768)
def second(a, N, lower):
    # Substitute v/(1-w+wv), then a=S^2 (1-X)(1-w).
    assert 0 <= a <= S * S
    if not a:
        return 0
    k = S * S - a
    total = 0
    if lower:
        # Jensen on each panel against v dv, centered at p/q.
        for i in range(N):
            p, q = 2 * (3 * i * i + 3 * i + 1), 3 * N * (2 * i + 1)
            total += (2 * i + 1) * S * a * q // (S * S * q - k * p)
        return total // (2 * N * N)
    for i in range(N + 1):
        wt = 6 * i if 0 < i < N else (1 if i == 0 else 3 * N - 1)
        total += up(wt * S * a * N, S * S * N - k * i)
    return min(isqrt(a) + 1, up(total, 6 * N * N))


@lru_cache(24576)
def ranges(j, i, t, T):
    _, f, _, _, eta1 = endpoint(j, i, t)
    C, _, F, _, eta2 = endpoint(j, i, T)
    m, _, _ = poly(t)
    M, _, N = poly(T)
    eta = max(eta1, eta2)
    if j == 4:
        return (f, eta, N, f // 11, up(F * S**10, m), up(F * (S - t), S))
    g0 = f * S**10 // M
    g1 = up(F * S, log_data(t)[0])
    # Bound -t log t by its value at an endpoint or a uniform 1/e cap.
    if 1000 * T <= 367 * S:
        maxlog = up(T * log_data(T)[1], S)
    elif 1000 * t >= 368 * S:
        maxlog = up(t * log_data(t)[1], S)
    else:
        maxlog = up(368 * S, 1000)
    G = up(C * maxlog, 1000 * S)
    return (f, eta, N + S // 2, g0, g1, G)


def phi(c, e):
    assert c > 0 and e > 0
    return 2 * e if c >= 6 * e else isqrt(32 * e * (c + 2 * e)) - c - 8 * e


def high_test(j, i, t, T, X, U, w, W, panels):
    assert S // 5 <= t < T <= S and 0 <= X < U <= S and 0 <= w < W <= S
    lo, hi = RANGES[j]
    if X >= T or 11 * X >= 10 * S:
        return 1
    U = min(U, T, up(10 * S, 11))
    f, eta, P, g0, g1, G = ranges(j, i, t, T)
    assert 0 < g0 <= g1
    lo_h = lo * X * g0
    w = max(w, S * lo_h // (S * S + lo_h))
    if hi is not None:
        hi_h = hi * U * g1
        W = min(W, up(S * hi_h, S * S + hi_h))
    if w > W:
        return 1
    assert w < S and W > 0
    # Minimize over the ray above the lower bound on lambda X.
    u = max(lo * X, S * S * w // ((S - w) * g1))
    if 11 * X + u < 10 * S:
        u = 10 * S - 11 * X
    if X**10 * (S + u) ** 11 > T**11 * (X + u) ** 10:
        return 1
    if G >= S:
        return 0
    cost = g0 * (S - W) // W
    if hi is not None:
        cost = max(cost, S * S // (hi * U))
    q = first(X, W, panels)
    if eta > P:
        r = second((S - U) * (S - W), panels, True)
    else:
        r = min(q, second((S - X) * (S - w), panels, False))
    A = up(eta * q + (P - eta) * r, S) - cost
    if A <= S:
        return 2
    c, e = A - G, f * S * S // (11 * W * U)
    loss = S * (A - S)
    if loss < (S - U) * phi(c, e):
        return 3
    slope = 81 * c - 10 * e
    if slope > 0 and 81 * loss < (S - U) * (phi(slope, 81 * e) + 6 * e):
        return 4
    return 0


def upper(j):
    counts = [0] * 5
    volume = 0
    for i in range(16):
        stack = [(t, T, 0, S, 0, S) for t, T in thirds(i)]
        while stack:
            box = stack.pop()
            t, T, X, U, w, W = box
            spans = (3 * (T - t), U - X, W - w)
            size = max(spans)
            hit = high_test(j, i, *box, 20)
            if not hit and 16 * size < S:
                hit = high_test(j, i, *box, 80)
            if not hit and 512 * size < S:
                hit = high_test(j, i, *box, 320)
            if hit:
                counts[hit] += 1
                volume += (U - X) * (T - t) * (W - w)
                continue
            assert size > S // 10**6 and sum(counts) < 180000, (j, i, box, counts)
            idx = 2 * spans.index(size)
            mid = (box[idx] + box[idx + 1]) // 2
            assert box[idx] < mid < box[idx + 1]
            stack.append(box[:idx] + (mid,) + box[idx + 1 :])
            stack.append(box[: idx + 1] + (mid,) + box[idx + 2 :])
    assert 5 * volume == 4 * S**3
    print(j, *counts[1:], sum(counts), flush=True)
    return sum(counts)


if __name__ == "__main__":
    constants()
    print("lower profile, excluded, proved, total")
    print("lower total", sum(lower(j) for j in range(5)))
    print("upper profile, excluded, direct, phi, psi, total")
    print("upper total", sum(upper(j) for j in range(5)))
