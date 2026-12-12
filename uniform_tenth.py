"""Verify the two interval comparisons in UNIFORM_TENTH.md.

Run python3 -I -B uniform_tenth.py with assertions enabled.
The lower argument uses fractions and the upper one uses scaled integers.
Both routines bisect closed boxes and require full area or volume.
"""

from math import isqrt
from fractions import Fraction as Q
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

J1, J2, J3 = Q(3, 20), Q(2, 5), Q(1, 2)


def c(t):
    if t <= J1:
        return Q(46, 25)
    if t <= J2:
        return Q(249, 100) - Q(8, 5) * (J2 - t) - 4 * (J2 - t) ** 2
    if t <= J3:
        return Q(53, 20) - Q(8, 5) * (J3 - t)
    return 4 - Q(41, 10) * (1 - t) + Q(14, 5) * (1 - t) ** 2


def slope(l, r):
    # Lower bound for either one-sided derivative of c on the interval.
    if l <= J1:
        return 0
    if r < J2:
        return Q(24, 5) - 8 * r
    if r < J3:
        return Q(8, 5)
    return Q(28, 5) * max(l, J3) - Q(3, 2)


@lru_cache(8192)
def terms(s):
    t = s**4
    M = sum(t**i for i in range(10))
    n = sum(i * t**i for i in range(10)) / M
    return t, c(t), M, n, M * s * (1 + s * s) / 2


def rectangle(box):
    # Closed endpoints of (s, X), where t=s^4. Use independent bounds
    # for n and eta in the two positive terms of the transport estimate.
    l, r, X, U = box
    t, v, m, n, L = terms(l)
    T, V, M, N, _ = terms(r)
    # The second test uses the increasing side of (1-X) X^9 for X<=.78.
    U = min(U, Q(39, 50) * T)
    if X > U or 10**10 * (1 - X) * X**9 > 9**9 * T**10:
        return 1
    g = t * v / M
    G = 2 * V * r**3 / ((1 + l * l) * m)
    if G >= 1:
        return 0
    eta = 1 + t * slope(t, T) / V
    R = Q(1, 20) if T >= Q(1, 21) else T / (1 - T)
    C = (1 - G) / (R + U * G)
    # Here b denotes a lower bound for lambda*X, not the ODE parameter.
    # psi reaches its minimum at one of the two endpoints.
    b = 20 * X

    def psi(z):
        return z / (1 + 3 * b * z / 4) ** 2

    transport = Q(2, 5) * min(n, eta) * (1 - U) / (1 - 2 * U / 3) * b / (
        1 + 2 * b * G / 3
    ) + Q(4, 15) * max(0, eta - N) * (1 - U) / (1 - 3 * U / 4) * b * b * min(
        psi(g), psi(G)
    )
    B = max(0, 1 - transport)
    H = B * U + B * B * (1 - U) / (B + C)
    return 2 if 5 * H < 2 * L else 0


def lower():
    assert 21**9 < (20 * Q(39, 50)) ** 10
    assert Q(92, 25) * Q(1, 4) ** 3 < Q(3, 50)
    assert (Q(256, 255) + Q(3, 50)) / (1 - Q(3, 50)) < 2
    assert 15 * Q(1, 4) ** 3 < 1
    stack = [(Q(1, 4), Q(1), Q(0), Q(1))]
    area = Q(0)
    counts = [0] * 3
    while stack:
        box = stack.pop()
        l, r, X, U = box
        mark = rectangle(box)
        if mark:
            area += (r - l) * (U - X)
            counts[mark] += 1
            continue
        assert max(r - l, U - X) > Q(1, 10**6) and sum(counts) < 200000, box
        if 5 * (r - l) > U - X:
            s = (l + r) / 2
            stack.extend([(l, s, X, U), (s, r, X, U)])
        else:
            v = (X + U) / 2
            stack.extend([(l, r, X, v), (l, r, v, U)])
    assert area == Q(3, 4)
    print(
        "Lower area",
        area,
        "history",
        counts[1],
        "comparison",
        counts[2],
        "total",
        sum(counts),
    )


# Upper sector. All endpoints in the bisection are in units of 1/S.
S = 10 * (1 << 52)


def ceil(n, d):
    assert d > 0
    return -(-n // d)


def root(n):
    r = isqrt(n)
    return r + (r * r < n)


@lru_cache(1024)
def poly(t):
    # M and t M' with common denominator S**9.
    return tuple(sum(i**j * t**i * S ** (9 - i) for i in range(10)) for j in (0, 1))


@lru_cache(65536)
def chord(X, w, n, N):
    # Upper endpoint estimates as in bdolan02/reduced-prion-stability, CURVED Section 4.
    assert X < S and 0 <= w <= S and n in (1, 2) and (w < S or n == 1)
    if n == 1 and w == S:
        return limit_one(X, N)
    cap = root(S * (S - X))
    if n == 2:
        cap = min(cap, root(S * (S - w)))
    base = (S - X) * S**2 * (S - w) ** (n - 1) * N ** (n + 1)
    value = 0
    for i in range(N + 1):
        weight = 1 if i == 0 else 3 * N - 1 if i == N else 6 * i
        den = (S * N - X * i) * ((S - w) * N + w * i) ** n
        value += ceil(base * weight, den)
    return min(cap, ceil(value, 6 * N * N))


KNOT = 5 * S // 4


@lru_cache(8192)
def limit_one(X, N):
    # At w=1, I1 is the integral of x/(1-Xv), bounded by trapezoids.
    return ceil(
        sum(
            (1 if i in (0, N) else 2) * ceil(S * (S - X) * N, S * N - X * i)
            for i in range(N + 1)
        ),
        2 * N,
    )


@lru_cache(16384)
def low_bounds(t, T):
    a, b = Q(t, S), Q(T, S)
    assert J1 <= a < b <= 1
    A, B = c(a), c(b)
    if a >= J3:
        deriv = Q(28, 5) * b - Q(3, 2)
    elif a >= J2:
        assert b <= J3
        deriv = Q(8, 5)
    else:
        assert b <= J2
        deriv = Q(24, 5) - 8 * a
    eta = 1 + b * deriv / A
    return (a * A * S).__floor__(), (b * B * S).__ceil__(), (eta * S).__ceil__()


@lru_cache(65536)
def jensen(U, W, N):
    # Lower bound for I_2 under the measure v dv.
    assert W <= S and U <= S
    if W == S:
        return 0
    val = 0
    for i in range(N):
        p, q = 2 * (3 * i * i + 3 * i + 1), 3 * N * (2 * i + 1)
        val += (
            (2 * i + 1)
            * (S - U)
            * (S - W)
            * S
            * S
            * q**3
            // ((S * q - U * p) * ((S - W) * q + W * p) ** 2)
        )
    return val // (2 * N * N)


def classify(box, N):
    """Return 0 to bisect, or 1 through 4 in the order printed by walk."""
    X, U, t, T, w, W = box
    assert 0 <= X < U <= S and 0 <= w < W <= S and 0 <= t < T <= 32 * S
    m, weighted = poly(T)
    if T <= S:
        fl, fu, eta = low_bounds(t, T)
        gmin = fl * S**9 // m
        # F(t)/t^(1/4) is increasing. Use 2(1-sqrt(t))/t^(1/4).
        s = isqrt(S * isqrt(S * T))
        G = ceil(2 * fu * (S - isqrt(S * t)), s)
    else:
        assert t >= S
        if t >= KNOT:
            eta = S
            fl = 22 * t // 5
        else:
            assert T <= KNOT
            fl = 6 * t - 2 * S
            eta = ceil(6 * t * S, fl)
        gmin = 2 * fl * S**10 // ((S + T) * m)
        G = ceil(
            -2 * fl * (t - S) * (3 * (S + t) ** 2 + (t - S) ** 2), 3 * (S + t) ** 3
        )
    r = root(S * T)
    elastic = min(10 * S, ceil(weighted * S, m) + max(S // 2, ceil(r * S, S + r)))
    # Substitute upper eta, elasticity first. After expansion, the
    # coefficient of I2 can be negative and require a lower bound.
    I2 = chord(X, w, 2, N) if elastic >= eta else jensen(U, W, N // 2)
    A = ceil(eta * chord(X, W, 1, N) + (elastic - eta) * I2, S)
    A -= gmin * (S - W) // W
    if G >= S:
        return 0
    if A <= S:
        return 1
    # Substitute both upper bounds in the drift before computing L.
    L = A - G
    E = fl * S * S // (10 * U * W)
    C0 = L
    if t >= S:
        B0 = -G * S * S // (U * W)
        if B0 < L:
            C0 = B0 + (L - B0) * S**10 // T**10
    if min(C0, E) <= 0:
        return 0
    if C0 >= 6 * E:
        minimum, branch = 2 * E, 2
    else:
        minimum, branch = isqrt(32 * E * (C0 + 2 * E)) - C0 - 8 * E, 3
    if S * (A - S) < (S - U) * minimum:
        return branch
    # C0 and E are already lower bounds in the logarithmic expression.
    # The tangent adds (6 - 10*r)*E/81. Scale both arguments by 81.
    if 81 * C0 <= 10 * E:
        return 0
    Ct = 81 * C0 - 10 * E
    Et = 81 * E
    improved = 2 * Et if Ct >= 6 * Et else isqrt(32 * Et * (Ct + 2 * Et)) - Ct - 8 * Et
    return 4 if 81 * S * (A - S) < (S - U) * (improved + 6 * E) else 0


def walk(a, b):
    stack = [(0, S, a, b, 0, S)]
    hits = [0] * 5
    volume = 0
    while stack:
        box = stack.pop()
        X, U, t, T, w, W = box
        spans = U - X, (T - t) * S // max(S // 2, a), W - w
        size = max(spans)
        code = classify(box, 16)
        if not code and size <= S // 8:
            code = classify(box, 64)
        if code:
            hits[code] += 1
            volume += (U - X) * (T - t) * (W - w)
            continue
        if size * 1000000 < S or sum(hits) > 1200000:
            raise ArithmeticError(("unresolved", box, hits))
        i = 2 * spans.index(size)
        mid = (box[i] + box[i + 1]) // 2
        assert box[i] < mid < box[i + 1]
        stack.append(box[:i] + (mid,) + box[i + 1 :])
        stack.append(box[: i + 1] + (mid,) + box[i + 2 :])
    assert volume == S * S * (b - a)
    print(
        "band",
        Q(a, S),
        Q(b, S),
        "direct, endpoint, interior, tangent",
        *hits[1:],
        "leaves",
        sum(hits),
        flush=True,
    )
    return sum(hits)


def upper():
    # The low and high tails of the upper comparison are analytic.
    assert J1 / (1 - J1) + Q(1, 2) < 1
    assert Q(46, 25) ** 2 * J1 < 1
    assert Q(44, 5) * 32 / 10 > 25 and Q(62, 33) > Q(3, 5)
    assert c(J1) == Q(249, 100) - Q(8, 5) * (J2 - J1) - 4 * (J2 - J1) ** 2
    assert c(J2) == Q(53, 20) - Q(8, 5) * (J3 - J2)
    assert c(J3) == 4 - Q(41, 10) * (1 - J3) + Q(14, 5) * (1 - J3) ** 2
    assert c(Q(1)) == 6 - 2 and 6 * Q(5, 4) - 2 == Q(22, 5) * Q(5, 4)
    edge = [
        3 * S // 20,
        2 * S // 5,
        S // 2,
        S,
        5 * S // 4,
        2 * S,
        4 * S,
        8 * S,
        16 * S,
        32 * S,
    ]
    print("Upper total", sum(walk(a, b) for a, b in zip(edge, edge[1:])))


if __name__ == "__main__":
    lower()
    upper()
