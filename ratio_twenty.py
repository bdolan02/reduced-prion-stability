"""Verify the two interval comparisons in RATIO_TWENTY.md.

Run python3 -I -B ratio_twenty.py. The lower comparison uses exact
fractions. The upper comparison uses outward rounding on an integer
grid, with one unit of length represented by S. All boxes are closed.
"""

from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
S = 10 * (1 << 52)
LIMIT = 20


@lru_cache(4096)
def terms(s):
    t = s**4
    m = sum(t**i for i in range(10))
    N = sum(i * t**i for i in range(10)) / m
    return t, m, N, m * s * (1 + s * s) / 2


def lower():
    # A rectangle consists of the endpoints of s=t^(1/4) and X=1-x.
    lam, limit = 10, LIMIT
    assert (1 + lam) ** 9 < (Q(87, 100) * lam) ** 10
    stack = [(Q(0), Q(1), Q(0), Q(1))]
    count = outside = 0
    volume = Q(0)
    while stack:
        l, r, X, U = box = stack.pop()
        _, m, N, m0 = terms(l)
        cap = Q(87, 100) * r**4 - Q(1, limit)
        G = 8 * r**7 / ((1 + l * l) * m)
        if G < 1:
            if X > cap:
                outside += 1
                volume += (r - l) * (U - X)
                continue
            # On the feasible part use an upper B and a lower C.
            # The factors in the transport estimate use opposite endpoints.
            u = min(U, cap)
            C = lam * (1 - G) / (1 + lam * u * G)
            B = max(
                Q(0),
                1
                - Q(2, 5)
                * min(2, N)
                * (1 - u)
                / (1 - 2 * u / 3)
                * lam
                * X
                / (1 + 2 * lam * X * G / 3),
            )
            H = B * u + B * B * (1 - u) / (B + C)
            if 5 * H < 2 * m0:
                count += 1
                volume += (r - l) * (U - X)
                continue
        assert max(r - l, U - X) > Q(1, 10**5) and count + outside < 50000, box
        if 2 * (r - l) > U - X:
            v = (l + r) / 2
            stack.extend([(l, v, X, U), (v, r, X, U)])
        else:
            v = (X + U) / 2
            stack.extend([(l, r, X, v), (l, r, v, U)])
    assert volume == 1
    print(
        "Lower, H bound",
        count,
        "outside",
        outside,
        "total",
        count + outside,
        "volume",
        volume,
    )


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
    assert X < S and 0 <= w < S and n in (1, 2)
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


def weight(t):
    if t <= S:
        return 4 * t * t // S, ceil(4 * t * t, S)
    if t <= KNOT:
        return 6 * t - 2 * S, 6 * t - 2 * S
    return 22 * t // 5, ceil(22 * t, 5)


@lru_cache(65536)
def jensen(U, W, N):
    # Lower bound for I_2 under the measure v dv.
    assert W < S and U <= S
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
    """Return 0 to bisect, or 1 through 5 in the order printed by walk."""
    X, U, t, T, w, W = box
    assert 0 <= X < U <= S and 0 <= w < W <= S and 0 <= t < T <= 2 * S
    ml = poly(t)[0]
    m, weighted = poly(T)
    fl, fu = weight(t)[0], weight(T)[1]
    if T <= S:
        eta = 2 * S
        gmin = fl * S**9 // m
        # F(t)/sqrt(t) is increasing. Equivalent bound using F(T).
        top = ceil(fu * S, max(1, isqrt(S * T)))
        gmax = ceil(top * S**9, ml)
        G = ceil(top * (S - t), S)
    else:
        assert t >= S
        if t >= KNOT:
            eta = S
            gmax = ceil(22 * t * S**9, 5 * ml)
        else:
            assert T <= KNOT
            eta = ceil(6 * t * S, 6 * t - 2 * S)
            gmax = ceil(fu * S**9, ml)
        gmin = 2 * fl * S**10 // ((S + T) * m)
        G = ceil(
            -2 * fl * (t - S) * (3 * (S + t) ** 2 + (t - S) ** 2), 3 * (S + t) ** 3
        )
    # Clip w from above using lambda <= LIMIT. Keep equality.
    W = min(W, ceil(LIMIT * U * gmax * S, S * S + LIMIT * U * gmax))
    if W < w:
        return 1
    assert W > 0
    r = root(S * T)
    elastic = min(10 * S, ceil(weighted * S, m) + max(S // 2, ceil(r * S, S + r)))
    # Substitute upper eta, elasticity first. After expansion, the
    # coefficient of I2 can be negative and require a lower bound.
    I2 = chord(X, w, 2, N) if elastic >= eta else jensen(U, W, N // 2)
    A = ceil(eta * chord(X, W, 1, N) + (elastic - eta) * I2, S)
    A -= max(gmin * (S - W) // W, S * S // (LIMIT * U))
    if A <= S:
        return 2
    if G >= S:
        return 0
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
        minimum, branch = 2 * E, 3
    else:
        minimum, branch = isqrt(32 * E * (C0 + 2 * E)) - C0 - 8 * E, 4
    if S * (A - S) < (S - U) * minimum:
        return branch
    # C0 and E are already lower bounds in the logarithmic expression.
    # The tangent adds (6 - 10*r)*E/81. Scale both arguments by 81.
    if 81 * C0 <= 10 * E:
        return 0
    Ct = 81 * C0 - 10 * E
    Et = 81 * E
    improved = 2 * Et if Ct >= 6 * Et else isqrt(32 * Et * (Ct + 2 * Et)) - Ct - 8 * Et
    return 5 if 81 * S * (A - S) < (S - U) * (improved + 6 * E) else 0


def walk(a, b):
    stack = [(0, S, a, b, 0, S)]
    hits = [0] * 6
    volume = 0
    while stack:
        box = stack.pop()
        X, U, t, T, w, W = box
        spans = U - X, 2 * (T - t), W - w
        size = max(spans)
        code = classify(box, 16)
        if not code and size <= S // 8:
            code = classify(box, 64)
        if code:
            hits[code] += 1
            volume += (U - X) * (T - t) * (W - w)
            continue
        if size * 100000 < S or sum(hits) > 300000:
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
        "discard, direct, endpoint, interior, tangent",
        *hits[1:],
        "leaves",
        sum(hits),
        flush=True,
    )
    return sum(hits)


if __name__ == "__main__":
    assert 10 * (1 + LIMIT) < 2**10
    assert weight(S) == (6 * S - 2 * S,) * 2 and weight(KNOT) == (22 * KNOT // 5,) * 2
    lower()
    print("upper total", walk(0, S) + walk(S, KNOT) + walk(KNOT, 2 * S))
