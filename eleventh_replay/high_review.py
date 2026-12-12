"""Independent high-side check over 1 <= t <= 3, with 1/11 <= a <= 1/10.
The recorded check uses python3 -I -B high_review_fast.py after compiling
the local accelerator. The direct Python lag fallback uses a finer grid.
"""

from math import isqrt
from fractions import Fraction as Q
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

S = 10**14
S2 = S * S
S3 = S * S2


def ceil(a, b):
    assert b > 0
    return -(-a // b)


def up(r):
    return ceil(S * r.numerator, r.denominator)


def down(r):
    return S * r.numerator // r.denominator


def root(n):
    return 1 + isqrt(n - 1) if n else 0


@lru_cache(65536)
def integrals(X, w, N):
    # Weighted chord sums against v dv for I1 and I2. If w=1,
    # ordinary trapezoids suffice for x/(1-Xv) and I2 vanishes.
    assert 0 <= X < S and 0 <= w <= S
    x, u = S - X, S - w
    cap = root(S * x)
    if not u:
        T = sum(
            (1 if i in (0, N) else 2) * ceil(x * N * S, S * N - X * i)
            for i in range(N + 1)
        )
        return min(cap, ceil(T, 2 * N)), 0
    k = x * S2 * N * N
    a = b = 0
    for i in range(N + 1):
        weight = 1 if i == 0 else 3 * N - 1 if i == N else 6 * i
        m = k * weight
        h = u * N + w * i
        den = (S * N - X * i) * h
        a += ceil(m, den)
        b += ceil(m * u * N, den * h)
    return min(cap, ceil(a, 6 * N * N)), min(cap, root(S * u), ceil(b, 6 * N * N))


def coeff(t, j):
    if j == 0:
        assert 1 <= t <= Q(21, 20)
        return 6 * t - 2, 6 * t / (6 * t - 2)
    if j == 1:
        assert Q(21, 20) <= t <= Q(13, 10)
        c = Q(86, 21) + Q(11, 20) * (t - Q(21, 20))
        return t * c, 1 + Q(11, 20) * t / c
    assert j == 2 and t >= Q(13, 10)
    return t * (Q(86, 21) + Q(11, 80)), Q(1)


@lru_cache(8192)
def endpoint(t, j):
    t = Q(t, S)
    f, eta = coeff(t, j)
    y = t**11
    # Integrate the expansion for 2/(1-v^2) through degree six.
    v = (t - 1) / (t + 1)
    l = 2 * (v + v**3 / 3 + v**5 / 5 + v**7 / 7)
    h = l + 2 * v**9 / (9 * (1 - v * v))
    if t == 1:
        p = Q(11, 2)
        z = Q(1, 11)
    else:
        p = min(Q(11), 11 * y / (y - 1) - 1 / h)
        z = l / (y - 1)
    return (
        down(f),
        up(f),
        up(eta),
        up(p),
        down(z),
        down(f * y * z),
        down(f * l),
        down(y),
        up(y),
        down(11 * l),
        up(11 * h),
    )


@lru_cache(65536)
def base(L, R, j):
    F, _, e1, _, _, m, g, y, _, l, _ = endpoint(L, j)
    _, f, e2, p, z, _, _, _, Y, u, v = endpoint(R, j)
    return F, f, max(e1, e2), p, F * z // S, m, g, y, Y, l, u, v


@lru_cache(32768)
def upper_gy(R, j, n):
    # gamma <= 1/n, so z=Y^gamma <= exp(log(Y)/n).
    _, f, _, _, _, _, _, _, Y, _, v = endpoint(R, j)
    k = ceil(v, 4 * n)
    if k >= 4 * S:
        return 0, 0
    val = ceil(7 * S2, 7 * S - k)
    for i in range(6, 0, -1):
        val = S + ceil(k * val, S * i)
    q = ceil(val**4, S3)
    # Use exact Y to avoid decreasing y/(y-1) when rounding.
    assert R > S
    return ceil(f * n * R**11 * (q - S), 11 * S * (R**11 - S**11)), q


def power_low(b, n):
    a = S
    while n:
        if n & 1:
            a = a * b // S
        n = n >> 1
        b = b * b // S
    return a


@lru_cache(2048)
def envelope(q, n, N):
    # Lower bound on (1-qs/n)^n and its product with exp(s).
    out = []
    s = S + S // N + S // (2 * N * N) + S // (6 * N**3) + S // (24 * N**4)
    e = S
    for k in range(1, 10 * N + 1):
        b = S - ceil(k * q, n * N)
        if b <= 0:
            break
        d = power_low(b, n)
        if d == 0:
            break
        e = e * s // S
        out.append((d, e * d // S))
    return out


def lag(n, N, q, Rlow, Rhigh, D, x, y, Y, K):
    if not min(D, Rlow) > 0:
        return False
    Qstep = S // 500
    if D > S:
        v = 2 * S * (D - S) // (D + S)
        q = max(S, ceil(q * n * S, n * S + v))
    else:
        q = ceil(q * S, D)
    q = ceil(q, Qstep) * Qstep
    cap = S + ceil(S3, y * Rlow)
    m = S + S3 // (Y * Rhigh)
    v, G, area = x, S, 0
    for b, e in envelope(q, n, N):
        b, e = b * D // S, e * D // S
        if not b or not e:
            break
        c = S + ceil(S3, b * Rlow)
        d = ceil(c * v, S) - m
        if d <= 0:
            U = v + ceil(d * (22 * N * S + c), 242 * N * N * S)
        elif c < 30 * N * S:
            U = v + ceil(d * (60 * N * S + c), 20 * N * (30 * N * S - c))
        else:
            U = cap
        M = min(cap, max(v, U))
        A = 9 * S // 10 - ceil(S * M, e)
        n0 = N * S
        if y * G * (n0 + min(A, 0)) <= N * S3:
            break
        if U <= 0:
            return True
        a2 = max(A, 0) ** 2
        area += G * (6 * n0 * n0 + 3 * A * n0 + a2) // (6 * N * n0 * n0)
        if 11 * S + 10 * area > 121 * K:
            return True
        G = G * (2 * n0 * n0 + 2 * A * n0 + a2) // (2 * n0 * n0)
        # Joint bound x_s <= 1+(1/y-G/11)/r.
        b = ceil(S2, y) - G // 11
        v = min(U, S + ceil(b * S, Rlow if b > 0 else Rhigh))
        if v <= 0:
            return True
    return False


def dlimit(L, E, g, X, w, Y, v, n):
    # r=1/D1 and C r+E(1-r)(-log r) <= v, the latter term used for r<1.
    B = g * S2 // (X * w)
    C = min(L, B + (L - B) * S // Y)
    D = C * S // v
    if C <= v:
        return D
    for i in range(2 if n else 1):
        # Tangent at r=1/2 on the cubic logarithm contribution.
        f = E if not i else E + E * (D - S) // (n * (D + S))
        c = 81 * C - 10 * f
        e = 81 * f
        d = 81 * v - 6 * f
        a = c + 2 * e
        b = d + 4 * e - c
        assert a > 0
        disc = b * b - 4 * a * (2 * e - d)
        if disc < 0:
            return -1
        edge = b + root(disc)
        if edge <= 0:
            return -1
        D = max(D, 2 * a * S // edge)
    return D


def factor(t, n):
    # (exp(t/n)-1)/(t/n), lower estimate.
    if not n:
        return S
    v = t // n
    return S + v // 2 + v * v // (6 * S) + v**3 // (24 * S2)


@lru_cache(65536)
def deriv(X, w):
    # Jensen on panels with measure v(1-v)dv.
    N = 8
    a = b = 0
    r = S2 - (S - X) * (S - w)
    for i in range(N):
        mass = 3 * N * (2 * i + 1) - 2 * (3 * i * i + 3 * i + 1)
        p = 4 * N * (3 * i * i + 3 * i + 1) - 3 * (4 * i**3 + 6 * i * i + 4 * i + 1)
        q = 2 * N * mass
        a += mass * S**4 * q**3 // ((S * q - X * p) ** 2 * ((S - w) * q + w * p))
        b += mass * S**5 * q * q // (S2 * q - r * p) ** 2
    return a // (6 * N**3), b // (6 * N**3)


def cubic(x, u, A, p, G, Q):
    # x <= actual x <= u, affine upper estimate for A-1 between p and A.
    l = p + S + G
    h = A + S + G
    d0 = Q * S + (S - x) * l
    d1 = Q * S + (S - u) * h
    if p * d0 >= x * Q * l or A * d1 >= u * Q * h:
        return False
    b01 = Q * S + (S - x) * h
    b10 = Q * S + (S - u) * l
    both = b01 + b10
    m = Q * (x * h + u * l)
    return A * d0 + p * both < x * Q * l + m and p * d1 + A * both < u * Q * h + m


def classify(box, j):
    (X, U), (w, W), (a, b) = box
    F, f, eta, P, z, m, g, y, Y, tl, tr, th = base(a, b, j)
    wid = max(U - X, W - w, (b - a) * S // a)
    N = 16 if wid > S // 30 else 32 if wid > S // 90 else 64 if wid > S // 240 else 128
    x = S - U
    I1 = integrals(X, W, N)[0]
    I10, I2 = integrals(X, w, N)
    d1, d2 = deriv(X, w)
    Q = 4 * F * S // (11 * W)
    E = F * S2 // (11 * U * W)

    def test(n):
        # n=0 means gamma >= 0, otherwise gamma >= 1/n.
        gain = (
            11 * S // (2 * n) + 55 * tl * S2 // (60 * n * n * S2 + th * th) if n else 0
        )
        p = max(eta, P - gain)
        g0 = z * factor(tr, n) // S
        A = ceil(eta * I1 + (p - eta) * I2, S) - g0 * (S - W) // W
        # Interpolate I1 in w. I2 is concave in x(1-w).
        dleft = eta * (I1 - I10) // S + g0 * (W - w) * S // (W * W)
        dright = (p - eta) * d2 * x * (W - w) // S3
        A -= min(dleft, dright)
        if A <= S:
            return 1, 0, 0
        G = g * factor(tl, n) // S
        L = A + G
        if 4 * E * L * x > S * (A - S) * (L + 4 * E):
            return 2, 0, 0
        # Keep the affine upper dependence on x.
        delta = (eta * d1 * S + (p - eta) * d2 * (S - w)) * (U - X) // S3
        p0 = max(0, A - S - delta)
        if cubic(x, S - X, A - S, p0, G, Q):
            return 2, 0, 0
        if not x:
            return 0, 0, 0
        v = max(ceil(S * p0, x), ceil(S * (A - S), S - X))
        D = dlimit(S + p0 + G, E, G, U, W, Y, v, n)
        if D < 0:
            return 3, 0, 0
        if W >= S or not m:
            return 0, 0, 0
        h = ceil(W * S3, (S - W) * m * factor(tl, n))
        K = h + ceil(S2, y)
        if 11 * K <= S:
            return 4, 0, 0
        return 0, D, h

    code, D, h = test(0)
    if code:
        return code
    if not X or not w or not D or wid > S // 10:
        return 0
    # Find a reciprocal denominator that clears all larger gamma
    # by a direct or algebraic bound. Try history below it.
    if not test(5)[0]:
        return 0
    lo, hi = 5, 97
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if test(mid)[0]:
            lo = mid
        else:
            hi = mid
    n = lo
    assert test(n)[0]

    def past(n, D, h):
        gy, q = upper_gy(b, j, n)
        if not gy:
            return False
        R = ceil(h * S, X)
        r = w * S3 // ((S - w) * gy * U)
        H = (
            4
            if wid > S // 30
            else 8
            if wid > S // 68
            else 16
            if wid > S // 150
            else 32
            if wid > S // 400
            else 64
        )
        return lag(n, H, q, r, R, D, S - X, y, Y, h + ceil(S2, y))

    if past(n, D, h):
        return 5
    if wid > S // 25:
        return 0
    # Cover the lower gamma range by a sequence of closed slabs.
    for k in range(12):
        m1 = 2 * n
        for _ in range(8):
            c1, D1, h1 = test(m1)
            if c1 or past(n, D1, h1):
                break
            if m1 == n + 1:
                return 0
            m1 = (m1 + n) // 2
        else:
            return 0
        assert m1 > n
        n = m1
        if past(n, D, h):
            return 6
    return 0


def band(A, B, j, budget=80000):
    stack = [((0, S), (0, S), (A, B))]
    count = [0] * 7
    volume = 0
    while stack:
        box = stack.pop()
        code = classify(box, j)
        dx, dw, dt = [hi - lo for lo, hi in box]
        if code:
            volume += dx * dw * dt
            count[code] += 1
            continue
        scores = [dx, dw, ceil(2 * dt * S, box[2][0])]
        k = scores.index(max(scores))
        a, b = box[k]
        m = (a + b) // 2
        if m in (a, b) or max(scores) * 10**6 < S or sum(count) > budget:
            raise RuntimeError((j, count, box))
        for part in ((a, m), (m, b)):
            stack.append(box[:k] + (part,) + box[k + 1 :])
    assert volume == (B - A) * S2
    print(Q(A, S), Q(B, S), count[1:], sum(count), flush=True)
    return sum(count)


if __name__ == "__main__":
    assert coeff(Q(21, 20), 0)[0] == coeff(Q(21, 20), 1)[0]
    assert coeff(Q(13, 10), 1)[0] == coeff(Q(13, 10), 2)[0]
    cuts = [100, 105, 112, 120, 130, 150, 180, 220, 300]
    print(
        sum(
            band(a * S // 100, b * S // 100, 0 if a < 105 else 1 if a < 130 else 2)
            for a, b in zip(cuts, cuts[1:])
        )
    )
