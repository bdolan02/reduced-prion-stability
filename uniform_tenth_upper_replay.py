"""Independent upper-sector replay for the uncapped ratio.

Run python3 -I -B uniform_tenth_upper_replay.py. The two integrals are evaluated from
closed forms using rational enclosures of logarithms. All bounds are
outward and all split boxes share their common faces.
"""

from functools import lru_cache
from fractions import Fraction as Q
from math import isqrt

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

S = 10**16
LOG = 10**36
K = (
    S * 3 // 20,
    S * 2 // 5,
    S // 2,
    S,
    S * 5 // 4,
    2 * S,
    4 * S,
    8 * S,
    16 * S,
    32 * S,
)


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


def c(t, branch):
    if branch == 0:
        return Q(46, 25), Q(0)
    if branch == 1:
        v = Q(2, 5) - t
        return Q(249, 100) - Q(8, 5) * v - 4 * v * v, Q(8, 5) + 8 * v
    if branch == 2:
        return Q(37, 20) + Q(8, 5) * t, Q(8, 5)
    if branch == 3:
        v = 1 - t
        return 4 - Q(41, 10) * v + Q(14, 5) * v * v, Q(41, 10) - Q(28, 5) * v
    if branch == 4:
        return 6 - 2 / t, 2 / (t * t)
    return Q(22, 5), Q(0)


def up(q):
    return ceil(S * q.numerator, q.denominator)


def down(q):
    return S * q.numerator // q.denominator


@lru_cache(32768)
def endpoint(t, branch):
    v = Q(t, S)
    a, b = c(v, branch)
    values = [v**i for i in range(10)]
    M = sum(values)
    n = sum(i * r for i, r in enumerate(values)) / M
    lower_root = isqrt(t * S)
    upper_root = Q(lower_root + 1, S)
    elastic = min(10, n + max(Q(1, 2), upper_root / (1 + upper_root)))
    return v, a, b, v * a, M, up(elastic)


@lru_cache(32768)
def bounds(l, r, branch):
    t, cl, dl, fl, _, _ = endpoint(l, branch)
    T, ch, dh, fh, M, elastic = endpoint(r, branch)
    if branch == 1:
        # c' decreases and c increases.
        eta = 1 + T * dl / cl
    elif branch in (2, 3):
        # t*c'/c increases on each interval.
        eta = 1 + T * dh / ch
    elif branch == 4:
        eta = 1 + t * dl / cl
    else:
        eta = Q(1)
    if r <= S:
        gmin = fl / M
        # G <= 2 c(t) t^(3/4) (1-sqrt(t)).
        root4 = Q(isqrt(isqrt(r * S**3)) + 1, S)
        G = 2 * ch * root4**3 * (1 - Q(isqrt(l * S), S))
    else:
        gmin = 2 * fl / ((1 + T) * M)
        v = (t - 1) / (t + 1)
        G = -2 * fl * (v + v**3 / 3)
    return down(fl), up(eta), elastic, down(gmin), up(G)


def certify(box, branch):
    (X, U), (l, r), (w, W) = box
    F, eta, P, g, G = bounds(l, r, branch)
    I1 = i1_upper(X, W)
    I2 = i2_bound(X, w, True) if P >= eta else i2_bound(U, W, False)
    A = ceil(eta * I1 + (P - eta) * I2, S) - g * (S - W) // W
    if G >= S:
        return 0
    if A <= S:
        return 1
    E = F * S * S // (10 * W * U)
    C = A - G
    if l >= S:
        B = -G * S * S // (W * U)
        C = min(C, B + (C - B) * S**10 // r**10)
    if min(C, E) <= 0:
        return 0
    # Clear the factor 81 before testing the logarithm tangent.
    for code, slope, e, offset, scale in (
        (2, C, E, 0, 1),
        (3, 81 * C - 10 * E, 81 * E, 6 * E, 81),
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


def band(l, r, branch, budget=500000):
    todo = [((0, S), (l, r), (0, S))]
    count = [0] * 4
    volume = 0
    while todo:
        box = todo.pop()
        code = certify(box, branch)
        dx, dt, dw = (b - a for a, b in box)
        if code:
            count[code] += 1
            volume += dx * dt * dw
            continue
        scores = [dx, dt * 2 * S // max(S, box[1][0]), dw]
        axis = scores.index(max(scores))
        low, high = box[axis]
        mid = (low + high) // 2
        if not low < mid < high or max(scores) * 10**8 < S or sum(count) > budget:
            raise ArithmeticError((box, count))
        for part in ((low, mid), (mid, high)):
            todo.append(box[:axis] + (part,) + box[axis + 1 :])
    assert volume == S * S * (r - l)
    print(
        "Band",
        Q(l, S),
        Q(r, S),
        "direct, basic, tangent",
        *count[1:],
        "total",
        sum(count),
        flush=True,
    )
    return sum(count)


def verify():
    assert all(c(Q(t, S), j)[0] == c(Q(t, S), j + 1)[0] for j, t in enumerate(K[:5]))
    # Below .15 use n(t) <= t/(1-t) and eta=1.
    assert Q(3, 17) + Q(1, 2) < 1
    assert Q(46, 25) ** 2 * Q(3, 20) < 1
    # The upper tail has E0=.44 t and C>=6 E0.
    assert 2 * Q(11, 25) * 32 > 25 and 2 * Q(31, 33) > Q(6, 10)
    print("Small and large bands, joins passed", flush=True)
    total = sum(band(l, r, min(j + 1, 5)) for j, (l, r) in enumerate(zip(K, K[1:])))
    print("Upper total", total)


if __name__ == "__main__":
    verify()
