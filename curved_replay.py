"""Independent rational replay of the curved secant inequality.

The subdivision uses integer coordinates at 10**10. The bounds use
fractions, with dyadic upper endpoints for the square roots checked by squaring.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

GRID = 10**10
RATE = Q(39, 10)


@lru_cache(None)
def root_upper(q):
    scale = 2**52
    r = Q(1 + isqrt((q.numerator * scale**2 - 1) // q.denominator), scale)
    assert 0 <= q <= r*r
    return r


@lru_cache(None)
def parameters(t):
    powers = [t**i for i in range(10)]
    M = sum(powers)
    mean = sum(i*p for i, p in enumerate(powers)) / M
    return max(0, mean - 1), RATE*t / max(10, M)


@lru_cache(None)
def integral(X, w, n, count):
    x = 1-X
    upper = root_upper(x)
    if n == 2:
        upper = min(upper, root_upper(1-w))
    if w == 1:
        assert n == 1
        return upper
    h = w / (1-w)
    # Integrate each local chord times v, without merged node weights.
    nodes = []
    for i in range(count+1):
        v = Q(i, count)
        nodes.append(x * (1+h) / ((1-X*v)*(1+h*v)**n))
    val = sum((3*i+1)*l + (3*i+2)*r
              for i, (l, r) in enumerate(zip(nodes, nodes[1:])))
    return min(upper, val / (6*count*count))


def certified(box, count, k, cap, end):
    xl, xu, tl, tu, wl, wu = (Q(i, GRID) for i in box)
    assert 0 <= xl < xu <= 1 and 0 <= wl < wu <= 1
    assert Q(1, 2) <= tl < tu <= end and (tu <= 1 or 1 <= tl)
    B0, g_right = parameters(tu)
    B0 = min(B0,cap)
    g = min(parameters(tl)[1], g_right)
    A = (integral(xl, wu, 1, count)
         + B0*integral(xl, wl, 2, count) - g*(1-wu)/wu)
    if A <= 1:
        return 1
    L = A - RATE*tl*(1-tl)
    E = RATE*tl / (k*wu*xu)
    C = L
    if tu > 1:
        B = RATE*tl*(tl-1) / (wu*xu)
        C -= max(L-B, 0)*(1-tu**(-10))
    assert C > 0 and E > 0
    # Evaluate the quadratic at the projected stationary point.
    r = min(1, max(0, 1-C/(2*E)))
    return 2 if A-1 < (1-xu)*(C*r + E*(1-r)**2) else 0


def traverse(lo, hi, k, cap, end):
    pending = [(0, GRID, int(lo*GRID), int(hi*GRID), 0, GRID)]
    groups = [0, 0, 0]
    while pending:
        box = pending.pop()
        x, X, t, T, w, W = box
        spans = [X-x, 2*GRID*(T-t)//t, W-w]
        size = max(spans)
        result = certified(box, 16, k, cap, end)
        if not result and size < GRID//8:
            result = certified(box, 64, k, cap, end)
        if result:
            groups[result] += 1
            continue
        assert size >= GRID//10000 and sum(groups) < 200_000
        i = 2*spans.index(size)
        middle = (box[i]+box[i+1])//2
        assert box[i] < middle < box[i+1]
        pending.append(box[:i+1]+(middle,)+box[i+2:])
        pending.append(box[:i]+(middle,)+box[i+1:])
    print(lo, hi, *groups[1:], sum(groups))
    return groups[1:]


def constants():
    from math import factorial
    u = Q(2, 3)
    assert 4*(1-u**10) > RATE
    assert sum(u**i for i in range(-1, 5)) > RATE
    assert sum(Q(21, 100)**i for i in range(10)) > Q(5, 4)
    assert Q(5, 4)*Q(11, 5)**10 < Q(23, 10)**10
    assert 110 < Q(23, 10)**10
    assert sum(Q(12, 5)**i/factorial(i) for i in range(15)) > Q(230, 21)
    assert Q(21, 100)*(1+Q(12, 5)) < Q(18, 25)
    assert Q(25, 14)/Q(17, 10)**2 < 1
    assert RATE*26/5 > Q(81, 4)


if __name__ == "__main__":
    constants()
    for k, cap, end in ((5,8,26),(7,8,40),(10,4,40)):
        assert RATE*end/k > Q((1+cap)**2, 4)
        print("k cap end", k, cap, end)
        edges = (Q(1, 2), 1, 2, 4, 8, 16, end)
        print("t_lo t_hi easy strict total")
        totals = [traverse(lo, hi, k, cap, end) for lo, hi in zip(edges, edges[1:])]
        print("all", *map(sum, zip(*totals)), sum(map(sum, totals)))
