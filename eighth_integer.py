"""Integer enclosure for EIGHTH.md with directed rounding at scale 10 times 2^52."""
from functools import lru_cache
from math import isqrt

if not __debug__:
    raise RuntimeError("Assertions are required")

S = 10 * (1 << 52)


def ceiling(n, d):
    assert d > 0
    return (n + d - 1) // d


def coefficient(j):
    # 100 S times the prescribed piecewise linear coefficient at j/S.
    if 5*j <= 2*S:
        return 125*S
    if j >= S:
        return 257*S
    return 37*S + 220*j


def polynomials(j, D):
    # Horner evaluation of M, t M' at j/D, both scaled by D^9.
    a, b = 1, 9
    power = 1
    for i in range(8, -1, -1):
        power *= D
        a, b = j*a + power, j*b + i*power
    return a, b


def check_univariate():
    D = 8192
    step = S//D
    assert D*step == S
    for j in range(D):
        left, right = j*step, (j+1)*step
        poly = polynomials(j, D)[0]*S // D**9
        a = poly - ceiling(coefficient(right)*sqrt_ceiling(right*S), 100*S)
        b = max(0, 5*S//2 - coefficient(left)*left//(100*S))
        assert a > 0 and a**14 * D**13 > b**14 * (j+1)**13
    print("lower intervals", D)


def sqrt_ceiling(q):
    r = isqrt(q)
    return r + (r*r < q)


@lru_cache(None)
def integral(X, w, n, N):
    cap = sqrt_ceiling(S*(S-X))
    if n == 2:
        cap = min(cap, sqrt_ceiling(S*(S-w)))
    if w == S:
        assert n == 1
        return cap
    # Merge local affine chord weights at the shared nodes.
    base = (S-X) * S**2 * (S-w)**(n-1) * N**(n+1)
    total = 0
    for i in range(N+1):
        weight = 1 if i == 0 else 3*N-1 if i == N else 6*i
        den = (S*N-X*i)*((S-w)*N+w*i)**n
        total += ceiling(base*weight, den)
    return min(cap, ceiling(total, 6*N*N))


def classify(box, N):
    X, U, t, T, w, W = box
    assert 0 <= X < U <= S and 0 <= w < W <= S and 2*S//5 <= t < T <= 40*S
    lo, hi = coefficient(t), coefficient(T)
    m, weighted = polynomials(T, S)
    if T <= S:
        eta_min = S + 220*S*t//lo
        eta_max = S + ceiling(220*S*T, hi)
        g = lo*t//(1000*S)
        G = ceiling(hi*sqrt_ceiling(t*S)*(S-t), 100*S**2)
    else:
        assert t >= S
        eta_min = eta_max = S
        g = 2*hi*T*S**9//(100*(S+T)*m)
        G = ceiling(-2*lo*t*(t-S), 100*S*(S+t))
    r = sqrt_ceiling(S*T)
    elasticity = min(10*S, ceiling(weighted*S, m) + max(S//2, ceiling(r*S, S+r)))
    b = max(0, elasticity-eta_min)
    I = eta_max*integral(X, W, 1, N) + b*integral(X, w, 2, N)
    A = ceiling(4*I, 5*S) - g*(S-W)//W
    if A <= S:
        return 1
    L = A-G
    E = lo*t*S//(1000*U*W)
    C = L
    if t >= S:
        B = -G*S*S//(U*W)
        if B < L:
            C = B + (L-B)*S**10//T**10
    assert C > 0 and E > 0
    if C < 6*E:
        minimum = isqrt(32*E*(C+2*E)) - C - 8*E
        branch = 3
    else:
        minimum = 2*E
        branch = 2
    return branch if S*(A-S) < (S-U)*minimum else 0


def walk(low, high):
    queue = [(0, S, low, high, 0, S)]
    counts = [0, 0, 0, 0]
    while queue:
        box = queue.pop()
        X, U, t, T, w, W = box
        lengths = [(U-X)*t, 2*(T-t)*S, (W-w)*t]
        longest = max(lengths)
        code = classify(box, 16)
        if not code and 8*longest < S*t:
            code = classify(box, 64)
        if code:
            counts[code] += 1
            continue
        assert 10000*longest >= S*t and sum(counts) < 25000
        i = 2*lengths.index(longest)
        m = (box[i] + box[i+1]) // 2
        assert box[i] < m < box[i+1]
        queue.append(box[:i] + (m,) + box[i+1:])
        queue.append(box[:i+1] + (m,) + box[i+2:])
    assert (low == 2*S//5 or low % S == 0) and high % S == 0
    print("2/5" if low == 2*S//5 else low//S, high//S, *counts[1:], sum(counts))
    return counts[1:]


if __name__ == "__main__":
    assert 4*257**2 < 27*100**2 and 2*257*40 > 16*100*10
    check_univariate()
    edges = [2*S//5, S, 2*S, 4*S, 8*S, 16*S, 40*S]
    print("t_lo t_hi direct endpoint interior leaves")
    results = [walk(l, u) for l, u in zip(edges, edges[1:])]
    print("total", *map(sum, zip(*results)), sum(map(sum, results)))
