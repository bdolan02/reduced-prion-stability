"""Outward integer proof of the three-variable estimate in CURVED.md and REGIONS.md."""
from functools import lru_cache
from math import isqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

R = 10**10


def up(a, b):
    assert b > 0
    return -(-a // b)


def sqrt_up(x):
    return isqrt(R*x) + 1


@lru_cache(None)
def powers(t):
    parts = [t**i * R**(9-i) for i in range(10)]
    m = sum(parts)
    b = max(0, up(R*sum((i-1)*s for i,s in enumerate(parts)), m))
    g = 39*t*R**9 // (10*m)
    return b, g


@lru_cache(maxsize=40000)
def integral(X, w, n, N):
    # Upper bound for I_n(X,h) with w=h/(1+h).  Each F(i/N)
    # omits the factor v from the integrand. Integrate v times its chords.
    limit = sqrt_up(R-X)
    if n == 2:
        limit = min(limit, sqrt_up(R-w))
    if w == R:
        return limit
    numerator = (R-X)*R**2*N**(n+1)*(R-w)**(n-1)
    total = 0
    for i in range(N+1):
        weight = 1 if i == 0 else 3*N-1 if i == N else 6*i
        denominator = (R*N-X*i)*((R-w)*N+w*i)**n
        total += up(weight*numerator, denominator)
    return min(limit, up(total, 6*N*N))


def verify(box, N, k, cap):
    X,U,t,T,w,W = box
    assert 0 <= X < U <= R and 0 <= w < W <= R and R//2 <= t < T
    b, g = powers(T)
    b = min(b, cap*R)
    if T <= R:
        g = 39*t//100
    else:
        assert t >= R
    A = integral(X,W,1,N) + up(b*integral(X,w,2,N), R) - g*(R-W)//W
    if A <= R:
        return True
    L = A - up(39*t*(R-t), 10*R)
    E = 39*t*R**2 // (10*k*W*U)
    C = L
    if t >= R:
        B = 39*t*(t-R)*R // (10*W*U)
        if B < L:
            C = B + (L-B)*R**10//T**10
    assert C > 0 and E > 0
    minimum = E if C >= 2*E else C-up(C*C, 4*E)
    return (A-R)*R < (R-U)*minimum


def run(lo, hi, k, cap):
    stack = [(0, R, lo, hi, 0, R)]
    leaves = 0
    while stack:
        box = stack.pop()
        X,U,t,T,w,W = box
        sizes = (U-X, 2*(T-t)*R//t, W-w)
        size = max(sizes)
        if verify(box,16,k,cap) or (size < R//8 and verify(box,64,k,cap)):
            leaves += 1
            continue
        if size < R//10000 or leaves > 2_000_000:
            raise ArithmeticError(("unresolved", box, leaves))
        i = 2*sizes.index(size)
        mid = (box[i]+box[i+1])//2
        assert box[i] < mid < box[i+1]
        stack.append(box[:i]+(mid,)+box[i+1:])
        stack.append(box[:i+1]+(mid,)+box[i+2:])
    print(lo, hi, leaves, flush=True)
    return leaves


if __name__ == "__main__":
    print("scale", R)
    print("t_lower_scaled t_upper_scaled leaves")
    # E = ct/(k w X), upper bound on b_0, final t endpoint
    for k, cap, end in ((5,8,26),(7,8,40),(10,4,40)):
        print("k cap end", k, cap, end)
        edges = (R//2, R, 2*R, 4*R, 8*R, 16*R, end*R)
        print("total", sum(run(i,j,k,cap) for i,j in zip(edges,edges[1:])))
