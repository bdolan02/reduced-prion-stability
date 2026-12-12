"""Fraction enclosures for the two univariate comparisons and compact box in TENTH.md."""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

HALF = Q(1, 2)
CUT = Q(259, 100)


def c(t):
    return max(Q(14,5), min(Q(19,5), Q(9,5)+2*t))


@lru_cache(None)
def M(t):
    return sum(t**i for i in range(10))


@lru_cache(None)
def mean(t):
    return sum(i*t**i for i in range(10)) / M(t)


def scalar_bounds():
    # Closed adjacent intervals [l,u], with l=0 allowed in the first test.
    N = 4096
    for j in range(N):
        l, u = Q(j,N), Q(j+1,N)
        assert M(u) < CUT*(1+l**5)**2
        d = M(l)-c(u)*u
        assert d > 0
        # c(l) l + d u^(-10/9) > CUT, using only rational powers of integers.
        assert d**9 > (CUT-c(l)*l)**9*u**10
    print("scalar intervals per comparison",N)


@lru_cache(None)
def root_upper(q):
    scale = 2**52
    r = Q(isqrt(q.numerator*scale**2//q.denominator)+1,scale)
    assert 0 <= q <= r*r
    return r


@lru_cache(None)
def integral(X,w,n,count):
    # Upper bound by the square-root estimate and integrated endpoint chords.
    x = 1-X
    bound = root_upper(x)
    if n == 2:
        bound = min(bound, root_upper(1-w))
    if w == 1:
        assert n == 1
        return bound
    f = []
    for i in range(count+1):
        v = Q(i,count)
        f.append(x*(1-w)**(n-1)/((1-X*v)*(1-w+w*v)**n))
    val = sum((3*i+1)*l + (3*i+2)*u for i,(l,u) in enumerate(zip(f,f[1:])))
    return min(bound, val/(6*count**2))


def certified(box, N):
    X,U,t,T,w,W = box
    assert 0 <= X < U <= 1 and 0 <= w < W <= 1
    assert HALF <= t < T <= 40 and (T <= 1 or t >= 1)
    if T <= 1:
        emin, emax = 1+2*t/c(t), 1+2*T/c(T)
        g = c(t)*t/10
        G = c(T)*t*(1-t)
    else:
        emin = emax = 1
        g = c(T)*T/M(T)
        G = c(t)*t*(1-t)
    A = (emax*integral(X,W,1,N) + max(0,mean(T)-emin)*integral(X,w,2,N)
         - g*(1-W)/W)
    if A <= 1:
        return 1
    L = A-G
    E = c(t)*t/(10*W*U)
    C = L
    if t >= 1:
        B = c(t)*t*(t-1)/(W*U)
        C -= max(L-B,0)*(1-T**(-10))
    assert C > 0 and E > 0
    x = 1-U
    if C >= 6*E:
        return 2 if A-1 < 2*x*E else 0
    return 3 if (A-1+x*(C+8*E))**2 < x*x*32*E*(C+2*E) else 0


def run(l,u):
    stack = [(Q(0),Q(1),l,u,Q(0),Q(1))]
    hits = [0]*4
    while stack:
        box = stack.pop()
        X,U,t,T,w,W = box
        spans = [U-X, 2*(T-t)/t, W-w]
        size = max(spans)
        hit = certified(box,16)
        if not hit and size < Q(1,8):
            hit = certified(box,64)
        if hit:
            hits[hit] += 1
            continue
        if size < Q(1,10000) or sum(hits) > 200000:
            raise ArithmeticError(("unresolved",box))
        i = 2*spans.index(size)
        mid = (box[i]+box[i+1])/2
        stack.append(box[:i+1]+(mid,)+box[i+2:])
        stack.append(box[:i]+(mid,)+box[i+1:])
    print(l,u,*hits[1:],sum(hits),flush=True)
    return sum(hits)


if __name__ == "__main__":
    scalar_bounds()
    assert 2*c(40)*40/10 > Q(81,4)
    print("t_lo t_hi direct endpoint interior leaves")
    edges = (HALF,Q(1),Q(2),Q(4),Q(8),Q(16),Q(40))
    print("total",sum(run(l,u) for l,u in zip(edges,edges[1:])))
