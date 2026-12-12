"""Rational interval bounds for the uniform one-eighth theorem."""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

SWITCH = Q(2,5)


def c(t):
    return max(Q(5,4), min(Q(257,100), Q(37,100)+Q(11,5)*t))


@lru_cache(None)
def M(t):
    return sum(t**i for i in range(10))


@lru_cache(None)
def root_upper(q):
    scale = 2**52
    r = Q(isqrt(q.numerator*scale**2//q.denominator)+1,scale)
    assert 0 <= q <= r*r
    return r


def lower():
    n = 8192
    for j in range(n):
        l, u = Q(j,n), Q(j+1,n)
        a = M(l)-c(u)*root_upper(u)
        b = max(0,Q(5,2)-c(l)*l)
        assert a > 0 and a**14 > b**14 * u**13, (j,n)
    print("lower intervals",n)


@lru_cache(None)
def elasticity(t):
    mean = sum(i*t**i for i in range(10))/M(t)
    s = root_upper(t)
    return min(10,mean+max(Q(1,2),s/(1+s)))


@lru_cache(None)
def integral(X,w,n,count):
    x = 1-X
    bound = root_upper(x)
    if n == 2:
        bound = min(bound,root_upper(1-w))
    if w == 1:
        assert n == 1
        return bound
    f = []
    for i in range(count+1):
        v = Q(i,count)
        f.append(x*(1-w)**(n-1)/((1-X*v)*(1-w+w*v)**n))
    val = sum((3*i+1)*l + (3*i+2)*u for i,(l,u) in enumerate(zip(f,f[1:])))
    return min(bound,val/(6*count**2))


def certified(box, N):
    X,U,t,T,w,W = box
    assert 0 <= X < U <= 1 and 0 <= w < W <= 1
    assert SWITCH <= t < T <= 40 and (T <= 1 or t >= 1)
    if T <= 1:
        emin = 1+Q(11,5)*t/c(t)
        emax = 1+Q(11,5)*T/c(T)
        g = c(t)*t/10
        G = c(T)*root_upper(t)*(1-t)
    else:
        emin = emax = 1
        g = 2*c(T)*T/((1+T)*M(T))
        G = -2*c(t)*t*(t-1)/(1+t)
    J = emax*integral(X,W,1,N) + max(0,elasticity(T)-emin)*integral(X,w,2,N)
    A = Q(4,5)*J-g*(1-W)/W
    if A <= 1:
        return 1
    L = A-G
    E = c(t)*t/(10*W*U)
    C = L
    if t >= 1:
        B = -G/(W*U)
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
    assert 4*c(1)**2 < 27 and 2*c(40)*40/10 > 16
    lower()
    print("t_lo t_hi direct endpoint interior leaves")
    edges = (SWITCH,Q(1),Q(2),Q(4),Q(8),Q(16),Q(40))
    print("total",sum(run(l,u) for l,u in zip(edges,edges[1:])))
