"""Exact enclosures for HISTORY.md using the interval arithmetic of kinetic.py.

Run with python3 -I -B history.py. Each output row gives the two endpoints
of D = b/a and the number of accepted rectangles in (Q,t) for that band.
"""
if not __debug__:
    raise RuntimeError("Use ordinary Python with assertions enabled")

from functools import lru_cache
from fractions import Fraction as F
from math import factorial

R = 10**18


def up(n, d):
    return -((-n) // d)


class Interval:
    def __init__(self, lo, hi=None):
        self.lo = lo
        self.hi = lo if hi is None else hi
        assert self.lo <= self.hi

    def __add__(self, t):
        return Interval(self.lo + t.lo, self.hi + t.hi)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, t):
        return self + -t

    def __mul__(self, t):
        v = (self.lo * t.lo, self.hi * t.lo, self.lo * t.hi, self.hi * t.hi)
        return Interval(min(v) // R, up(max(v), R))

    def __truediv__(self, t):
        assert t.lo > 0
        return self * Interval((R * R) // t.hi, up(R * R, t.lo))

    def sq(self):
        hi = max(abs(self.lo), abs(self.hi))
        lo = max(0, self.lo, -self.hi)
        return Interval(lo * lo // R, up(hi * hi, R))


def ratio(n, d=1):
    return Interval(n * R // d, up(n * R, d))


one = ratio(1)
half = ratio(1, 2)
a = ratio(1, 10)


@lru_cache(None)
def exp_scalar(x):
    """Enclose exp(x/R), with a Taylor remainder bound before squaring."""
    if x < 0:
        return one / exp_scalar(-x)
    assert x <= 128 * R
    term = one
    val = one
    for j in range(1, 22):
        term = term * Interval(x) / ratio(128 * j)
        val = val + term
    val = Interval(val.lo, val.hi + 1)
    for _ in range(7):
        val = val.sq()
    return val


def exp(x):
    return Interval(exp_scalar(x.lo).lo, exp_scalar(x.hi).hi)


def verify(Q, t, chi, negative, bounds):
    kernel, feedback, rate, sigma, cap = bounds
    E = exp(-Q)
    lam = one / (one + kernel*E)
    U = exp(-t)
    d = one / (one + lam*U/ratio(9))
    A = a*(U-one)
    j = exp(a*(Q-t))-one
    j0 = exp(a*Q)-one
    delta = j-A
    weight = feedback*exp(Q)
    loss = d*(weight*A.sq()+j.sq())

    if negative:
        if delta.hi <= 0:
            return True
        upper = chi*j0-lam*t*j
        return loss.lo > (Interval(0, delta.hi)*upper).hi

    J = rate*(one-U-t)-ratio(10)*exp(a*Q)*(one-exp(-a*t))+t
    if delta.hi > 0 and chi.hi > 0:
        upper = chi*j0 + lam*J/(one+lam/ratio(9)).sq()
        if loss.lo <= (Interval(0, delta.hi)*upper).hi:
            return False
    if delta.lo >= 0:
        return True
    err = lam*Interval(0, min(E.hi, (half*t.sq()).hi))/ratio(45)
    gain = ratio(0)
    if t.lo >= R and Q.lo >= R:
        gain = a*lam*(exp(a*(Q-one))-one)
    lower = chi*j0 + lam*(J-err+gain)
    # The cap on f comes from its history on the complete orbit.
    F = cap*exp(-t/ratio(9))
    P = sigma*(one-(ratio(9, 10)+a*U)*F)/(half+half*E*(ratio(9, 10)*kernel)*F)
    if P.lo > R:
        loss = loss + a*weight*d*(one+U/ratio(9))*(P-one).sq()/P
    return loss.lo > (Interval(delta.lo, 0)*lower).hi


def cover(Q, t, chi, negative, bounds, depth=0):
    if verify(Q, t, chi, negative, bounds):
        return 1
    if depth >= 44:
        raise ArithmeticError((Q.lo,Q.hi,t.lo,t.hi,chi.lo))
    if Q.hi-Q.lo > t.hi-t.lo:
        mid = (Q.lo+Q.hi)//2
        return (cover(Interval(Q.lo,mid),t,chi,negative,bounds,depth+1)
                + cover(Interval(mid,Q.hi),t,chi,negative,bounds,depth+1))
    mid = (t.lo+t.hi)//2
    return (cover(Q,Interval(t.lo,mid),chi,negative,bounds,depth+1)
            + cover(Q,Interval(mid,t.hi),chi,negative,bounds,depth+1))


def enclose(l, u):
    return Interval(l.numerator*R//l.denominator, up(u.numerator*R,u.denominator))


def bounds(l, u):
    # D = b/a, T = 2(1+D), y <= M. Then D*M <= m.
    m = (u+F(1, 2))/(a0+F(9, 100)/(a0+1+2*u))
    c = F(9, 8)*2*m/(1+2*m)
    def K(x):
        return F(10, 9)*(1+1/x)
    return (enclose(K(u), K(l)), enclose(F(9, 5)*l, F(9, 5)*u),
            enclose(2*a0*(1+l), 2*a0*(1+u)), enclose(1+l, 1+u), enclose(c, c))


a0 = F(1, 10)


def band(l, u):
    total = 0
    bnd = bounds(l, u)
    left, level = (25, 72) if u <= F(1, 5) else (15, 50)
    for L,H in [(0,left),(left,47),(47,150)]:
        chi = ratio(level if L == left else 0, 100)
        Q = Interval(L*R//10,H*R//10)
        for neg,t in [(True, Interval(-35*R//10,-R//10)),
                      (False,Interval(0 if chi.hi else R//5,80*R))]:
            total += cover(Q,t,chi,neg,bnd)
    return total


def constants():
    assert F(3, factorial(22)) < F(1, R)
    assert F(10, 9)**10 < F(9, 8)**9
    assert exp(ratio(7, 2)).lo > 31*R
    assert exp(ratio(1, 10)).hi < ratio(111, 100).lo
    assert exp(ratio(1, 50)).hi < ratio(11, 10).lo
    assert exp(ratio(3, 2)).hi < ratio(9, 2).lo
    assert exp(ratio(7, 10)).hi < 3*R
    assert exp(ratio(12)).lo > 100000*R
    assert exp(ratio(15)).lo > 3000000*R
    assert 1 - F(exp(ratio(-3, 5)).hi, R) > F(2, 5)
    assert 1 - F(exp(ratio(-1)).hi, R) > F(3, 5)
    assert F(9, 10)*F(9, 50)*F(9, 100)**2*3000000 > (
        F(2, 5)*21 + F(1, 20)*225*F(9, 2))
    assert F(9, 10)*F(11, 5)*F(1, 10)**2/F(6, 5)**2 > F(51, 1000)*F(1, 5)


def main():
    constants()
    total = 0
    grid = [F(i,1000) for i in (100,101,103,106,110,115,120,130,150,175,200,
                                230,270,320,380,450,550,700,850,1000)]
    assert grid[0] == F(1, 10) and grid[-1] == 1
    for l,u in zip(grid, grid[1:]):
        assert l < u
        n = band(l,u)
        total += n
        print(l,u,n,flush=True)
    print("Total rectangles",total)


if __name__ == '__main__':
    main()
