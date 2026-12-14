"""Exact isolation of mode changes and turning point. No floating arithmetic."""
from fractions import Fraction as F
from math import isqrt

if not __debug__:
    raise SystemExit("assertions required")

a, b, beta = F(1, 16384), F(1, 8404992), F(256, 513)
A, h = a+b, F(1, 640)
assert b*513 == a and b+a*beta == 257*b
c = b + a*beta
assert beta > 256*A and a*(b+beta) == c*(1-(1-a)/257)
assert 3*b > A*A and A+3*beta > h
assert beta-A-2*h > 0 and A+beta > 2*(A+h)
assert 4*(A+h)/9 < 2*(A+beta)/3


def P(g, x):
    return x**3 + (A+g)*x*x + (b+(A+beta)*g)*x + g*(b+a*beta)


def Q(w):
    return w*w - (A+beta)*w + b+a*beta


def R(w):
    return w*(w*w-A*w+b)


def G(w):
    return R(w)/Q(w)


def C(g):
    return P(g, -(A+g)/3)


def D(g, w):
    return 2*w*w+(beta-A-2*g)*w+(A+beta)*g-a*beta


for j in range(5):
    w = F(j, 10000)
    assert Q(w) == b*(1-a)+(w-a)*(w-b-beta)
    assert 257*R(w)-w*Q(w) == w*w*(256*w+beta-256*A)
    assert R(w) == w*Q(w)+beta*w*(w-a)
    assert Q(w)*D(G(w),w) == beta*(-(b+beta)*w*w+2*c*w-a*c)
    for k in range(5):
        g = F(k, 10000)
        assert P(g, -w) == g*Q(w)-R(w)
        assert D(g, w) == 3*w*w-2*(A+g)*w+b+(A+beta)*g-Q(w)
        assert C(g) == 2*(A+g)**3/27-(A+g)*(b+(A+beta)*g)/3+g*(b+a*beta)
        assert P(g, -a) == b*(1-a)*(g-a)
assert C(0)<0<C(a) and C(h)<0 and G(a)==a
assert D(0,0)<0<D(a,a)
print("PASS characteristic identities, concavity, monotone derivative test, w'(0) = 257")


def enclose(f, x, y):
    x, y = F(x), F(y)
    assert f(x)<0<f(y)
    for _ in range(128):
        z = (x+y)/2
        sign = f(z)
        if sign > 0:
            y = z
        elif sign < 0:
            x = z
        else:
            return z, z
    return x, y


def bracket(label, bounds):
    x, y = bounds
    scale = 10**24
    n = x*scale // 1
    assert 0 < F(n,scale) < x <= y < F(n+1,scale) < 1
    print(f'0.{n:024d} < {label} < 0.{n+1:024d}')


low = enclose(C, 0, a)
high = enclose(lambda g: -C(g), a, h)
wl, wu = enclose(lambda w: D(G(w), w), 0, a)
turn = G(wl), G(wu)
scale = 10**60
q2 = (1-a)/257
n = isqrt(q2.numerator*scale**2//q2.denominator)
ql, qu = F(n,scale), F(n+1,scale)
assert 0 < ql <= qu < 1 and ql*ql <= q2 <= qu*qu
assert wl < a/(1+qu) <= a/(1+ql) < wu < a
assert 0 < c-a*a
assert a/(1+qu)-beta*wu**2/(c-wu**2) <= turn[1]
assert a/(1+ql)-beta*wl**2/(c-wl**2) >= turn[0]
print('PASS single-radical minimum and strict 257 gamma bound')
assert low[1]<turn[0]<=turn[1]<F(1,131328)
assert F(1,10000)<high[0]<=high[1]<F(1,1250)
bracket('gamma_1', low)
bracket('rho(gamma_1)', tuple((A+g)/3 for g in low))
bracket('gamma_min', turn)
bracket('rho(gamma_min)', ((A+turn[0]-wu)/2, (A+turn[1]-wl)/2))
bracket('gamma_2', high)
bracket('rho(gamma_2)', tuple((A+g)/3 for g in high))
print("PASS strict ordering and rational decimal enclosures")
