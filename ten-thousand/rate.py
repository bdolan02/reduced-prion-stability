"""Exact checks for RATE.md. Only the Python standard library is used."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise SystemExit("Keep Python assertions enabled")

a, b = F(1, 16384), F(1, 8404992)
alpha, beta = F(257, 513), F(256, 513)
A = a+b
g, k, h = F(1, 10000), F(1, 1250), F(1, 640)
edge = F(71, 320000)
assert alpha+beta == 1 and A == 2*alpha*a and 2*beta*a == a-b
assert a < g < 2*a < edge < k < h
assert 3*b > A*A and A+h < b+beta
assert h < beta and A+3*beta-h > 0
margin = g*(A+3*beta-h)/3-400*b
assert margin > 0 and 400*b > F(1, 150**2)
assert 2*a+2*b < 2*a+800*b/397 < edge
print("PASS positive derivative, separation and crossover bounds")
print("Derivative lower estimate above 400 b by at least", margin)


def P(y, z):
    return z**3+(A+y)*z**2+(b+y*(A+beta))*z+y*(b+a*beta)


def determinant(y, z):
    # z I minus the Jacobian in (V/V*, log(y_N), log(z_N)).
    t = [[z+A, b, -b*beta], [-1, z, beta], [0, -y, z+y]]
    return sum(t[0][i]*(t[1][(i+1) % 3]*t[2][(i+2) % 3] -
                        t[2][(i+1) % 3]*t[1][(i+2) % 3]) for i in range(3))


# The identities in gamma and z have degree at most two and three respectively.
for gamma, z in product(map(F, [0, 1, 2]), map(F, [-1, 0, 1, 2])):
    u = A+gamma
    v = b+gamma*(A+beta)
    assert determinant(gamma, z) == P(gamma, z)
    assert 3*v-u*u == 3*b-A*A+gamma*(A+3*beta-gamma)
    assert 3*z*z+2*u*z+v == 3*(z+u/3)**2+v-u*u/3
    assert P(gamma, -a) == b*(1-a)*(gamma-a)
    assert P(gamma, -A) == b*alpha*(gamma-2*a)
    q = z*z-(A+beta)*z+b+a*beta
    assert q == b*(1-a)+(z-a)*(z-b-beta)
    assert P(gamma, -z) == -z*(z*z-A*z+b)+gamma*q
    assert P(2*a, z-a) == (z+b)*(z*z+a*(1-a))
for w, r, freq in product(map(F, [-1, 0, 1]), repeat=3):
    v = 2*w*r+r*r+freq**2
    assert v-(w+2*r)**2/3+(w-r)**2/3 == freq**2
print("PASS characteristic polynomial, root and frequency identities")


def bracket(label, signed, left, right, digits=24):
    # The proof gives the sign orientation and uniqueness, which suffice here.
    den = 10**digits
    l, r = left*den, right*den
    lo, hi = l.numerator//l.denominator, -((-r.numerator)//r.denominator)
    assert signed(F(lo, den)) < 0 < signed(F(hi, den))
    while hi-lo > 1:
        mid = (lo+hi)//2
        v = signed(F(mid, den))
        assert v != 0
        if v < 0:
            lo = mid
        else:
            hi = mid
    L, H = F(lo, den), F(hi, den)
    assert left < L < H < right and signed(L) < 0 < signed(H)
    print(f"0.{lo:0{digits}d} < {label} < 0.{hi:0{digits}d}")
    return L, H


u0, u1 = bracket("w(g)", lambda t: -P(g, -t), a, A)
s0, s1 = bracket("rho(g)", lambda t: P(g, 2*t-A-g), g/2, a)
assert max(s0, (A+g-u1)/2) < min(s1, (A+g-u0)/2)
c0, c1 = bracket("gamma_c", lambda t: -P(t, -(A+t)/3), 2*a, edge)
assert 2*a+2*b < c0 < c1 < 2*a+800*b/397
assert s0 > F(1, 20000) and s1 < a < u0
print("PASS strict signs at six rational endpoints")
