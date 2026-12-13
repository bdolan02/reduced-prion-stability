"""Rational scalar certificates for ATTRACTION.md and ARITHMETIC.md."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise SystemExit('assertions required')


def exp_bounds(x):
    """Positive Taylor terms and a geometric upper tail after degree 96."""
    if x < 0:
        lo, hi = exp_bounds(-x)
        return 1/hi, 1/lo
    assert 0 <= x <= 50
    x = F(x)
    s = t = F(1)
    for i in range(1, 97):
        t *= x/i
        s += t
    return s, s+t*x/97/(1-x/98)


def lo(x):
    return exp_bounds(F(x))[0]


def hi(x):
    return exp_bounds(F(x))[1]


m = F(1, 128)
g0, g1 = F(3, 4000), F(1, 1250)
assert 40000*g0 == 30 and 40000*g1 == 32
assert g0 < F(1, 1280) < g1
assert 257*hi(-1) < 140 and lo(10) > 16384 and hi('5.5') < 256
assert 257*16384 < lo(16)
s = F('.75')
assert hi(g1*16) < F('1.02')
assert F('1.02')*g1*16**2/2 < s*s/4-s**4/96
assert 32768*hi('-4.75') < 284
assert 32768*hi(-18) < F('.0005')
print('ok compact bounds and parameter conversion')

assert m > F('.001')+F('.002')*(2+F('1.0005'))
assert max(hi(1)-2, hi(-1)) + 1/(2*(1-m)) + F('.002') < 2
assert 1+m-lo(1)*(1-m)/(1+m*F('.0005')) < 0
assert 1-m-hi(-1)*(1+m) > F('.6')
assert F('.6')/500 > F('.0005')*(1+m)
assert 17-F(128, 500) > 16
assert 2*m*52**2/(1-52*m)-284*(1-52*m)/(1+284*m) > 17
assert F(17*18, 128) > F(128, 500)
assert 1-m*(52+m*hi(-18)) > F('.5')
print('ok transfer and negative H cutoff')

assert 128*(1-hi(-20*g0)) > F('1.9')
assert 128*(1-hi(-160*g0)) > 160*F('.09')
assert 2/F('.09') < 23 and 2/F('1.9') < F('1.06')
a = 18-F('4.75')
assert 160**2 > 401+23*(150+a*(F('1.06')*a+52+F('.01')))
assert 128*g1*hi(g1*16) < F('.104')
assert 1+256*hi('-4.75') < lo(F(150, 128))
for b, B, M, H, v, s, cost in [
        ('-6.25', 52, '4.5', 8, 20, '.35', 83),
        ('-5.75', 77, '5.5', 18, 30, '.25', 237),
        ('-5.25', 110, '6.5', 40, 35, '.24', 657)]:
    b, M, s = F(b), F(M), F(s)
    assert 1+256*hi(b) < lo(F(B, 128))
    assert m*H-1+hi('-4.75') < 0
    assert (1-m*v)*32768*lo(b-s) > v+H+hi(M)/v
    T = M-b
    c = F('.104')
    assert T+s < 16
    assert c*T*T*hi(c*T/v)/(2*v) < s
    assert lo(M)-M-1 > cost
    print('ok reverse barrier at', b)

# Binary64 allowances. These comparisons have room for final rounding.
u = F(1, 2**53)
a = F(25, 32)
e = 2*u*(1+3*a)*hi(a)+hi(a)*a**21/factorial(21)+F(1, 10**300)
assert (1+e*hi(a))**64 * (1+u)**63-1 < F(3, 10**13)
assert hi(-50) < F(2, 10**22)
assert hi(1)/24 < F('.126')
assert 128*hi(F(1, 4))*F(1, 4)**13/factorial(13) < F(4, 10**16)
assert 128*g1*hi(F(1, 4)+g1) < F('.14')
assert hi('.5') < F('1.65')
assert 2*(hi('.5')-1) < F('1.4')
assert (1+F(1, 10**11))**49 < F('1.000001')
print('ok Taylor tails and majorant margins')

