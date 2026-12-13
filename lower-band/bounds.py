"""Scalar checks for LOWER.md and VALIDATION.md, adapted from first-loss/bounds.py."""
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
g0, g1 = F(1, 2500), F(3, 4000)
# Keep the old upper envelope in all estimates that only use gamma <= cap.
cap = F(1, 1250)
assert 40000*g0 == 16 and 40000*g1 == 30
assert g0 < g1 < cap and 40000*cap == 32
assert 257*hi(-1) < 95 and lo(10) > 16384 and hi('5.5') < 256
assert 257*16384 < lo(16)
s = F('.75')
assert hi(cap*16) < F('1.02')
assert F('1.02')*cap*16**2/2 < s*s/4-s**4/96
assert 32768*hi('-4.75') < 284
assert 32768*hi(-18) < F('.0005')
print('ok compact bounds and parameter conversion')

assert m > F('.001')+F('.002')*(2+F('1.0005'))
assert max(hi(1)-2, hi(-1)) + 1/(2*(1-m)) + F('.002') < 2
assert 1+m-lo(1)*(1-m)/(1+m*F('.0005')) < 0
assert 1-m-hi(-1)*(1+m) > F('.6')
assert F('.6')/500 > F('.0005')*(1+m)
assert 17-F(128, 500) > max(hi(-1), hi(3)-4)
assert 2*m*52**2/(1-52*m)-284*(1-52*m)/(1+284*m) > 17
assert F(17*18, 128) > F(128, 500)
assert 1-m*(52+m*hi(-18)) > F('.5')
print('ok transfer and negative H cutoff')

# Each triple supplies the lower endpoint times 40000, C and J.
rows = [(28, 25, '1.13'), (26, 27, '1.22'), (24, 29, '1.32'),
        (22, 31, '1.44'), (20, 34, '1.58'), (18, 38, '1.75'), (16, 42, '2')]
assert [q for q, _, _ in rows] == list(range(28, 15, -2))
a = 18-F('4.75')
assert 258-18 == 240
for q, C, J in rows:
    J = F(J)
    assert 128*J*(1-hi(F(-20*q, 40000))) > 2
    assert 128*C*(1-hi(F(-240*q, 40000))) > 480
    assert J <= 2 and C <= 42
    assert 240**2 > 401+C*(150+a*(J*a+52+F('.01')))
    print('ok gap and cutoff', q, q+2, 'C', C, 'J', J)
assert 128*cap*hi(cap*16) < F('.104')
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
assert 128*cap*hi(F(1, 4)+cap) < F('.14')
assert 128*cap*F('3.5')*hi(F('.25')+F('3.5')*cap) < F('.48')
assert hi(3) < 21
assert hi('.5') < F('1.65')
assert 2*(hi('.5')-1) < F('1.4')
assert (1+F(1, 10**11))**49 < F('1.000001')
print('ok Taylor tails and majorant margins')

