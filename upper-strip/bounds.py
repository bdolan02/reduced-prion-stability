"""Rational side conditions for the upper strip. Python 3.9 or later."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from math import factorial
import re

if not __debug__:
    raise SystemExit("assertions required")

HERE = Path(__file__).resolve().parent


@lru_cache(maxsize=None)
def exp(x):
    if x < 0:
        a, b = exp(-x)
        return 1/b, 1/a
    # The tail after degree 128 has ratio bounded by x/130.
    assert 0 <= x <= 82
    s = t = F(1)
    for j in range(1, 129):
        t *= x/j
        s += t
    return s, s + t*x/129/(1-x/130)


def lo(x):
    return exp(F(x))[0]


def hi(x):
    return exp(F(x))[1]


def phi_lower(n):
    # Strict lower bound on Phi(-n) by positive terms through degree 64.
    assert 0 < n < 128
    return sum(F(16384, j)*F(n, 128)**j for j in range(2, 65))


m = F(1, 128)
g, h, a = F(1, 1250), F(13, 16000), F('.000829')
assert F('.00079') < g < h < a < F(1, 1200)
assert (40000*g, 40000*h) == (32, F(65, 2))
assert F(3, 4000) < g
assert 160 * 2**42 < 2**53
assert 257*hi('-.61') < 140
fleft = hi('-.625') - F('.375')
assert fleft < 4
assert max(fleft, hi(3)-4) < 17 - F(128, 500)
assert 16384*(1-2*sum(F(1, (2*i+1)*3**(2*i+1)) for i in range(4))) < 5028
assert lo('8.525') - F('9.525') > 5029
assert F('8.525') < F(273, 32) < 9
assert 32768*hi(-18) < F('.0005')
assert 2*m*52**2/(1-52*m) - 284*(1-52*m)/(1+284*m) > 17
assert 17*F(18, 128) > F(128, 500)
assert -52-m*hi(-18) > -64
print('PASS endpoints, dyadic precision, maximum, crossing and energy bounds')

assert hi('5.545') < 256 < 257 < lo('5.55')
assert F(273, 32) + F('5.551') < F('14.1')
assert hi(F('14.1')*a) < F('1.02')
t = F('.6')
assert t**2/4-t**4/96 > F('1.02')*a*F('14.1')**2/2
Y = -F(79, 16)
assert t-F('5.545') < Y and 32768*hi(Y) < 236 < 284
assert 1+256*hi(Y) < lo(F(17, 16))
assert 126*m - 1 + hi(Y) < 0
z = F(76, 128)
assert g*142**2*(F(1, 2)+g*142/6) > z*(Y+18)+(1-z)*F(17, 16)
assert F.from_float(1.3901) > F('1.39')
assert 128*hi(30*a) < 132
assert lo('.695') > 2
print('PASS height, integrated comparison, boundary extent and speed constants')

source = (HERE/'dynamic.hpp').read_text(encoding='utf-8')
table, = re.findall(r'constexpr int cutoff\[\]=\{([^}]+)\}', source)
Z = list(map(int, table.split(',')))
assert len(Z) == 15 and Z[-2:] == [76, 76]
for i, z in enumerate(Z):
    M = 2 + F(i, 2)
    cap = min(F(5028), max(fleft, hi(M)-M-1))
    assert phi_lower(z) > cap
print('PASS all 15 height rows of the negative X table')

source = (HERE/'advance.hpp').read_text(encoding='utf-8')
rows = re.findall(r'if\(x<=(-\d+)\) \{width=(\d+);cap=([^;]+);\}', source)
assert len(rows) == 6
for edge, radius, cap in rows:
    assert 0 < int(radius) <= 84
    assert hi(int(edge)+int(radius)) < F(cap)
assert hi('.5') < F('1.65') and 2*(hi('.5')-1) < F('1.4')
assert 128*hi(F('.25')+a*F('84.5')) < 180
P, Q = [1], [1]
for i in range(1, 13):
    Q.append(1+max(Q[i-1-j]+P[j] for j in range(i)))
    P.append(1+max(Q[i], P[i-1], max(P[j]+Q[i-j] for j in range(i))))
assert P[12] == 49 and max(P+Q) == 49
assert (1+F('1e-11'))**49 < F('1.000001')
assert F('1.000001')*F('.99') < 1
assert F('1.000001')*F('.49') < F('.5')
print('PASS seven step widths and order-13 majorant, maximum loss exponent 49')

u, d = F(1, 2**53), F(25, 32)
first = hi(d)*(2*u*(1+3*d)+d**21/factorial(21))+F('1e-300')
assert (1+first*hi(d))**64*(1+u)**63 < 1+F('3e-13')
assert hi(-50) < F('2e-22')
assert hi(1)/24 < F('.126')
assert 128*hi('.25')/4**13/factorial(13) < F('4e-16')
print('PASS inherited exponential and force remainders')
