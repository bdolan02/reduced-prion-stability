"""Exact side inequalities for both finite covers. Requires Python 3.9+."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from math import factorial
import re

if not __debug__:
    raise SystemExit("assertions required")

HERE = Path(__file__).resolve().parent


@lru_cache(None)
def exp(x):
    if x < 0:
        a, b = exp(-x)
        return 1/b, 1/a
    # The tail after degree 128 has successive ratios bounded by x/130.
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


def source(name):
    return (HERE/name).read_text(encoding="ascii")


def ints(text, label):
    s, = re.findall(label+r"\[\]=\{([^}]+)\}", text)
    return list(map(int, s.split(",")))


g, h = F(".00213"), F(".00214")
q0, q1 = F(10907, 128), F(171, 2)
a, b = q0/40000, q1/40000
assert g < a < b < h < F(1, 400)
assert b == F(171, 80000)
assert 2*143*2**44 < 2**53
H0, y0, L0, s0, r0 = map(F, source("right.txt").split())
rho = F("1e-22")
assert s0 == 0 and F("14.7511") < L0-rho < L0+rho < F("14.7512")
assert 6400*a < r0-rho < r0+rho < 6400*b
assert 6400*b-r0+rho < F(".07")
assert F("13.6348518482575710") < r0-rho < r0+rho < F("13.6348518482575711")
assert F(".002130445601290245481065") < (r0-rho)/6400
assert (r0+rho)/6400 < F(".002130445601290245481067")
print("PASS exact parameter containment and fold cube")

k0 = F(".746365")
Hc, yc = -F("6.015575"), -F("9.278201")
err = F("5e-7")
for k in (F(".74636517957"), F(".74636517961")):
    assert 0 < k-k0 < F.from_float(.00000018) < F.from_float(.0000002)
    for H in (-7, F("-4.5")):
        delta = yc-y0+k*(H0-Hc)-(k-k0)*(H-Hc)
        assert abs(delta)+(1+k)*rho < err
assert err < F.from_float(.000000501) < F.from_float(.000002)
assert abs(H0-Hc)+rho+F.from_float(.05999) < F(".06")
assert H0+rho-F(".06") < F.from_float(-6.0755)
assert H0-rho+F(".06") > F.from_float(-5.9556)
assert F.from_float(.01599)+err < F(".016")
assert F(".01786") < F(1, 32)
assert F(7, 4)*F.from_float(.000002) < -5-F.from_float(-5.-.000004)
assert F.from_float(.0699) < F(".07")
assert F("-12.89")-F(".07") == F("-12.96") and F("-7.11")+F(".07") == F("-7.04")
assert F("3.5")/F("3.93") < F(".9")
print("PASS both central tests, section offsets and affine error budgets")

# Independent comparison of the negative-X table with a power-series bound.
cutoff = ints(source("dynamic.hpp"), "cutoff")
assert len(cutoff) == 15 and cutoff[-2:] == [76, 76]
for i, n in enumerate(cutoff):
    M = 2 + F(i, 2)
    assert 0 < n <= 76
    bound = min(F(5028), max(F(1), hi(M)-M-1))
    assert sum(F(16384, j)*F(n, 128)**j for j in range(2, 65)) > bound
assert F.from_float(1.3901) > F("1.39") and F(89, 64) > F("1.39")
assert F.from_float(.26) > F(128, 500) and F.from_float(.257) > F(128, 500)
assert 128*hi(37*h) < 140 and F("8.53125")+28 < 37
assert lo(".695") > 2
assert F(1, 128)*F("8.07") < (1-F(1, 128**2))*lo("-1.07")
assert 128*(hi(F("12.031")*h)-1) < F("3.5")
print("PASS 15 height bounds, velocity and projection constants")

# Only the strict checked bounds are used. No log or sqrt rounding assumed.
data = source("rescaled/recheck.cpp")
assert ints(data, "borders8") == [-5, 8, 16, 24, 32, 40, 48, 72]
assert ints(data, "heights") == [-52, -8, 9, 128]
H16 = ints(data, "lines")
assert H16 == [-112, -107, -104, -99, -96, -93, -89, -84, -82, -77, -72]
assert "q0=10907*(scale/128),q1=171*(scale/2)" in data
assert "maxdepth=36" in data and "limit=36" in source("cover.cpp")
assert (36+7+1) == 44
print("PASS rescaled grid, parameter endpoints and dyadic precision")

rows = re.findall(r"if\(x<=(-\d+)\) \{width=(\d+);cap=([^;]+);\}", source("advance.hpp"))
rows2 = re.findall(r"if\(x<=(-\d+)\)\{s=([^;]+);c=([^;]+);\}", source("rescaled/dynamics.hpp"))
assert len(rows) == len(rows2) == 6
for table, maximum in [(rows, 84), (rows2, 72)]:
    for x, radius, cap in table:
        assert 0 < F(radius) <= maximum
        assert hi(F(x)+F(radius))*F("1.000001") < F(cap)
assert hi(".5") < F("1.65") and 2*(hi(".5")-1) < F("1.4")
assert 128*hi(F(".25")+h*F("84.5")) < 204
assert 128*hi(F(".25")+F("72.5")/400) < 205
assert hi(".5") < F("1.66") < F("1.67")
print("PASS both flow tubes and exponential-increment bounds")

# Conservative propagation exponents for nonnegative majorants.
P, Q = [1], [1]
for i in range(1, 13):
    Q.append(1+max(Q[i-1-j]+P[j] for j in range(i)))
    P.append(1+max(Q[i], P[i-1], max(P[j]+Q[i-j] for j in range(i))))
assert P[12] == 49 and max(P+Q) == 49
Q, V, P = [1], [1], [1]
for i in range(1, 14):
    Q.append(1+max(Q[j]+P[i-1-j] for j in range(i)))
    V.append(1+max(P[i-1], Q[i]))
    P.append(1+max(P[i-1], Q[i], V[i],
                   max(Q[j]+V[i-j] for j in range(i+1)),
                   max(Q[j]+Q[i-j] for j in range(i+1))))
assert P[13] == 66 and max(P+Q+V) == 66
assert (1+F("1e-11"))**66 < F("1.000001")
assert F("1.000001")*F(".99") < 1
assert F("1.000001")*F(".49") < F(".5")
print("PASS order-13 and order-14 remainder margins, loss exponents 49 and 66")

u = F(1, 2**53)
for d, degree, power, allowance in [(F(25, 32), 20, 64, F("3e-13")),
                                    (F(3, 8), 18, 128, F("1e-12"))]:
    before = hi(d)*(2*u*(1+3*d)+d**(degree+1)/factorial(degree+1))+F("1e-300")
    assert (1+before*hi(d))**power*(1+u)**(power-1) < 1+allowance
assert hi(-50) < F("2e-22") and hi(-48) < F("2e-21")
assert hi(1)/24 < F(".12")
assert 128*hi(".25")/4**13/factorial(13) < F("4e-16")
assert 128*hi(".25")/4**15/factorial(15) < F("1.2e-19")
print("PASS both point exponentials, cubic remainders and force series")
