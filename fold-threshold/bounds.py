"""Exact margins for the threshold argument. No floating simulation."""
from fractions import Fraction as F
from pathlib import Path
from math import factorial

if not __debug__:
    raise SystemExit("assertions required")

base = Path(__file__).resolve().parent.parent
point = (base/'periodic-fold/point.txt').read_text().splitlines()
n = point.index('fold')
assert point[n+1] == 'dimension 4 panels 288 order 40 radius 10^-22'
assert point[n+2] == 'gamma [0.000828765891437608503154, 0.000828765891437608503155]'
assert point[n+3] == 'period [1547.961741634819553979, 1547.961741634819553980]'
assert point[-2:] == ['minimum fold', 'PASS']
gamma_lo, gamma_hi = map(F, point[n+2][7:-1].split(', '))
Llo, Lhi = map(F, point[n+3][8:-1].split(', '))
assert 12 < Llo/128 < Lhi/128 < F('13.75')
assert 6400*F(13, 16000) == F('5.2') < F('5.25')
assert 6400*gamma_lo > F('5.3041') and 6400*gamma_hi < F('5.3042')
assert 40000*F(13, 16000) == F('32.5')
assert 40000*gamma_hi < F.from_float(33.15065) < F(1061, 32) < 40000*F('.000829')
assert F(105, 4)*F(5, 4) == F('32.8125') == F('5.25')*40000/6400
assert 160*(1<<44) < (1<<53)
print("PASS exact endpoints, period, precision and scaled cutoffs")

# Strict growth from the central window, using (3) in THEOREM.md.
d = F('5.306')-F('5.25')
v = F('.008')
assert d == F('.056')
assert -F('4.6')+5 >= F('.05') and F('3.30')-F(13,4) >= F('.05')
assert F('.31')*v < v < F(1,64)
assert F('.05')-12*F('.31')**2*v > F('.04')
assert F('.04')-12*F('.14')**2*d > F('.026')
assert -F('4.02')+F('3.1')*v < -F('3.995')
assert 12 + F('3.995')/2 > F('13.75')
assert F('.00808') < F(1,4)
print("PASS both branches of the return inequality and separation of marks")


def bounds(x):
    x = F(x)
    if x < 0:
        a, b = bounds(-x)
        return 1/b, 1/a
    assert 0 <= x <= 12
    s = sum(x**i/factorial(i) for i in range(97))
    return s, s+x**97/factorial(97)/(1-x/98)


def hi(x):
    return bounds(x)[1]


def lo(x):
    return bounds(x)[0]


a = F('.000829')
assert 32768*hi('-9.5') < F('2.46')
assert hi(3)+F('2.46')*128*(hi(21*a)-1) < 26
assert F(95,32) < 3
# x in [-1.1,-.9], H in [-6.5,-1.8], y in [-13,-7].
assert 1+F('6.5')/128 - (1-F(1,16384))*lo('-1.1') < F('.8')
assert hi('-.9') < 1
assert 128*(hi(F('12.1')*a)-1) < F('1.4')
assert F('.07')*F('1.4')/F('1.8') < F('.1')
assert F('.07')*F('.8')/F('1.8') < F('.2')
assert hi('.5') < F('1.66') < F.from_float(1.67)
print("PASS peak gain, section projection and rescaled duration")


def f(x):
    return F.from_float(x)


assert f(.0699) < F('.07') and f(-12.89) > F('-12.9') and f(-7.11) < F('-7.1')
assert f(-4.08001) < F('-4.08') < f(-4.07999)
assert f(-4.02001) < F('-4.02') < f(-4.01999)
assert f(-4.0801) < F('-4.08') and f(-4.0199) > F('-4.02')
assert f(.029999) < F('.03')
assert max(f(.00791), f(.007915))+F('.00008') < v
assert F('.00008') < min(f(.000081), f(.0000801))
assert 2*F('.00008') < f(.000161)
assert F('.011') < min(f(.01105), f(.0111)*(1-F(1,2**53)))
assert F(13,4)*F('.00008') < -F(31,8)-f(-3.875-.00027)
assert 5*F('.00008') < -F(31,8)-f(-3.875-.00041)
assert F(9502495,10**6)-F(81,20)*F(13,25) == F(7396495,10**6)
print("PASS decision constants, linear section coordinate and secant enclosures")
