"""Exact checks of the 896 state box, 16 December 2026 JST.

Run python3 -I -B check.py here. Uses only the 12 listed y enclosures
from decision/record.out as external inputs. Does not rerun the orbit.
"""
from fractions import Fraction as Q
from pathlib import Path
from functools import lru_cache
from hashlib import sha256
import re, sys


def need(p, msg):
    if not p:
        raise ArithmeticError(msg)


@lru_cache(None)
def exponential(x):
    """Enclose exp(x) with rationals, via reciprocal for negative x."""
    x = Q(x)
    need(abs(x) < 24, 'range')
    if x < 0:
        a, b = exponential(-x)
        return 1/b, 1/a
    total = term = Q(1)
    for j in range(1, 65):
        term *= x/j
        total += term
    tail = term*x/65/(1-x/66)
    return total, total + tail


def L(x):
    return exponential(x)[0]


def U(x):
    return exponential(x)[1]


def ceiling(x, n=12):
    """Decimal upper bound, positive arguments only."""
    need(x >= 0, 'format')
    t = -(-x*10**n // 1)
    return str(t//10**n) + '.' + str(t%10**n).zfill(n)


root = Path(__file__).resolve().parents[3]
need(len(sys.argv) <= 2, 'usage python3 -I -B check.py [record.out]')
path = Path(sys.argv[1]) if len(sys.argv)==2 else root/'decision/record.out'
raw = path.read_bytes()
print('input file SHA256', sha256(raw).hexdigest())
rows = {}
for t, lo, hi in re.findall(r'^0 (\d+) \[(-?\d+\.\d+), (-?\d+\.\d+)\]$', raw.decode(), re.M):
    if 512 <= int(t) <= 1216:
        need(Q(lo) <= Q(hi) and int(t) not in rows, 'invalid reference')
        rows[int(t)] = (Q(lo), Q(hi))
need(sorted(rows) == list(range(512, 1217, 64)), 'sample set')
b = Q('.0105')
ys = [(lo-b, hi+b) for _, (lo, hi) in sorted(rows.items())]
ylo = min(a for a, _ in ys)
yhi = max(c for _, c in ys)
h = 64
N = 16384
f, g = exponential(Q(1, 10))
need(yhi+Q(h**2,8*640) < Q('-12.4'), 'chord cap')
need(256*U('-12.4') < Q('.0011'), 'first denominator')
anchors = [
    (-2212,-2169), (-2202,-2158), (-2166,-2123),
    (-2105,-2062), (-2019,-1976), (-1909,-1866),
    (-1774,-1731), (-1614,-1571), (-1431,-1388),
    (-1223,-1180), (-991,-948)]
for i,(lo,hi) in enumerate(anchors):
    a, c = Q(lo,100), Q(hi,100)
    # exp((64+y_next)/640) - exp(y_now/640)
    # = (exp(1/10)-1) exp(anchor/640).
    need(L((h+ys[i+1][0])/640)-U(ys[i][1]/640) >
         (g-1)*U(a/640), ('lower', i))
    need(U((h+ys[i+1][1])/640)-L(ys[i][0]/640) <
         (f-1)*L(c/640), ('upper', i))
    print(f'anchor {512+i*h} ({lo}/100, {hi}/100)')
print('PASS all 12 hidden samples, both sides of all 11 anchors')

# A late lower bound, followed by an early upper bound.
need(anchors[10][0]-anchors[9][1] >= 189, 'late difference')
need(Q('1.89')/128 > Q('.014'), 'late slope')
need(2-Q('.986')*U(Q(704,N)) > Q('.97'), 'lower v to the left')
need(Q('.97')/Q('1.0011')-1 > -Q('.032'), 'coarse lower x speed')
need(anchors[2][1] <= -2123 and Q('-21.23') + 192*Q('.032') < -15, 'early x')
need(Q('1.016')*(1+U(-15)) < 2, 'earlier boundary for v')
need(anchors[2][1]-anchors[0][0] <= 89, 'early difference')
need(Q('1.0011')*(1+Q('.89')/64) < Q('1.016'), 'early v')
need(2-Q('.984')*L(-Q(704,N)) < Q('1.06'), 'upper v to the right')
need(anchors[9][1] <= -1180 and Q('-11.80')+128*Q('.06') < -4, 'late x')
need(Q('.97')*(1+U(-4)) < 2, 'later boundary for v')

# The weighted mean has first moment in (31,33).
need(31 < h*g/(g-1)-640 < h*f/(f-1)-640 < 33, 'panel moment')
need(min(a for a,c in anchors) >= -2212, 'coarse x floor')
need(max(c for a,c in anchors) <= -948, 'coarse x ceiling')
need(Q('-22.12')-h*Q('.06') > -26, 'x lower')
need(Q('-9.48')+33*Q('.06') <= Q('-7.5'), 'x upper')
need(U('-7.5') < Q('.0006'), 'E')
need(-26+(ylo+26)*L(-Q(1,10)) > -18, 'y lower')
need(L(Q('-13.6')/640)>Q('.978') and U(Q('10.5')/640)<Q('1.022'), 'W')
need(Q('1.022')*(Q('.06')+Q('.022'))*h*h/(8*640)+yhi < Q('-13.2'), 'y upper')
need(256*U('-13.2') < Q('.0005'), 'D')
need(2*Q('1.022')-Q('.968') < Q('1.08') and 2*Q('.978')>Q('1.06'), 'U coefficient')
print('PASS whole interval -.032 < xdot < .06, -26 < x < -7.5, -18 < y < -13.2')
print('PASS whole interval .97 < v < 1.06, .978 < W < 1.022, E < .0006, D-1 < .0005')

# Weighted averages from the center to the two ends.
pmin, pmax = 1/(1-L(-Q(1,2))), 1/(1-U(-Q(1,2)))
mmin, mmax = 1/(U(Q(3,5))-1), 1/(L(Q(3,5))-1)
kp, KP = Q(5,2)*pmin-5, Q(5,2)*pmax-5
km, KM = 5-3*mmax, 5-3*mmin
need(0<kp<KP and 0<km<KM and 128*max(KP, KM)<174, 'pair moments')
need(pmax+mmax < Q('3.759') and kp+km>Q('2.704'), 'R weights')
wl, wu = km/(km+KP), KM/(KM+kp)
need(0<wl<wu<1 and 1-wu*pmax+(1-wu)*mmin>0, 'central weight')
need(1+2*(1-wl)*mmax < Q('2.22'), 'x weight')
print('PASS mean time <=174, central weight sum <2.22, slope denominator >2.704')

X, R, Y, x0, r0 = map(Q, ('.14','.034','.011','.027','.032'))
F = Q('.0005')*R/128+Q('.0006')*X/N+Q('1.06')*Q('.0005')*Y
J = R/N+Q('.0006')*X/128
M = R/128+F
C = 174*F + 174*384*J/256 + Q('.022')*(x0+174*M+Y)
need(C < Q('.00366'), 'weighted error')
print('weighted error <=',ceiling(C))
tests = [
    ('sup |x-x_S|', x0+384*M, X),
    ('sup |H-H_S|', r0+384*J, R),
    ('sup |y-y_S|', b+Q('.8')*Q('1.022')*(M+Q('1.08')*(X+Y)/640), Y),
    ('central |x-x_S|', Q('2.22')*b+C, x0),
    ('central |H-H_S|', 2*(Q('3.759')*b+C)/Q('2.704'), r0)]
for name,t,cap in tests:
    need(t<cap,name)
    print(name,'<=',ceiling(t),'<',ceiling(cap,3))
print('PASS componentwise strict upper solution')
for (_,value,_),q in zip(tests, map(Q,('12.504','3.148','1.041','2.566','3.036'))):
    need(value < b*q, ('slope',q,value))
print('PASS central Lipschitz bounds 2.566 and 3.036')
