"""Rational bounds for LARGE.md. The panels cover closed intervals, including the weight join."""
from fractions import Fraction as F
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit('enable assertions')
alpha, beta, b = F(257,513), F(256,513), F(1,8404992)
L, xi, rho, lam = 514, 2*alpha, F(9,10), alpha/(30*b)
assert alpha+beta == 1 and xi == 1+F(1,513)
assert 2*sum(F(1,3)**(2*i+1)/(2*i+1) for i in range(4)) > F(693,1000)
assert 2*alpha/(alpha+6*beta) < F(1,3)
assert F(257,256)*2**8 < 400
assert F(257,256) < (F(601,100)/6)**8
for bottom, top, p in [(8,16,F('1.26')), (16,20,F('1.12'))]:
    q = F('6.01')
    assert p**bottom > 6
    assert (4*q**3/(27*(q-p)**2))**top < 400
assert (F(63,8)+1)/30 < F(3,10)
assert (19*rho-20*beta*F('.693'))*400 < F('.03')*lam
assert 2*xi**2*20**2/(4*F('.04')*lam*beta**2) < F(1,6)
assert L/xi-F(1,6) > 500
assert (1-rho)*L/xi-F(1,6) > 4 and rho**2/16 < F(51,1000)
losses = [
    xi*F(3,10)+F(9,600),
    F(L,4*128)*F(9,100)+F(3,10)+F(9,600),
    F(1,4)/(F(L,128)-F(1,3))+F(1,30)+F(1,2700),
    F(L**2,2000*900)+xi/30+F(1,5400)
]
assert max(losses)+F(51,1000) < F(46,100) < beta
assert F(1,9) > F(1,2)**10


def root(value, order, bits):
    """Enclose a nonnegative root by comparisons between integers."""
    assert 0 <= value <= 1
    q = 2**bits
    lo, hi = 0, q+1
    m = value.numerator*q**order
    d = value.denominator
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**order*d <= m:
            lo = mid
        else:
            hi = mid
    assert lo**order*d <= m < hi**order*d
    return F(lo,q), F(hi,q)


def upperlog(t):
    assert t >= 1
    a = (t-1)/(t+1)
    return 2*a*(1+a**2/(3*(1-a**2)))


def bound(left, right, bits):
    rmax = 1-beta*left
    jmax, jmin = 1-F(8,9)*beta*left, 1-F(8,9)*beta*right
    umin = 2*root(jmin,10,bits)[0]
    assert 1 < umin <= 2
    price = max(F(2**16), 2**20*jmax**2/(umin-1)**2)
    if right <= F(1,2):
        u, v = 2*left, 2*right
        slope = 8*(1-u)/(7*(8-u))
        ratio = 7*(8-v/8)/(8-v)
        xover = F(7,2)*root(v**6,7,bits)[1]/(8-v)
    else:
        assert left >= F(1,2)
        slope = F(0)
        ratio = F(63,8)+upperlog(2*right)
        xover = right
    cost = xi*right*ratio/30
    if left < 1:
        assert right <= 1
        cost += (1-rho)*beta*xover*(1-left)/rmax
    return F(93,100)-F(307,1000)*20*slope*rmax-price*cost/lam


def cover(n, bits):
    rows = []
    edges = [F(0),F(1,2),F(1),1/beta]
    for start, finish in zip(edges,edges[1:]):
        step = (finish-start)/n
        left = start
        for i in range(n):
            right = start+(i+1)*step
            rows.append(bound(left,right,bits))
            left = right
        assert left == finish
    return min(rows)


lines = ['PASS filter cap, logarithm, energy coefficients and four sign cases']
for n, bits in [(256,24), (401,32)]:
    gap = cover(n,bits)
    assert gap > F(1,40) and int(1000000*gap) < 1000000*gap
    lines.append('PASS '+str(3*n)+' closed intervals, '+str(bits)+' bits, scaled margin above '+
                 str(int(1000000*gap))+'/1000000')
result = ('\n'.join(lines)+'\n').encode()
if sys.argv[1:] == ['--check']:
    assert result == Path(__file__).with_name('large.txt').read_bytes()
elif sys.argv[1:]:
    raise SystemExit('only optional argument is --check')
sys.stdout.buffer.write(result)
