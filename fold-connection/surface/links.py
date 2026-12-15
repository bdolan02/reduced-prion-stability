"""Exact checks of the rectangular cover and common roots on all seams."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import re
import sys

if not __debug__:
    raise SystemExit('enable Python assertions')
HERE = Path(__file__).resolve().parent
UNIT = 10**17
RADIUS = F(1, 10**8)
CAP_RADIUS = F(4, 10**10)
INDICES = [(d-j, j) for d in range(9) for j in range(d+1)]


class Patch:
    def __init__(self, text, cap=False):
        assert re.fullmatch(r'-?[0-9]+( -?[0-9]+){'+('139' if cap else '140')+'}', text)
        values = list(map(int, text.split()))
        self.ends = 3 if cap else values.pop(0)
        self.a, self.b, self.c, self.d, self.e, *w = values
        assert len(w) == 135 and max(map(abs, w)) < 2**62
        self.coef = [w[i:i+45] for i in range(0, 135, 45)]
        assert 53000 <= self.a < self.b <= 137000 and self.e > 0
        if cap:
            assert values[:5] == [98000, 100000, -533550000, -1950000, 2400000]
        else:
            # h = H + (r-10)/5, endpoints l and t in units of 10^-4.
            assert self.d == -(self.b-self.a)*1000
            mid = self.c-200000000+(self.a+self.b)*1000
            assert (mid-self.e)%10000 == (mid+self.e)%10000 == 0
            self.l, self.t = (mid-self.e)//10000, (mid+self.e)//10000
            assert -70000 <= self.l < self.t < -30000

    def face(self, axis, sign):
        out = []
        for values in self.coef:
            p = [0]*9
            for pair, value in zip(INDICES, values):
                p[pair[1-axis]] += value * sign**pair[axis]
            out.append(p)
        return out

    def restricted(self, sign, lo, hi):
        # Restrict a vertical face to the common h interval. Replace v by
        # (shift + span*t)/width and clear a common denominator width^8.
        assert self.l <= lo <= hi <= self.t
        width = self.t-self.l
        shift, span = lo+hi-self.t-self.l, hi-lo
        polynomials = []
        for p in self.face(0, sign):
            poly = [sum(p[j]*comb(j,k)*shift**(j-k)*span**k*width**(8-j)
                        for j in range(k,9)) for k in range(9)]
            polynomials.append(poly)
        return polynomials, width**8


def distance(x, y, d=1, e=1):
    n = max(sum(abs(i*e-j*d) for i,j in zip(a,b)) for a,b in zip(x,y))
    return F(n, d*e*UNIT)


def anchor(patches, radius):
    # The full old fold cube in (H,y,L,s) with r=10.
    f = HERE.parents[1]/'fold-threshold/incidence/fold.txt'
    H, y, L, s = map(F, f.read_text().split())
    eps = F(1,10**22)
    assert s-eps > F('4.52144')
    for p in patches:
        if not p.a <= 100000 <= p.b:
            continue
        u = F(200000-p.a-p.b, p.b-p.a)
        v = (10**8*H-p.c-p.d*u)/p.e
        dv = 10**8*eps/p.e
        if abs(v)+dv > 1:
            continue
        err = []
        for point, poly in zip([y,L,s], p.coef):
            pred = sum(z*u**i*v**j for z,(i,j) in zip(poly, INDICES))/UNIT
            lip = F(sum(j*abs(z) for z,(i,j) in zip(poly, INDICES)),UNIT)
            err.append(abs(pred-point)+eps+dv*lip)
        assert max(err) < radius
        print('Endpoint at r=10 in tile', p.a, p.c, 'normalized distance <=',
              -(-max(err)*10**12//radius), '/ 10^12')
        return
    raise AssertionError('missing anchor')


def cap():
    patch = Patch((HERE/'cap.txt').read_text().strip(), True)
    anchor([patch], CAP_RADIUS)
    print('PASS upper rectangle')


def disk():
    rows = (HERE/'tiles.txt').read_text().splitlines()
    patches = list(map(Patch, rows))
    slabs = []
    for p in patches:
        if not slabs or slabs[-1][0].a != p.a:
            slabs.append([])
        slabs[-1].append(p)
    assert slabs[0][0].a == 53000 and slabs[-1][0].b == 137000
    visits = 0
    worst = F(0)
    for slab in slabs:
        for i, p in enumerate(slab):
            assert (p.a,p.b) == (slab[0].a,slab[0].b)
            assert p.ends == int(i==0)+2*int(i==len(slab)-1)
            if i:
                prev = slab[i-1]
                assert prev.t == p.l
                error = distance(prev.face(1,1), p.face(1,-1))
                assert error < RADIUS/2, (p.a, p.l, error)
                worst = max(worst,error)
                visits += 1
    print('Internal horizontal seams', visits)
    vertical = 0
    for left, right in zip(slabs, slabs[1:]):
        assert left[0].b == right[0].a
        assert max(left[0].l, right[0].l) < min(left[-1].t, right[-1].t)
        for u in left:
            for v in right:
                a,b = max(u.l,v.l), min(u.t,v.t)
                if a>b:
                    continue
                x,d = u.restricted(1,a,b)
                y,e = v.restricted(-1,a,b)
                error = distance(x,y,d,e)
                assert error < RADIUS/2, (v.a, a, b, error)
                worst = max(worst,error)
                vertical += 1
    print('Vertical overlaps including common corners', vertical)
    print('Normalized predictor difference <=', -(-worst*10**12//RADIUS), '/ 10^12')
    anchor(patches,RADIUS)
    print('PASS',len(patches),'tiles in',len(slabs),'slabs')
    return rows


if __name__ == '__main__':
    assert sys.argv[1:] in (['cap'], ['disk'])
    (cap if sys.argv[1]=='cap' else disk)()
