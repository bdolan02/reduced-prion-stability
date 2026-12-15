"""Rational consequences of the certified curve. No flow integration here."""
from fractions import Fraction as F
from pathlib import Path
import re
import runpy

if not __debug__:
    raise SystemExit('enable assertions')
HERE = Path(__file__).resolve().parent
segments = runpy.run_path(str(HERE/'joins.py'))['rows'](True)


def bracket(lo, hi, n):
    assert 0 < lo <= hi < 1
    scale = 10**n
    # Expand at exact endpoints so the printed comparisons are strict.
    lower = (lo*scale).__ceil__()-1
    upper = (hi*scale).__floor__()+1
    assert F(lower,scale) < lo and hi < F(upper,scale)
    return f'(0.{lower:0{n}d}, 0.{upper:0{n}d})'


def radius(a):
    return F(8,10**11) if a < 10 else F(4,10**10)


def value(r):
    for a,b,polys in segments:
        if a <= r <= b:
            u = (2*r-a-b)/(b-a)
            s = sum(v*u**i for i,v in enumerate(polys[3]))
            return (s-radius(a))/640,(s+radius(a))/640
    raise ValueError('r out of range')


for left,right,floor in [(10,20,2),(15,16,7)]:
    # Endpoints in units of 1/10000, height in units of 1/1000.
    for endpoint in (left,right):
        gamma = F(endpoint,10000)
        lo,hi = value(6400*gamma)
        assert lo > F(floor,1000)
        print(f'gamma {gamma} fold height in',bracket(lo,hi,11))
    print('PASS both endpoints above',F(floor,1000))


def read(text, name):
    hit = re.findall(re.escape(name)+r' \[(-?[0-9.]+), (-?[0-9.]+)\]',text)
    (pair,) = hit
    lo,hi = map(F,pair)
    assert lo <= hi
    return lo,hi


anchors = (HERE/'anchors.out').read_text()
lower = anchors.split('upper radius')[0]
peak = anchors.split('peak radius')[1].split('other radius')[0]
right = (HERE/'right.out').read_text()
c0,c1 = read(peak,'curvature')
assert F('-.70') < c0 <= c1 < F('-.57')


def width(lo, hi, mn, mx):
    # Square of the coefficient 2 sqrt(1280/|curvature|) / 6400.
    assert 0 < lo <= hi and 0 < F(mn) < F(mx)
    assert F(mn)**2 < F(1,8000)/hi <= F(1,8000)/lo < F(mx)**2
    print('PASS width coefficient strictly between',mn,'and',mx)


width(-c1,-c0,'0.01420387937523','0.01420387937525')
width(F('.57'),F('.70'),'0.01336','0.01481')

# Integrate the height over a closed subinterval with known rational
# endpoints. Charge the two omitted slivers at the certified maximum.
l0,l1 = read(lower,'gamma')
r0,r1 = read(right,'gamma')
pmax = read(peak,'p')[1]
assert 0 < l0 < l1 < r0 < r1 and 0 < pmax < F('.008')
total = err = length = F(0)
for a,b,polys in segments:
    lo,hi = max(a,6400*l1),min(b,6400*r0)
    if hi <= lo:
        continue
    x,y = (2*lo-a-b)/(b-a),(2*hi-a-b)/(b-a)
    assert -1 <= x < y <= 1
    total += (b-a)/2*sum(c*(y**i-x**i)/i for i,c in enumerate(polys[3],1))
    err += (hi-lo)*radius(a)
    length += hi-lo
assert length == 6400*(r0-l1)
low = (total-err)/(640*6400)
high = (total+err)/(640*6400)+pmax*(l1-l0+r1-r0)
print('PASS projected area in',bracket(low,high,16))
