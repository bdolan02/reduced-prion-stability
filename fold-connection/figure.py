"""Scientific figure from the certified polynomial predictors and point centers."""
from decimal import Decimal as D, getcontext
from html import escape
from pathlib import Path

getcontext().prec = 50
here = Path(__file__).resolve().parent
p0 = here.parent


def seed(f):
    return list(map(D, f.read_text().split()))


r0 = seed(p0/'periodic-fold/seeds/fold.txt')[3]
s0 = seed(p0/'fold-threshold/incidence/fold.txt')[3]
_, _, _, sm, rm = seed(here/'peak.txt')
ra = seed(here/'other.txt')[4]
rb = seed(here/'right.txt')[4]
assert r0 < ra < rm < 10 < rb and D('0.002399') < sm-s0 < D('0.0024')
r10 = D(10)
points = []
for file in ['curve.txt', 'descending.txt']:
    for line in (here/file).read_text().splitlines():
        a, b, *v = map(D, line.split())
        for i in range(16):
            u = D(i)/8-1
            r = (a+b+(b-a)*u)/20000
            if r0 < r < rb:
                s = D(0)
                for c in reversed(v[-7:]):
                    s = s*u+c
                points.append((r, s/D(10**17)))
points = sorted([(r0, D(0)), (rb, D(0)), (ra, s0), (rm, sm), (r10, s0)]
                + [(r, s) for r, s in points if r != r10])
assert all(0 <= s <= sm for r, s in points)
zoom = [(r, s) for r, s in points if D('9.8125') <= r <= D('10.01')]
assert len(zoom) >= 45 and (ra, s0) in zoom and (r10, s0) in zoom

ink = '#143447'
dim = '#415e6c'
grid = '#d6e1e5'
line = '#006f6a'
peak = '#bb4921'
paper = '#ffffff'


def tag(name, **attrs):
    print('<'+name+' '+' '.join(k.replace('_','-')+'="'+str(v)+'"' for k,v in attrs.items())+'/>')


def label(x, y, msg, size=17, color=dim, align='start', weight=400):
    print(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" fill="{color}" '
          f'text-anchor="{align}" font-weight="{weight}">{escape(str(msg))}</text>')


def rule(x, y, u, v, color=grid, width=1, dash=None):
    extra = {'stroke_dasharray':dash} if dash else {}
    tag('line', x1=f'{x:.2f}', y1=f'{y:.2f}', x2=f'{u:.2f}', y2=f'{v:.2f}',
        stroke=color, stroke_width=width, **extra)


def spot(x, y, color=line):
    tag('circle', cx=f'{x:.2f}', cy=f'{y:.2f}', r=6, fill=color,
        stroke=paper, stroke_width=2)


def trace(values, X, Y):
    xy = [(X(float(r)/6.4), Y(float(s))) for r,s in values]
    path = ' '.join(f'{x:.2f},{y:.2f}' for x,y in xy)
    tag('polyline', points=path, fill='none', stroke=line, stroke_width=4,
        stroke_linejoin='round', stroke_linecap='round')


print('<svg xmlns="http://www.w3.org/2000/svg" width="1320" height="604" '
      'viewBox="0 0 1320 604" role="img" aria-labelledby="title desc">')
print('<title id="title">The connected curve of periodic orbit folds</title>')
print('<desc id="desc">The curve starts at zero incidence, reaches a maximum at gamma '
      '0.0015487674 and returns to zero. At the incidence level of the earlier fold '
      'at gamma 1/640 it crosses twice. The right panel enlarges the maximum.</desc>')
tag('rect', width=1320, height=604, fill=paper)
print('<g font-family="Helvetica, Arial, sans-serif">')
label(42, 45, 'A connected curve of periodic orbit folds', 30, ink, weight=700)
label(42, 78, 'Fixed rates in the reduced equations  ·  Each point on the curve represents a fold in the incidence exponent p.', 18)
rule(42, 103, 1278, 103)
label(42, 140, 'A    Full continuation', 21, ink, weight=700)
label(790, 140, 'B    Near the maximum', 21, ink, weight=700)
label(42, 174, 'Incidence exponent  p', 17)
label(790, 174, 'Excess over the earlier fold  (p − p₀) × 10⁶', 17)
rule(755, 125, 755, 549)
xa, xb, y0 = 111, 713, 479
X = lambda x: xa+(x-.75)*(xb-xa)/1.45
Y = lambda s: y0-s*1.5625*36
for n in [0, 2, 4, 6]:
    z = y0-36*n
    rule(xa, z, xb, z, dim if n == 0 else grid)
    label(xa-14, z+6, '0' if n == 0 else f'{n/1000:.3f}', align='end')
for v in [.8, 1, 1.2, 1.4, 1.6, 1.8, 2, 2.2]:
    rule(X(v), y0, X(v), y0+6, dim)
    label(X(v), y0+27, f'{v:.1f}', align='middle')
trace(points, X, Y)
xm, ym = X(float(rm)/6.4), Y(float(sm))
tag('rect', x=f'{xm-10:.2f}', y=f'{ym-9:.2f}', width=20, height=18,
    rx=2, stroke=peak, stroke_width=2, fill='none')
rule(xm+11, ym-7, xm+45, ym-18, peak, 1.5)
label(xm+52, ym-13, 'Detail in B', 16, peak)
for i, r in enumerate((r0, rb)):
    x = X(float(r)/6.4)
    spot(x, y0)
    label(x+(24 if not i else -24), y0-12, ('0.828766','2.130446')[i],
          16, ink, 'start' if not i else 'end')
label((xa+xb)/2, 540, 'γ × 10³', 18, ink, 'middle')
xc, xd = 824, 1277
X = lambda x: xc+(x-1.532)*(xd-xc)/.034
Y = lambda s: 418-(s-float(s0))*1562.5*52
base = Y(float(s0))
for n in [-1, 0, 1, 2, 3, 4]:
    y = base-52*n
    rule(xc, y, xd, y, dim if n==0 else grid, 1.4 if n==0 else 1, '5 4' if n==0 else None)
    label(xc-12, y+6, str(n).replace('-', '−'), align='end')
rule(xc, y0, xd, y0, dim)
for v in [1.535,1.545,1.555,1.565]:
    rule(X(v), y0, X(v), y0+6, dim)
    label(X(v), y0+27, f'{v:.3f}', align='middle')
trace(zoom, X, Y)
xm, ym = X(float(rm)/6.4), Y(float(sm))
spot(xm, ym, peak)
rule(xm, ym+9, xm, 303, peak, 1.6)
label(xm, 329, '+3.749755', 21, peak, 'middle', 700)
label(xm, 355, 'γ × 10³ ≈ 1.548767', 16, ink, 'middle')
for i, r in enumerate((ra, r10)):
    x = X(float(r)/6.4)
    spot(x, base)
    label(x+(15 if not i else -15), base+30, ('1.534994','1.562500')[i],
          16, ink, 'start' if not i else 'end')
label((xc+xd)/2, 540, 'γ × 10³', 18, ink, 'middle')
rule(42, 560, 1278, 560)
label(42, 586, 'p₀ ≈ 0.007064756608 at γ = 1/640.  The peak is at p ≈ 0.007068506363.  Values are rounded.', 16)
label(1278, 586, 'bdolan02', 16, dim, 'end')
print('</g></svg>')
