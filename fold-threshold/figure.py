"""Print a static scientific figure using only the archived branch predictors."""
from decimal import Decimal as Q, getcontext
from pathlib import Path
from html import escape

getcontext().prec = 50
data = Path(__file__).resolve().parents[1] / 'periodic-fold'


def seed(name):
    h, _, L, r = map(Q, (data / 'seeds' / (name + '.txt')).read_text().split())
    return h, r * 1000000 / 6400, L * 128


hl, _, _ = seed('left')
hf, gf, tf = seed('fold')
hr, gr, tr = seed('right')
assert hl < hf < hr and Q('828.765891437608503154') < gf < Q('828.765891437608503155')
assert abs(gr - Q('859.375')) < Q('1e-25')
branches = [[(gf, tf)], [(gf, tf), (gr, tr)]]


def poly(a, t):
    v = Q(0)
    for c in reversed(a):
        v = c + t * v
    return v / 10**15


for row in (data / 'segments.txt').read_text().splitlines():
    label, *values = row.split()
    if label != 'turn':
        continue
    assert len(values) == 28
    a = list(map(Q, values))
    for j in range(-20, 21):
        s = Q(j) / 20
        h, y, L, r = (poly(a[i:i+7], s) for i in range(0, 28, 7))
        if hl <= h <= hr:
            branches[int(h > hf)].append((r * 1000000 / 6400, L * 128))

left, right, top, base = 98, 996, 108, 500
xmin, xmax, ymin, ymax = 790, Q('859.375'), 1500, 1610


def x(g):
    return left + (Q(g) - xmin) * (right - left) / (xmax - xmin)


def y(t):
    return base - (Q(t) - ymin) * (base - top) / (ymax - ymin)


ink, gray, grid = '#152c3e', '#465b6a', '#cfdbdf'
stable, saddle = '#006e67', '#b84a15'
print('<svg xmlns="http://www.w3.org/2000/svg" role="img" aria-labelledby="title desc" '
      'viewBox="0 0 1040 636" width="1040" height="636" font-family="Arial, sans-serif">')
print('<title id="title">First loss of global attraction on the fixed parameter line</title>')
print('<desc id="desc">Below gamma about 0.00082876589144 all positive solutions converge '
      'to the equilibrium. At the threshold a cycle appears with period about 1547.96. '
      'Above it the period rises on the attracting branch and falls on the saddle branch. '
      'The equilibrium stays locally stable.</desc>')
print('<rect width="1040" height="636" fill="#ffffff"/>')


def label(a, b, s, size=18, color=ink, anchor='start', weight=400):
    print(f'<text x="{a:.2f}" y="{b:.2f}" font-size="{size}" text-anchor="{anchor}" '
          f'fill="{color}" font-weight="{weight}">{escape(s)}</text>')


def line(x0, y0, x1, y1, color=grid, width=1):
    print(f'<line x1="{x0:.2f}" y1="{y0:.2f}" x2="{x1:.2f}" y2="{y1:.2f}" '
          f'stroke="{color}" stroke-width="{width}"/>')


label(38, 45, 'A periodic orbit first appears at the stability threshold', 31, weight=700)
label(38, 82, 'Cycle period in model time', 18, gray)
label(right, 82, 'Fixed parameter line  ·  p = 0', 18, gray, 'end')
print(f'<rect x="{left}" y="{top}" width="{x(gf)-left:.2f}" height="{base-top}" fill="#eaf3f8"/>')
for t in range(ymin, ymax + 1, 20):
    line(left, y(t), right, y(t))
    label(left-12, y(t)+6, str(t), 17, gray, 'end')
line(left, base, right, base, gray)
for g in (790, 800, 810, 820, 830, 840, 850, xmax):
    line(x(g), base, x(g), base+6, gray)
    label(x(g), base+28, str(g), 17, gray, 'middle')
line(x(gf), top, x(gf), base, gray, 2)
label((left + x(gf))/2, 175, 'Every positive solution', 24, ink, 'middle', 700)
label((left + x(gf))/2, 206, 'approaches the equilibrium', 24, ink, 'middle', 700)
label(x(gf)-30, y(tf)-15, 'First failure of global attraction', 20, ink, 'end', 700)
label(x(gf)-30, y(tf)+15, f'10⁶ γ ≈ {gf:.8f}', 20, ink, 'end')
label(x(gf)-30, y(tf)+53, f'Period ≈ {tf:.2f}', 18, gray, 'end')
line(x(gf)-25, y(tf), x(gf), y(tf), ink, 2)
label(x(gf)+42, 314, 'At least two cycles', 23, ink, weight=700)
label(x(gf)+42, 344, 'coexist with the equilibrium', 20)
for i, curve in enumerate(branches):
    # Interpolate only at the plotting edge. The data are predictors.
    points = []
    for g, t in sorted(set(curve)):
        if g > xmax:
            g0, t0 = points[-1]
            if g0 < xmax:
                points.append((xmax, t0 + (xmax-g0)*(t-t0)/(g-g0)))
            break
        points.append((g, t))
    assert points[0] == (gf, tf) and abs(points[-1][0] - xmax) < Q('1e-20')
    assert all(ymin < t < ymax for _, t in points)
    assert all((b[1]-a[1]) * (1-2*i) > 0 for a, b in zip(points, points[1:]))
    coords = ' '.join(f'{x(g):.2f},{y(t):.2f}' for g, t in points)
    dash = ' stroke-dasharray="10 8"' if i else ''
    print(f'<polyline fill="none" stroke="{(stable,saddle)[i]}" stroke-width="4" '
          f'stroke-linejoin="round"{dash} points="{coords}"/>')
print(f'<circle cx="{x(gf):.2f}" cy="{y(tf):.2f}" r="7.5" fill="{ink}"/>')
label(right-10, 240, 'Attracting cycle', 20, stable, 'end', 700)
label(right-10, 415, 'Saddle cycle', 20, saddle, 'end', 700)
label((left + right)/2, 565, 'Exponent γ multiplied by 10⁶', 20, ink, 'middle')
line(38, 587, right, 587)
label(38, 617, 'The equilibrium stays locally stable throughout. Curves use approximate continuation data.', 17, gray)
label(right, 617, 'bdolan02', 17, gray, 'end')
print('</svg>')
