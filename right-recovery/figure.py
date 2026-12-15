"""Reproduce the two-scale scientific diagram from the endpoint enclosures."""
from pathlib import Path
from fractions import Fraction as F
from html import escape
import re

if not __debug__:
    raise SystemExit("assertions required")

here = Path(__file__).resolve().parent
data = (here/'window.txt').read_text()
qmax = F(171, 2)
top = qmax/40000
assert 'Q = (85.2109375, '+str(float(qmax))+')' in (here/'verify.py').read_text()
assert top == F('0.0021375')
assert top == F(171, 80000)


def mid(name):
    (a, b), = re.findall(r'^'+name+r' \[([0-9.]+), ([0-9.]+)\]', data, re.M)
    assert 0 < F(b)-F(a) < F('1e-22')
    return (F(a)+F(b))/2


loss, fold = mid('First loss'), mid('Recovery')
ref = F(1, 640)
start, finish = F('.002128'), F('.00214')
upper = F('.00225')
assert 0 < loss < ref < start < fold < top < finish < upper
assert 0 < top-fold < F('1e-5')
ink, gray, border = '#132d38', '#526672', '#c4d1d6'
teal, rust, neutral = '#046c60', '#a84125', '#637483'
svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1160" height="600" '
       'viewBox="0 0 1160 600" role="img" aria-labelledby="title desc">',
       '<title id="title">Global attraction on the fixed parameter line at p = 0</title>',
       '<desc id="desc">Every positive solution converges below the first fold and again '
       'strictly above the second fold through gamma 0.0021375. Both folds and the entire '
       'interval between them have periodic solutions. The lower axis enlarges the short '
       'interval of proven recovery. Gray denotes no conclusion from this theorem.</desc>',
       '<rect width="1160" height="600" fill="#ffffff"/>',
       '<g font-family="Helvetica Neue, Arial, sans-serif" font-size="18" fill="'+ink+'">']


def fmt(x):
    return f'{float(x):.3f}'.rstrip('0').rstrip('.')


def text(x, y, value, color=ink, size=18, anchor='start', weight=400):
    svg.append(f'<text x="{fmt(x)}" y="{y}" fill="{color}" font-size="{size}" '
               f'font-weight="{weight}" text-anchor="{anchor}">{escape(value)}</text>')


def line(a, b, c, d, col=border, width=1.2):
    svg.append(f'<line x1="{fmt(a)}" y1="{b}" x2="{fmt(c)}" y2="{d}" '
               f'stroke="{col}" stroke-width="{width}"/>')


def rect(x, w, y, h, col):
    svg.append(f'<rect x="{fmt(x)}" y="{y}" width="{fmt(w)}" height="{h}" fill="{col}"/>')


def mark(x, y, col, hollow=False, radius=7):
    inside = '#ffffff' if hollow else col
    svg.append(f'<circle cx="{fmt(x)}" cy="{y}" r="{radius}" fill="{inside}" '
               f'stroke="{col}" stroke-width="2"/>')


def project(x):
    return 72+1016*x/upper


def zoom(x):
    return 72+1016*(x-start)/(finish-start)


text(50, 55, 'Global attraction on the fixed parameter line', size=30, weight=600)
text(1110, 53, 'Incidence exponent  p = 0', gray, 19, 'end')
for x, c, title in [(50, teal, 'Every positive solution converges'),
                    (462, rust, 'Periodic solutions exist'),
                    (805, neutral, 'Outside this result')]:
    rect(x, 24, 86, 8, c)
    text(x+35, 96, title, size=18)
line(50, 123, 1110, 123)

l, f, end = map(project, [loss, fold, top])
text(72, 165, 'γ', size=23, weight=600)
text(l, 164, 'First loss', rust, 19, 'middle', 600)
text(l, 190, f'≈ {float(loss):.12f}', anchor='middle')
text(f-15, 164, 'Upper fold', rust, 19, 'end', 600)
text(f-15, 190, f'≈ {float(fold):.12f}', anchor='end')
line(l, 202, l, 223, rust)
line(f, 170, f, 223, rust)
rect(72, l-72, 219, 10, teal)
rect(l, f-l, 219, 10, rust)
rect(f, end-f, 219, 10, teal)
rect(end, 1088-end, 219, 10, neutral)
mark(72, 224, teal, True)
mark(l, 224, rust)
# A tick preserves the adjacent short interval at the overview scale.
rect(f-2, 2, 214, 20, rust)
# The exact endpoints in this narrow interval are resolved on the lower axis.
for tick, label in [(0, '0'), (F(1, 2000), '0.0005'), (F(1, 1000), '0.001'),
                    (ref, '1/640'), (F(1, 500), '0.002')]:
    x = project(tick)
    line(x, 238, x, 248, gray)
    text(x, 271, label, gray, anchor='middle')
a, b = project(start), project(finish)
line(a, 237, a, 285, neutral)
line(b, 237, b, 285, neutral)
line(a, 285, b, 285, neutral)
line((a+b)/2, 285, (a+b)/2, 313)
line(50, 313, 1110, 313)

text(72, 354, 'Near the upper fold', size=22, weight=600)
text(1088, 354, f'{float(upper/(finish-start)):g}× horizontal scale', gray, 17, 'end')
a, b = zoom(fold), zoom(top)
text(a, 396, 'Upper fold', rust, 18, 'middle', 600)
text(a, 420, f'≈ {float(fold):.12f}', anchor='middle')
text(b, 396, 'Verified through', teal, 18, 'middle', 600)
text(b, 420, f'{float(top):.7f}', anchor='middle')
line(a, 431, a, 461, rust)
line(b, 431, b, 461, teal)
rect(72, a-72, 456, 10, rust)
rect(a, b-a, 456, 10, teal)
rect(b, 1088-b, 456, 10, neutral)
mark(a, 461, rust)
rect(b-7, 14, 454, 14, teal)
for i in range(7):
    g = start+F(i, 500000)
    x = zoom(g)
    line(x, 475, x, 485, gray)
    text(x, 508, f'{float(g):.6f}', gray, 17, 'middle')
line(a, 531, a, 543, teal)
line(a, 537, b, 537, teal)
line(b, 531, b, 543, teal)
text((a+b)/2, 573, 'Recovery interval  ·  width ≈ '+f'{float((top-fold)*10**6):.6f}'+' × 10⁻⁶',
     teal, 19, 'middle', 600)
svg.append('</g></svg>')
print('\n'.join(svg))
