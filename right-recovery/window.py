"""Exact cross-checks using the two earlier proofs. This does not rerun those proofs."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import re

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")
HERE = Path(__file__).resolve().parent
inputs = ['fold-threshold/sensitivity.txt', 'periodic-fold/seeds/fold.txt',
          'fold-connection/right.txt', 'fold-connection/right.out']
files = {}
pins = (HERE/'window.sha256').read_text().splitlines()
assert len(pins) == len(inputs)
for line, expected in zip(pins, inputs):
    digest, name = line.split()
    assert name == expected
    data = (HERE.parent/name).read_bytes()
    assert sha256(data).hexdigest() == digest
    files[name] = data.decode('ascii')
assert files[inputs[2]] == (HERE/'right.txt').read_text()


def point(center):
    delta = F('1e-22')
    return ((center-delta)/6400, (center+delta)/6400)


def difference(b, a):
    return b[0]-a[1], b[1]-a[0]


def multiply(a, b):
    vals = [s*t for s in a for t in b]
    return min(vals), max(vals)


def dec(a, n):
    k = 10**n

    def out(x):
        assert type(x) is int
        q, r = divmod(abs(x), k)
        return ('-' if x < 0 else '')+str(q)+'.'+str(r).zfill(n)
    p, q = a
    i, j = (p*k)//1, -((-q*k)//1)
    assert F(out(i)) <= p < q <= F(out(j))
    return '[' + out(i) + ', ' + out(j) + ']'


def gradient(data):
    rows = re.findall(r'^d gamma / d (\w+) \[(-?[0-9.]+), (-?[0-9.]+)\]$', data, re.M)
    assert len(rows) == 8 and rows[:4] == rows[4:]
    assert [key for key, a, b in rows[:4]] == ['A', 'B', 'beta', 'p']
    return {key: (F(a), F(b)) for key, a, b in rows}


lo0 = list(map(F, files[inputs[1]].split()))
hi0 = list(map(F, files[inputs[2]].split()))
assert len(lo0) == 4 and len(hi0) == 5 and hi0[3] == 0
low, high = point(lo0[-1]), point(hi0[-1])
assert 0 < low[0] < low[1] < high[0] < high[1] < F(171, 80000)
print('First loss', dec(low, 24))
print('Recovery', dec(high, 24))
print('Width', dec(difference(high, low), 24))
left = gradient(files[inputs[0]])
right = gradient((HERE/'sensitivity.txt').read_text())
for name in left:
    w = difference(right[name], left[name])
    assert left[name][0] > 0
    assert (right[name][1] < 0 if name in ('p', 'B') else right[name][0] > 0)
    assert (w[0] > 0 if name == 'beta' else w[1] < 0)
    print('d width / d', name, dec(w, 13))
(s0, s1), = re.findall(r'  slope \[(-?[0-9.]+), (-?[0-9.]+)\]', files[inputs[3]])
assert F(s0) < F(s1) < 0
via_curve = 1/(10*F(s1)), 1/(10*F(s0))
joint = max(right['p'][0], via_curve[0]), min(right['p'][1], via_curve[1])
assert joint[0] < joint[1] < 0
print('d upper / d p via fold curve', dec(via_curve, 14))
print('Intersection', dec(joint, 14))
print('Inverse distance slope', dec((-10*F(s1), -10*F(s0)), 11))
ray = difference(multiply(high, right['p']), multiply(low, left['p']))
assert ray[1] < 0
print('d width / d kappa at zero', dec(ray, 16))
print('PASS anchor identity and derivative comparisons')
