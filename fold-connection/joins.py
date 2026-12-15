"""Exact mesh, join and anchor checks for the r graph. No ODE integration."""
from fractions import Fraction as F
from pathlib import Path
import re

if not __debug__:
    raise SystemExit('enable Python assertions')

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
UNIT = 10**17
RHO = F(8, 10**11)


def rows(extended=False):
    mesh = list(range(53000, 100000, 1000)) + [99500, 100000]
    lines = (HERE/'curve.txt').read_text().splitlines()
    assert len(lines) == 48
    if extended:
        mesh += list(range(101000, 137001, 1000))
        lines += (HERE/'descending.txt').read_text().splitlines()
    assert len(lines) == len(mesh) - 1 == (85 if extended else 48)
    result = []
    for line, left, right in zip(lines, mesh, mesh[1:]):
        assert re.fullmatch(r'-?[0-9]+( -?[0-9]+){29}', line)
        a, b, *z = map(int, line.split())
        assert (a, b) == (left, right) and max(map(abs, z)) < 2**62
        polys = [[F(v, UNIT) for v in z[i:i+7]] for i in range(0, 28, 7)]
        if result:
            old = result[-1][2]
            for u, v in zip(old, polys):
                assert sum(u) == sum(v[::2]) - sum(v[1::2])
        result.append((F(a, 10000), F(b, 10000), polys))
    assert result[0][0] == F('5.3') and result[-1][1] == (F('13.7') if extended else 10)
    return result


def seed(file):
    text = file.read_text()
    assert re.fullmatch(r'(-?[0-9]+\.[0-9]+\n)+', text)
    return list(map(F, text.split()))


def anchors():
    x = seed(ROOT/'periodic-fold/seeds/fold.txt')
    y = seed(ROOT/'fold-threshold/incidence/fold.txt')
    z = seed(HERE/'peak.txt')
    w = seed(HERE/'other.txt')
    assert len(x) == len(y) == 4 and len(z) == len(w) == 5
    small, old = F(1, 10**26), F(1, 10**22)
    assert abs(w[3] - y[3]) + small < old
    assert F('9.90') < z[4]-small < z[4]+small < F('9.95')
    assert F('9.82') < w[4]-old < w[4]+old < F('9.90')
    assert 0 < z[3] - y[3] - 2*small < z[3] - y[3] + 2*small < F('0.0024')
    # Use the entire old boxes, including uncertainty in r at the lower end.
    return [('lower', x[:3]+[F(0), x[3]], [old]*3+[F(0), old]),
            ('upper', y+[F(10)], [old]*4+[F(0)]),
            ('peak', z, [small]*5), ('other', w, [old]*5)]


def check(extended=False):
    data = rows(extended)
    print('PASS', len(data), 'closed segments and', len(data)-1, 'exact polynomial face joins')
    points = anchors()
    if extended:
        p = seed(HERE/'right.txt')
        assert len(p) == 5 and p[3] == 0 and F('13.63') < p[4] < F('13.64')
        points.append(('right', p, [F(1, 10**22)]*5))
        z = seed(HERE/'power.txt')
        assert len(z) == 5 and F('9.10') < z[4] < F('9.11')
        points.append(('power', z, [F(1, 10**26)]*5))
    for name, q, eps in points:
        r, dr = q[4], eps[4]
        (a, b, polys), = (row for row in data if row[0] <= r-dr and r+dr <= row[1]
                          and (name != 'upper' or row[1] == 10))
        t = (2*r-a-b)/(b-a)
        dt = 2*dr/(b-a)
        assert abs(t)+dt <= 1
        errors = []
        for x, dx, poly in zip(q, eps, polys):
            value = sum(v*t**i for i, v in enumerate(poly))
            lip = sum(i*abs(v) for i, v in enumerate(poly))
            errors.append(abs(value-x)+dx+lip*dt)
        radius = F(4, 10**10) if name == 'right' else RHO
        assert max(errors) < radius
        n = -(-max(errors)*10**15//radius)
        print(name, 'in free cube, normalized distance <=', n, '/ 10^15')
    print('PASS', len(points), 'complete boxes including both earlier folds')


if __name__ == '__main__':
    import sys
    assert sys.argv[1:] in ([], ['extended'])
    check(bool(sys.argv[1:]))
