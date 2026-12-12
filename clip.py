"""Exact Bernstein checks for CLIP.md. Run with python3 -IB clip.py.

The bivariate sign routines follow roots.py. The extra boundary checks use
rational coefficients and include the left endpoint of the radial variable.
"""

from collections import defaultdict
from fractions import Fraction as Q
from math import comb

CUTOFF = Q(27, 50)


class Poly(dict):
    """Bivariate polynomial with exact coefficients keyed by powers of r and s."""

    def __init__(self, value):
        if isinstance(value, (int, Q)):
            value = {(0, 0): value}
        super().__init__({key: v for key, v in value.items() if v})

    def __add__(self, other):
        out = defaultdict(int, self)
        for key, v in Poly(other).items():
            out[key] += v
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({key: -v for key, v in self.items()})

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        right = Poly(other)
        out = defaultdict(int)
        for (i, j), v in self.items():
            for (k, l), w in right.items():
                out[i+k, j+l] += v*w
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert type(n) is int and n >= 0
        out = Poly(1)
        for _ in range(n):
            out = out * self
        return out

    def grid(self, bounded, scale):
        """Convert one axis at a time to unnormalised Bernstein coefficients."""
        m = max(i for i, j in self)
        n = max(j for i, j in self)
        rows = []
        for i in range(m+1):
            # On the six main charts a bounded radius stops at 1 - CUTOFF.
            fac = scale.numerator**i * scale.denominator**(m-i)
            rows.append([self.get((i, j), 0)*fac for j in range(n+1)])
        for finite in bounded:
            rows = list(zip(*rows))
            if finite:
                d = len(rows[0])-1
                rows = [[sum(comb(d-i, k-i)*row[i] for i in range(k+1))
                         for k in range(d+1)] for row in rows]
        return rows


def halves(grid, vertical):
    """Bisect at the midpoint with a common positive scaling by 2^degree."""
    rows = list(zip(*grid)) if vertical else grid
    d = len(rows[0])-1

    def left(row):
        return [2**(d-k)*sum(comb(d-i, k-i)*row[i] for i in range(k+1))
                for k in range(d+1)]

    lo = [left(row) for row in rows]
    hi = [left(row[::-1])[::-1] for row in rows]
    if vertical:
        return list(zip(*lo)), list(zip(*hi))
    return lo, hi


def positive(grid, bounds):
    """Test the interior and all included edges and corners."""
    if min(map(min, grid)) < 0:
        return False
    rows = [i for i, closed in zip((0, -1), bounds[0]) if closed]
    cols = [j for j, closed in zip((0, -1), bounds[1]) if closed]
    return (max(map(max, grid)) > 0
            and all(max(grid[i]) > 0 for i in rows)
            and all(max(row[j] for row in grid) > 0 for j in cols)
            and all(grid[i][j] > 0 for i in rows for j in cols))


def certify(grids, bounds, depth=0):
    """Return the two leaf counts and maximum depth, or fail."""
    if positive(grids[0], bounds):
        return 1, 0, depth
    if len(grids) > 1 and all(positive(g, bounds) for g in grids[1:]):
        return 0, 1, depth
    if depth >= 26:
        raise ArithmeticError("Unresolved sign")
    # Boundary polynomials use only the first coordinate.
    axis = 0 if all(len(g[0]) == 1 for g in grids) else depth % 2
    children = zip(*(halves(g, axis == 0) for g in grids))
    counts = []
    for side, child in enumerate(children):
        bb = [list(b) for b in bounds]
        bb[axis][1-side] = True
        counts.append(certify(child, bb, depth+1))
    a, b = counts
    return a[0]+b[0], a[1]+b[1], max(a[2], b[2])


def loss_tests(t, w, slow, sector, *, fixed_y=None, half=False):
    """Return the discriminant test, followed by any endpoint conditions."""
    low_t, low_w, t_above_w = sector
    Y = t**10-1 if fixed_y is None else Poly(fixed_y)
    H = Poly(-1) if half else w**10-1
    # G and K are scaled by 100. At fixed Y use t = CUTOFF for G and the drift.
    slope = (110 if low_t else 45) if slow else (80 if low_t else 46)
    G = slope*(t**10-1) + (100-slope)*(t-1)
    if slow:
        K = 200 + 85*w**8 if low_w else 540
    else:
        K = 110 + 180*w**4 if low_w else 360

    # The reference drift is J/den.
    J, den = t-w, 1
    if slow and low_w:
        if t_above_w:
            J, den = 2*w*(t-w), t+w
        else:
            J, den = 12*t*w*(t-w)+(t-w)**3, 6*t*(t+w)
    elif not slow and not low_w and t_above_w:
        J, den = t**2-w**2, w

    A = 720*(H+2)
    B = 18*G-A*Y
    C = den*(2*G*(Y+5*H))-10*K*H*J
    forms = [4*A*C-den*B**2]

    def endpoint(M, q):
        # Check decreasing derivative sign and positive value at F = M/q.
        forms.extend([-(2*A*M+q*B), den*(A*M**2+q*B*M)+q**2*C])

    if fixed_y is not None:
        endpoint(1, 9)
    elif not low_t:
        endpoint(10-Y, 9)
    elif low_w:
        endpoint(-90+183*t, 90)
        endpoint(1, 9)
        forms.append(1-5*t**10)
    return forms


def run(slow):
    print("Logarithmic comparison" if slow else "Tenth-root comparison")
    r = Poly({(1, 0): 1})
    s = Poly({(0, 1): 1})
    c = Poly(CUTOFF)
    counts = []

    def chart(name, t, w, bounded, sector, *, main=False, **kwargs):
        forms = loss_tests(t, w, slow, sector, **kwargs)
        scale = 1-CUTOFF if main and bounded[0] else Q(1)
        grids = [p.grid(bounded, scale) for p in forms]
        bounds = [[not main, bounded[0]], [True, bounded[1]]]
        cnt = certify(grids, bounds)
        counts.append(cnt)
        print(name, cnt)

    # Each sector flag says whether t <= 1, w <= 1, t >= w, respectively.
    # The mixed sectors have fixed order. The two equal-side sectors split.
    chart("low-low-1", 1-r, 1-r*s, (True, True), (True, True, False), main=True)
    chart("low-low-2", 1-r*s, 1-r, (True, True), (True, True, True), main=True)
    chart("low-high", 1-r, 1+r*s, (True, False), (True, False, False), main=True)
    chart("high-low", 1+r*s, 1-r, (True, False), (False, True, True), main=True)
    chart("high-high-1", 1+r, 1+r+s, (False, False), (False, False, False), main=True)
    chart("high-high-2", 1+r, 1+r*s, (False, True), (False, False, True), main=True)

    # Freeze w at CUTOFF, e at 1/2 and let t vary.
    chart("half-low", c+(1-c)*r, c, (True, True), (True, True, True), half=True)
    chart("half-high", 1+r, c, (False, True), (False, True, True), half=True)

    # Freeze t at CUTOFF and test both endpoints of the original Y interval.
    for label, Y in [("Y-min", -1), ("Y-max", CUTOFF**10-1)]:
        chart(label+" low", c, c+(1-c)*r, (True, True), (True, True, False), fixed_y=Y)
        chart(label+" high", c, 1+r, (False, True), (True, False, False), fixed_y=Y)
        chart(label+" half", c, c, (True, True), (True, True, True), fixed_y=Y, half=True)

    print("Discriminant leaves, endpoint leaves, maximum depth",
          (sum(a for a, b, d in counts), sum(b for a, b, d in counts),
           max(d for a, b, d in counts)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    assert Q(183, 100)*CUTOFF < 1
    assert 5*CUTOFF**10 < 1
    run(False)
    run(True)
