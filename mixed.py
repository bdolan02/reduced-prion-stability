"""Exact rational checks for MIXED.md. Run python3 -I -B mixed.py."""

from fractions import Fraction as F
from math import comb, factorial
from collections import defaultdict


class Poly:
    """Bivariate polynomial over the rationals, indexed by the two powers."""

    def __init__(self, c):
        if not isinstance(c, dict):
            c = {(0, 0): c}
        self.c = {k: F(v) for k, v in c.items() if v}

    def __neg__(self):
        return Poly({k: -v for k, v in self.c.items()})

    def __add__(self, other):
        rhs = other if isinstance(other, Poly) else Poly(other)
        c = defaultdict(F, self.c)
        for k, v in rhs.c.items():
            c[k] += v
        return Poly(c)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        rhs = other if isinstance(other, Poly) else Poly(other)
        c = defaultdict(F)
        for (i, j), v in self.c.items():
            for (k, ell), w in rhs.c.items():
                c[i + k, j + ell] += v * w
        return Poly(c)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert type(n) is int and n >= 0
        out = Poly(1)
        for _ in range(n):
            out = out * self
        return out

    def bernstein(self):
        m = max(i for i, j in self.c)
        n = max(j for i, j in self.c)
        return [
            [
                sum(
                    v * F(comb(i, k), comb(m, k)) * F(comb(j, ell), comb(n, ell))
                    for (k, ell), v in self.c.items()
                    if k <= i and ell <= j
                )
                for j in range(n + 1)
            ]
            for i in range(m + 1)
        ]


def transpose(g):
    return [list(r) for r in zip(*g)]


def bisect(row):
    left, right = [], []
    while row:
        left.append(row[0])
        right.append(row[-1])
        row = [(v + w) / 2 for v, w in zip(row, row[1:])]
    return left, right[::-1]


def prove(g, depth=0):
    """Prove positivity by subdivision in the Bernstein basis."""
    lower = min(map(min, g))
    if lower > 0:
        return 1, depth, lower
    assert depth < 12, (depth, lower)
    if len(g[0]) == 1 or (len(g) > 1 and depth % 2 == 0):
        g = transpose(g)
        halves = [transpose(h) for h in zip(*(bisect(r) for r in g))]
    else:
        halves = list(zip(*(bisect(r) for r in g)))
    a, b = [prove(h, depth + 1) for h in halves]
    return a[0] + b[0], max(a[1], b[1]), min(a[2], b[2])


def test(name, p):
    g = p.bernstein()
    boxes, depth, lower = prove(g)
    print(
        name,
        "degrees",
        (len(g) - 1, len(g[0]) - 1),
        "boxes",
        boxes,
        "depth",
        depth,
        "lower",
        lower,
    )


if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

z = Poly({(1, 0): 1})
j = Poly({(0, 1): 1})
g = F(".0095")


def weight(z):
    return F(".16") + F(".1") * z - F(".02") * z**2


# 0<y<z<1. q = -A/v, h = u/v. The lower bound is concave in h.
for cutoff, C in [(F(0), F("3.52")), (F(".675"), F("5.34"))]:
    w = cutoff + (1 - cutoff) * z
    u = 1 - w
    k = weight(w)
    q = j * (C - sum((u**i) * F(1, i) for i in range(1, 6)))
    upper = u * F(30, 29) if cutoff else 1 - w * q * (1 / C)
    for label, h in [("lower", u), ("upper", upper)]:
        test(
            f"y<z, C={C}, {label}",
            F(".1")
            + F(".4") * h
            - k * h * q
            - F(".1") * h**2
            + 2 * g * h * w * q
            - F(".001") * w**2 * q**2
            + g * w * q * (q - 1 + h),
        )

# z<1<y, t = (y-1)/u. Substitute t=6j. q0=N/D.
u = 1 - z
t = 6 * j
k = weight(z)
V = 1 + z
W = 2 + t * u
D = V**5 * W**3
N = (
    2 * (V**4 + F(1, 3) * u**2 * V**2 + F(1, 5) * u**4) * W**3
    + 2 * t * (W**2 + F(1, 3) * (t * u) ** 2) * V**5
)
test(
    "z<1<y",
    (F(".096") * t**2 - F(".4") * t) * D**2
    + k * N * D
    - F(".1") * (D + F(".1") * z * N) ** 2,
)
assert F(".16") > F(".02") * F("1.7")
tail = (
    F(".096") * (6 + j) ** 2
    - F(".4") * (6 + j)
    - F(".1") * (1 + F(".1") * (7 + j)) ** 2
)
assert all(co > 0 for co in tail.c.values())
assert F(".16") > F(".1") * F("1.1") ** 2
assert F(".01") * F(".99") ** 99 < F(".004")
# z>=1
assert F("1.36") * F(".73") < 1
assert F(".4") > F(".1") * F("1.136") ** 2
assert F(".136") * F("5.34") < F(".73")
assert F(".73") - F(".4") > F(".2") * F("1.136") * F(".73")


def exp_interval(x):
    x = F(x)
    assert 0 <= x < 8
    lo = sum(x**i / factorial(i) for i in range(37))
    return lo, lo + x**37 / factorial(37) / (1 - x / 38)


def lo(x):
    return exp_interval(x)[0]


def hi(x):
    return exp_interval(x)[1]


# z maximum, x entrance, global floor, rate of log z.
assert lo(3) > 20
entrance = F(".15") * sum(
    1 / hi(F(".1") * (i + F(".5")) + F(".02") * (hi(i + 1) - lo(i) - 1))
    for i in range(5)
)
assert entrance > F(".42")
# L=10*(1-.42/1.18-(1.4/1.18-1) log(.98/.22)).
assert hi("1.49") < F(98, 22)
assert 10 * (1 - F(42, 118) - F(22, 118) * F("1.49")) < F("3.68")
assert hi("3.68") < 40
assert lo("5.7") > 272
assert F(".675") * hi(".39") < 1
assert F(".195") - F(".195") ** 3 / 3 > F(".19")
# Conditional convolution. H'(t)=A+Bt+Ce^(-t/10) on [0,12].
A = 1 - F("1.19") * F("1.4") - F(".03") * F("9.8")
B = F(".03") * F("1.4")
C = F("1.19") * F(".98") + F(".03") * F("9.8")
assert B < C / 10 / hi(1)
assert 0 < A + 9 * B + C / hi(".9")
assert A + 9 * B + C / lo(".9") < F(".02")
assert A + 10 * B + C / lo(1) < 0
assert A + 12 * B + C / lo("1.2") < 0
assert 9 * A + 81 * B / 2 + 10 * C * (1 - 1 / hi(".9")) < F("1.75")
assert hi("1.77") < 6
assert lo(F("3.52") * F(29, 30)) > 30
assert lo(F("5.34") * F(199, 200)) > 200
print("Exact constants pass.")
# Extension to 1/20 <= b <= 1/10, 0 <= p <= 1/50.
for i in range(64):
    left = F(".05") * (1 + F(i, 64))
    right = left + F(".05") / 64
    low = (F(".1") + left) * sum(
        1 / hi(F(".1") * (j + F(".5")) + F(".4") * right * (hi(j + 1) - lo(j) - 1))
        for j in range(5)
    )
    assert low > F(".42")
assert hi(".0098") < F("1.01") and hi(".49") * F(".608") < 1
assert F("1.37") < F("1.36") * F("1.0095")
assert F(".01") * F(97, 98) ** 97 < F(".004")
# y<1<=z and Q=-A in [.73(Z+v), Z+5.34v]. Endpoints after expansion.
for m, n in [(F(".73"), F(".73")), (F(1), F("5.34"))]:
    a = F(".1") - F(".1") * (F(".136") * n) ** 2
    b = -F(".4") + F(".4") * n - F(".2") * (1 + F(".136") * m) * F(".136") * n
    c = F(".4") * m - F(".1") * (1 + F(".136") * m) ** 2
    assert a > 0 and c > 0 and (b >= 0 or 4 * a * c > b * b)
assert F(".4") * F(".73") > F(".1") * F("1.136") ** 2
assert F(".4") - F(".02") * F("1.36") > F(".4") * F(".73")
assert F(".01") * F("5.34") * F("6.34") < 1
print("Rate interval, small p, and upper-z checks pass.")
assert hi(".39") < F("1.5")
assert F(".005") * F(1, 3) / F(5, 6) ** 2 == F(".0024")
assert F(".195") - F(".195") ** 3 / 3 - F(".0024") > F(".19")
print("Conditional reciprocal checks pass.")
