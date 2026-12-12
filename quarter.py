"""Exact bivariate polynomial certificate. Run with python3 -I -B quarter.py."""
from functools import reduce
from operator import mul


class Poly(dict):
    """Integer coefficients keyed by a pair of nonnegative exponents."""

    def __init__(self, terms=0):
        if isinstance(terms, int):
            terms = {(0, 0): terms}
        super().__init__({key: value for key, value in terms.items() if value})

    def __add__(self, other):
        out = dict(self)
        for key, value in Poly(other).items():
            out[key] = out.get(key, 0) + value
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({key: -value for key, value in self.items()})

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        out = {}
        right = Poly(other)
        for (i, j), u in self.items():
            for (k, l), v in right.items():
                ij = (i+k, j+l)
                out[ij] = out.get(ij, 0) + u*v
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        return reduce(mul, [self]*n, Poly(1))

    def __call__(self, t, v):
        return sum(c*t**i*v**j for (i, j), c in self.items())


x = Poly({(1, 0): 1})
y = Poly({(0, 1): 1})
s, r = x-1, y-1
Y, H = x**4-1, y**4-1
A = 27*(H+2)
B = 9*(4*s-(3*H+2)*Y)
C = 4*(Y+s)*Y+20*H*Y-28*H*s+48*H*r

# Both sides have degree at most two in the filter coordinate.
for f in (-1, 0, 1):
    raw = 4*(Y+s)*(Y+9*f+5*H)+27*(H+2)*f*(f-Y)-48*H*(x-y)
    assert raw == A*f**2+B*f+C

P = (20*Y**2+80*Y*s-48*s**2
     +H*((H+2)*(80*Y-112*s)-(27*H+20)*Y**2+88*Y*s)+192*H*(H+2)*r)
w = 20*(H+2)+12*s-(11*H+10)*Y
Q = 10*(H+2)*(Y**2-5*Y+10)+120*s-84*H*s+144*H*r
assert 27*P == 4*A*C-B**2
assert 27*w == 2*A*(10-Y)+9*B
assert 27*Q == A*(10-Y)**2+9*B*(10-Y)+81*C
assert (11*H+10)*(52*(H+2)-(27*H+20)*Y+88*s) == (
    (27*H+20)*w+(32*H+120)*(H+2)+(644*H+640)*s)
assert Q == 20*(Y**2-5*Y+10)+120*s+H*(10*(Y-3)**2+10*x**4-84*s+144*r)
assert 27*x**4-256*s == (3*x-4)**2*(3*x**2+8*x+16)
print("All quadratic identities and multiplier identities passed.")


def certify(label, polynomial, m, n, radial, unbounded):
    # Coefficients of u^i (1-u)^(m-i) times z^j (1-z)^(n-j).
    # For unbounded z the second basis is simply z^j.
    assert all(0 <= i <= m and 0 <= j <= n for i, j in polynomial)
    ux = [x**i*(1+x)**(m-i) for i in range(m+1)]
    uz = [y**j if unbounded else y**j*(1+y)**(n-j) for j in range(n+1)]
    coefficients = sum(c*ux[i]*uz[j] for (i, j), c in polynomial.items())
    for i in range(m+1):
        for j in range(n+1):
            c = coefficients.get((i, j), 0)
            positive = (i >= 2) if radial else (i+j >= 2)
            assert isinstance(c, int)
            assert (c > 0 if positive else c == 0), (label, i, j, c)
    # Verify reconstruction directly in the original variables, including endpoints.
    bx = [x**i*(1-x)**(m-i) for i in range(m+1)]
    bz = [y**j if unbounded else y**j*(1-y)**(n-j) for j in range(n+1)]
    assert polynomial == sum(c*bx[i]*bz[j] for (i, j), c in coefficients.items())
    print(label, "degrees", m, n, "positive", len(coefficients),
          "zero", (m+1)*(n+1)-len(coefficients), "min positive", min(coefficients.values()))


certify("low-low", P(1-x, 1-y), 8, 12, False, False)
certify("low-high inner", P(1-x, 1+x*y), 16, 9, True, False)
certify("low-high outer", P(1-x, 1+x+y), 16, 9, False, True)
certify("high-low inner", P(1+x*y, 1-x), 16, 8, True, False)
certify("high-low middle", P(1+x*(1+y), 1-x), 16, 8, True, False)
certify("high-low outer", P(1+2*x+y, 1-x), 16, 8, False, True)


# Stronger drift on t >= v >= 1. Here x=t and y=v in the polynomials.
# Scale by v^3 to eliminate its denominator. The linear and leading terms
# in the filter coordinate are unchanged in the unscaled quadratic.
C4 = y**3*C - 48*H*(x**4 - x*y**3)
R4 = 4*A*C4 - y**3*B**2
L4 = 81*C4 + y**3*(9*B*(10-Y) + A*(10-Y)**2)
assert C4 == y**3*(4*(Y+s)*Y+20*H*(Y+s))-48*H*(x**4-y**4)
assert R4 == 27*y**3*P-192*A*H*(x**4-x*y**3)
assert L4 == 27*y**3*Q-81*48*H*(x**4-x*y**3)
R4, L4, minus_w = (f(1+x, 1+x*y) for f in (R4, L4, -w))


def radial(label, f, s0, s1, sz, z0, z1, zz):
    """Use s in [s0/sz,s1/sz], z in [z0/zz,z1/zz]. None means unbounded."""
    m = max(i for i, j in f)
    n = max(j for i, j in f)
    bounded = s1 is not None
    assert 0 <= s0 and (not bounded or s0 < s1) and sz > 0
    assert 0 <= z0 < z1 <= zz
    # s=(s0+ds*x)/sz, z=(z0+dz*y)/zz, scaled by sz^m zz^n.
    ds = s1-s0 if bounded else sz
    scaled = Poly({(i, j): c*sz**(m-i)*zz**(n-j) for (i, j), c in f.items()})
    chart = scaled(s0+ds*x, z0+(z1-z0)*y)
    # Use the ordinary power basis for the unbounded coordinate.
    sx = [x**i*(1+x)**(m-i) if bounded else x**i for i in range(m+1)]
    sy = [y**j*(1+y)**(n-j) for j in range(n+1)]
    coeff = sum(c*sx[i]*sy[j] for (i, j), c in chart.items())
    assert all(isinstance(c, int) and c > 0 for c in coeff.values())
    # For s starting at zero require positivity for s>0. Otherwise include s=s0/sz.
    for j in (0, n):
        if s0:
            assert (0, j) in coeff
        if bounded:
            assert (m, j) in coeff
    assert s0 or bounded
    bx = [x**i*(1-x)**(m-i) if bounded else x**i for i in range(m+1)]
    by = [y**j*(1-y)**(n-j) for j in range(n+1)]
    assert chart == sum(c*bx[i]*by[j] for (i, j), c in coeff.items())
    print(label, "degrees", m, n, "positive", len(coeff),
          "zero", (m+1)*(n+1)-len(coeff))


# Each row covers s >= 0. The three angular intervals cover 0 <= z <= 1.
for start, end, switch in ((0, 1, 55), (1, 2, 46), (2, 4, 46)):
    band = f"z=[{start}/4,{end}/4]"
    radial(band+" R4", R4, 0, switch, 100, start, end, 4)
    radial(band+" -w", minus_w, switch, None, 100, start, end, 4)
    if start == 1:
        radial(band+" L4 inner", L4, switch, 50, 100, start, end, 4)
        radial(band+" L4 outer", L4, 50, None, 100, start, end, 4)
    else:
        radial(band+" L4", L4, switch, None, 100, start, end, 4)
