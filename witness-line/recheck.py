"""Independent rational reconstruction of TRANSITION.md, §§1–3.

Only input is Taprooted's pinned Lean text, parsed as integer chart data.
Uses multivariate polynomials with integer numerators and one denominator.
Run with python3 -I -B recheck.py pinned-source.lean. Python 3.9 or later.
"""
from fractions import Fraction as F
from hashlib import sha256
from math import ceil, factorial, floor, lcm
from pathlib import Path
import re
import sys


if not __debug__:
    raise RuntimeError("Assertions must be enabled")

PIN = "a1068d06904870fb14d74c3111c4a2c57fc0c7313d5c20a466dc4f6a558c09dc"
ORIGIN = (0, 0, 0)
I = range(3)
LATERAL = (1, 2)


class Poly:
    def __init__(self, coeff, den=1):
        assert type(den) is int and den > 0
        self.c = {power: val for power, val in coeff.items() if val}
        self.den = den

    @staticmethod
    def lift(x):
        if isinstance(x, Poly):
            return x
        assert isinstance(x, (int, F))
        return Poly({ORIGIN: x.numerator}, x.denominator)

    def __add__(self, other):
        p = self.lift(other)
        d = lcm(self.den, p.den)
        a, b = d // self.den, d // p.den
        c = {k: a * v for k, v in self.c.items()}
        for k, v in p.c.items():
            c[k] = c.get(k, 0) + b * v
        return Poly(c, d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.c.items()}, self.den)

    def __sub__(self, p):
        return self + (-p)

    def __rsub__(self, p):
        return -self + p

    def __mul__(self, other):
        p = self.lift(other)
        c = {}
        for (i,j,k), a in self.c.items():
            for (l,m,n), b in p.c.items():
                key = i+l, j+m, k+n
                c[key] = c.get(key, 0) + a*b
        return Poly(c, self.den * p.den)

    __rmul__ = __mul__

    def diff(self, axis):
        c = {}
        for mon, a in self.c.items():
            k = mon[axis]
            if k:
                c[mon[:axis] + (k-1,) + mon[axis+1:]] = a*k
        return Poly(c, self.den)

    def side(self, s):
        assert s in (-1, 1)
        c = {}
        for (i,j,k), a in self.c.items():
            key = 0, j, k
            c[key] = c.get(key, 0) + a*(s**i)
        return Poly(c, self.den)

    def middle(self):
        return F(self.c.get(ORIGIN, 0), self.den)

    def norm(self):
        return F(sum(map(abs, self.c.values())), self.den)

    def spread(self):
        return self.norm() - abs(self.middle())

    def bounds(self):
        return self.middle() - self.spread(), self.middle() + self.spread()


def read_data():
    if len(sys.argv) != 2:
        raise SystemExit("Usage: recheck.py pinned-source.lean")
    src = Path(sys.argv[1]).read_bytes()
    assert sha256(src).hexdigest() == PIN
    text = src.decode("utf-8")
    fields = re.findall(r"^def row([0-9]{2}) : Row :=\n(.*?)\n\n", text, re.M | re.S)
    assert len(fields) == 27
    charts = []
    for i, (id_, body) in enumerate(fields):
        assert id_ == "%02d" % i
        ls = body.strip().splitlines()
        assert len(ls) == 13
        h = F(int(re.fullmatch(r"⟨grid ([0-9]+),", ls[0])[1]), 2**48)
        assert h > 0
        parts = []
        for j, line in enumerate(ls[1:]):
            nums = re.fullmatch(r"\s*⟨?dataP \[([0-9, -]+)\]⟩?,?", line)[1]
            arr = list(map(int, nums.split(",")))
            assert len(arr) == (8 if 3 <= j < 9 else 13)
            parts.append(Poly({(k,0,0): v for k, v in enumerate(arr)}, 2**48))
        charts.append((h, parts))
    for i, (_, parts) in enumerate(charts):
        previous = charts[i-1][1]
        for j in range(9):
            assert (parts[j].side(-1) - previous[j].side(1)).norm() == 0
    return charts


def exp_at(t):
    """Horner evaluation of Taylor polynomial, then symmetric geometric tail."""
    assert isinstance(t, F) and abs(t) <= 32
    p = F(1)
    for n in range(160, 0, -1):
        p = 1 + p*t/n
    remainder = abs(t)**161 / factorial(161) / (1 - abs(t)/162)
    grid = 2**140
    return F(floor((p-remainder)*grid), grid), F(ceil((p+remainder)*grid), grid)


g, delta = F(1,640), F(8,10**9)
r, w = F(3,256), F(3,1024)
k1, k2, theta1, theta2 = [F(u,2**18) for u in (15575,40939,2103,5527)]
rho = r*theta1 + w*theta2
m = F(1,128)
gamma_factor = F(21,20)
xi, eta = Poly({(0,1,0):1}), Poly({(0,0,1):1})


def exponential(L, z, q, P, W_arg=None):
    a = L.middle()
    assert z.norm() <= F(1,2)
    initial = max(abs(P.middle() - q*v) for v in exp_at(a))
    defect = (P.diff(0) - L.diff(0)*P).norm()
    central_error = (initial + defect) * 3**ceil(L.spread())
    trial = P * (1 + z + F(1,2)*z*z)
    eps = 2*central_error + P.norm()*z.norm()**3/3
    if W_arg is not None:
        assert W_arg.norm() <= 28
        eps += gamma_factor * delta * W_arg.norm()
    eps_all = [eps]
    for i in LATERAL:
        d = z.diff(i)
        e = (trial.diff(i) - trial*d).norm() + d.norm()*eps
        if W_arg is not None:
            e += gamma_factor * delta * W_arg.diff(i).norm()
        eps_all.append(e)
    return trial, eps_all


def dot(xs, ys):
    return sum(x*y for x, y in zip(xs, ys))


def adjugate(jac):
    def entry(i, j):
        # adj(i,j) is the signed minor deleting row j and column i.
        a, b = [z for z in I if z != j]
        c, d = [z for z in I if z != i]
        return (-1)**(i+j) * (jac[a][c]*jac[b][d] - jac[a][d]*jac[b][c])
    adj = [[entry(i,j) for j in I] for i in I]
    product = [[dot(row,col) for col in zip(*jac)] for row in adj]
    det = product[0][0]
    for i in I:
        for j in I:
            assert (product[i][j] - (det if i == j else 0)).norm() == 0
    ell = abs(det.middle()) - det.spread()
    assert ell > 0
    return [[a.norm()/ell for a in row] for row in adj], ell


def certify(index, h, parts):
    C, U, V = parts[0:3], parts[3:6], parts[6:9]
    Z = [C[i] + r*xi*U[i] + w*eta*V[i] for i in I]
    x, H, y = Z
    (xmin,xmax), (Hmin,Hmax), (ymin,ymax) = [a.bounds() for a in Z]
    assert -32 < xmin <= xmax < 4 and -10 < Hmin <= Hmax < 10 and -24 < ymin <= ymax < -8
    if index == 0:
        assert Hmax < 0 and x.side(-1).bounds()[0] > -1 and x.side(1).bounds()[1] < -1
        crossing = "down"
    else:
        assert xmin > -1 or xmax < -1 or Hmin > 0
        crossing = "above" if xmin > -1 else "below" if xmax < -1 else "H>0"
    jac = [[a.diff(j) for j in I] for a in Z]
    mat, det_bound = adjugate(jac)
    b = (1-rho, h*k1, h*k2)
    p = [1 - theta1*r*xi - theta2*w*eta, -b[1]*xi, -b[2]*eta]
    Px, PH, Py = [dot(row,p) for row in jac]
    E, eE = exponential(C[0],x-C[0],1,parts[9])
    K, eK = exponential(C[2],y-C[2],32768,parts[10])
    L = g*(C[0]-C[2])
    W, eW = exponential(L,g*(x-y)-L,1,parts[11],x-y)
    residual = (Px*(1+m*K)-h*(H-m*E-K),
                PH-h*(1-m*H-(1-m*m)*E),
                Py-128*h*(W-1))

    def basic(j):
        rx, rh, ry = [a.diff(j) if j else a for a in residual]
        return [rx.norm() + h*m*eE[j] + (h + m*Px.norm())*eK[j],
                rh.norm() + h*(1-m*m)*eE[j], ry.norm() + 128*h*eW[j]]

    v = basic(0)
    e = [dot(row,v) for row in mat]
    total = [F(0)]*3
    for j in LATERAL:
        deriv = basic(j)
        deriv[0] += m*Px.diff(j).norm()*eK[0] + v[0]*m*y.diff(j).norm()*(K.norm()+eK[0])
        for a in I:
            total[a] += deriv[a] + e[0]*jac[a][0].diff(j).norm()
    d = [dot(row,total) for row in mat]
    assert 0 <= e[0] < F(4,10**6)*b[0]
    ratios = [e[i]/b[i] for i in I]
    ratios.extend((d[i]+(b[i]+e[i])*(rho+d[0])/(b[0]-e[0]))/b[i] for i in LATERAL)
    assert all(0 <= ratios[i] < F(9,10) and 0 <= ratios[i+2] < F(71,100) for i in LATERAL)
    return ratios, crossing, det_bound


def main():
    print("Taprooted chart data, SHA256",PIN)
    assert exp_at(28*(g+F(1,10**6)))[1] < gamma_factor
    assert exp_at(F(1,2))[1] < 2 and F(5,2) < exp_at(F(1))[0] < exp_at(F(1))[1] < 3
    assert 1-10*m-m*m*3**4 > 0 and F(5,2)**8 > 257
    assert (g-delta,g+delta) == (F("0.001562492"),F("0.001562508"))
    charts = read_data()
    print("27 cyclic seams, 243 polynomial endpoints matched")
    print("row  ceil(10^6 * (e0/b0, e1/b1, e2/b2, D1, D2))  crossing test")
    rows = []
    for i, (h, parts) in enumerate(charts):
        v, way, det = certify(i, h, parts)
        print("%02d"%i,*(str(ceil(a*10**6)).rjust(7) for a in v), way)
        rows.append((v,det))
    print("min determinant lower bound >=",
          F(floor(min(d for _,d in rows)*10**12),10**12))
    for j, values in enumerate(zip(*(v for v,_ in rows))):
        val = max(values)
        print("max", ("e0/b0","e1/b1","e2/b2","D1","D2")[j],
              "row %02d" % values.index(val), "ceiling in millionths", ceil(val*10**6),
              "ceiling in trillionths", ceil(val*10**12))
    T = 256*sum(h for h,_ in charts)
    margin = rho + F(4,10**6)
    lower, upper = T/(1+margin), T/(1-margin)
    assert F("1839.5") < lower < upper < F("1840.2")
    print("exact period enclosure endpoints",lower,upper)
    print("outward rounded in millionths", floor(lower*10**6),ceil(upper*10**6))
    print("PASS")


if __name__ == "__main__":
    main()
