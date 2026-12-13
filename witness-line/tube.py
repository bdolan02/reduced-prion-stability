"""Exact cube tests for TRANSITION.md. Python 3 standard library.

Supply the pinned Taprooted file as data or fetch it from the pinned revision.
Only coefficients are read. No Lean source is executed. The charts, center
approximations, trial velocity form and strategy are due to Taprooted (PR 453).
This implementation estimates multivariate residuals for an interval of gamma.
"""
from fractions import Fraction as F
from hashlib import sha256
from math import ceil, factorial
from pathlib import Path
import re
import sys
from urllib.request import urlopen

if not __debug__:
    raise RuntimeError("Enable assertions")

URL = ("https://raw.githubusercontent.com/Taprooted/left-to-solve-biology/"
       "e2fc29dfea55206ed4139745317676f892623c62/proofs/"
       "prion-general-incidence-global-stability.lean")
DIGEST = "a1068d06904870fb14d74c3111c4a2c57fc0c7313d5c20a466dc4f6a558c09dc"
a, g, radius = F(1, 128), F(1, 640), F(1, 125000000)
r, w = F(3, 256), F(3, 1024)
k1, k2, theta1, theta2 = (F(i, 2**18) for i in (15575, 40939, 2103, 5527))
zero = (0, 0, 0)


class P(dict):
    """Power coefficients in s, xi, eta, in that order."""
    def __init__(self, v=0):
        if isinstance(v, dict):
            super().__init__((t, x) for t, x in v.items() if x)
        else:
            super().__init__({zero: F(v)} if v else {})

    def __add__(self, other):
        d = self.copy()
        for t, v in P(other).items():
            d[t] = d.get(t, 0) + v
        return P(d)

    __radd__ = __add__

    def __neg__(self):
        return P({t: -v for t, v in self.items()})

    def __sub__(self, other):
        return self + (-P(other))

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        d = {}
        other = P(other)
        for (i, j, k), x in self.items():
            for (l, m, n), y in other.items():
                t = (i+l, j+m, k+n)
                d[t] = d.get(t, 0) + x*y
        return P(d)

    __rmul__ = __mul__

    def partial(self, n):
        d = {}
        for t, x in self.items():
            if t[n]:
                powers = list(t)
                powers[n] -= 1
                d[tuple(powers)] = t[n]*x
        return P(d)

    def ds(self):
        return P({(i-1, j, k): i*x for (i, j, k), x in self.items() if i})

    def at(self, s):
        assert all(j == k == 0 for i, j, k in self)
        return sum(x*s**i for (i, j, k), x in self.items())

    def norm(self):
        return sum(map(abs, self.values()), F(0))

    def center(self):
        return self.get(zero, F(0))

    def tail(self):
        return self.norm() - abs(self.center())


def rows():
    if len(sys.argv) == 1:
        with urlopen(URL, timeout=30) as f:
            data = f.read(250000)
    elif len(sys.argv) == 2:
        data = Path(sys.argv[1]).read_bytes()
    else:
        raise SystemExit("Usage: tube.py [pinned-source.lean]")
    assert sha256(data).hexdigest() == DIGEST, "Wrong source"
    print("Taprooted chart data, SHA256", DIGEST)
    chunks = re.split(r"def row(\d\d) : Row :=", data.decode("utf-8"))
    assert chunks[1::2] == ["%02d" % i for i in range(27)]
    for chunk in chunks[2::2]:
        block = chunk.split("\n\n", 1)[0]
        h = F(int(re.match(r"\s*⟨grid (\d+),", block)[1]), 2**48)
        lists = re.findall(r"dataP \[([-0-9, ]+)\]", block)
        assert h > 0 and len(lists) == 12
        ps = [P({(i, 0, 0): F(int(x), 2**48)
                 for i, x in enumerate(row.split(","))}) for row in lists]
        yield h, ps[:3], ps[3:6], ps[6:9], ps[9:]


def cross(A, B):
    return [A[i]*B[j]-A[j]*B[i] for i, j in ((1, 2), (2, 0), (0, 1))]


def dot(A, B):
    assert len(A) == len(B) == 3
    return sum(x*y for x, y in zip(A, B))


def exp_center(t):
    """Dyadic outer enclosure of exp(t) by Taylor series and geometric tail."""
    assert abs(t) <= 32
    v = F(1)
    for n in range(160, 0, -1):
        v = 1 + v*t/n
    err = abs(t)**161/factorial(161)/(1-abs(t)/162)
    q = 2**140
    return F((v-err)*q // 1, q), F(ceil((v+err)*q), q)


def approximate(f, delta, B, m=1):
    lo, hi = exp_center(f.center())
    mismatch = max(abs(B.center()-m*s) for s in (lo, hi))
    central = 3**ceil(f.tail()) * (mismatch+(B.ds()-f.ds()*B).norm())
    d = delta.norm()
    assert d <= F(1, 2)
    D = B*(1+delta+F(1, 2)*delta*delta)
    err = 2*central+B.norm()*d**3/3
    return D, err


def chart(irow, row):
    h, C, U, V, (E0, K0, W0) = row
    xi, eta = P({(0, 1, 0): F(1)}), P({(0, 0, 1): F(1)})
    A, B = [r*u for u in U], [w*v for v in V]
    inc = [u*xi+v*eta for u, v in zip(A, B)]
    Z = [u+v for u, v in zip(C, inc)]
    x, H, y = Z
    for z, lo, hi in zip(Z, (-32, -10, -24), (4, 10, -8)):
        assert lo < z.center()-z.tail() and z.center()+z.tail() < hi
    # One downward crossing of x = -1 with H < 0 per full circuit.
    if irow == 0:
        assert H.center()+H.tail() < 0
        width = r*U[0].norm()+w*V[0].norm()
        assert C[0].at(-1)-width > -1 and C[0].at(1)+width < -1
    else:
        assert abs(x.center()+1) > x.tail() or H.center()-H.tail() > 0
    S = [z.ds() for z in Z]
    adj = [cross(A, B), cross(B, S), cross(S, A)]
    det = dot(S, adj[0])
    lower = abs(det.center())-det.tail()
    assert lower > 0
    p = [1-theta1*r*xi-theta2*w*eta, -h*k1*xi, -h*k2*eta]
    Px, PH, Py = (dot(v, p) for v in zip(S, A, B))
    E, errE = approximate(C[0], inc[0], E0)
    K, errK = approximate(C[2], inc[2], K0, 32768)
    W, errW = approximate(g*(C[0]-C[2]), g*(inc[0]-inc[2]), W0)
    Rx = Px*(1+a*K)-h*(H-a*E-K)
    RH = PH-h*(1-a*H-(1-a*a)*E)
    Ry = Py-128*h*(W-1)
    M = (x-y).norm()
    assert M <= 28
    # True exponential in W may use any gamma in the interval.
    errW += F("1.05")*M*radius
    costs = [Rx.norm()+(h+a*Px.norm())*errK+h*a*errE,
             RH.norm()+h*(1-a*a)*errE, Ry.norm()+128*h*errW]
    budgets = [1-theta1*r-theta2*w, h*k1, h*k2]
    def invert(v):
        return [dot([p.norm() for p in cofactor], v)/lower for cofactor in adj]

    errors = invert(costs)
    ratios = [e/b for e, b in zip(errors, budgets)]
    assert all(0 <= v < 1 for v in ratios)
    sums = [0, 0, 0]
    for n in (1, 2):
        def der(T):
            return T.partial(n).norm()

        def de(T, inc, err):
            return (T.partial(n)-inc.partial(n)*T).norm()+der(inc)*err

        eE, eK = de(E, x, errE), de(K, y, errK)
        eW = de(W, g*(x-y), errW)+radius*der(x-y)*F("1.05")
        dcosts = [der(Rx)+a*der(Px)*errK+(h+a*Px.norm())*eK+h*a*eE
                  +costs[0]*a*der(y)*(K.norm()+errK),
                  der(RH)+h*(1-a*a)*eE, der(Ry)+128*h*eW]
        change = invert([d+der(t)*errors[0] for d, t in zip(dcosts, S)])
        sums = [u+v for u, v in zip(sums, change)]

    # Derivative of the transverse speed divided by the phase speed.
    den = budgets[0]-errors[0]
    ratios.extend((sums[i]+(budgets[i]+errors[i])*(theta1*r+theta2*w+sums[0])/den)
                  /budgets[i] for i in (1, 2))
    assert max(ratios[3:]) < F(".71")
    assert ratios[0] < F(4, 10**6)
    assert max(ratios[1:3]) < F(".90")
    return [ceil(10**6*t) for t in ratios]


def main():
    table = list(rows())
    for i, row in enumerate(table):
        for left, right in zip(table[i-1][1:4], row[1:4]):
            assert all(x.at(1) == y.at(-1) for x, y in zip(left, right))
    print("All 27 seams agree, including the last to first")
    print("gamma center", g, "radius", radius)
    assert 0 < radius <= F(1, 10**6) < g and exp_center((g+F(1, 10**6))*28)[1] < F("1.05")
    print("Upper bounds in millionths")
    print("chart   s   xi   eta   Dxi   Deta")
    for i, row in enumerate(table):
        results = chart(i, row)
        print("%02d" % i, *results)
    offset = theta1*r+theta2*w+F(4, 10**6)
    nominal = 256*sum(row[0] for row in table)
    assert F("1839.5") < nominal/(1+offset) < nominal/(1-offset) < F("1840.2")
    print("PASS 81 speed and face bounds and 54 derivative bounds")
    print("PASS one downward crossing with H < 0 and 1839.5 < least period < 1840.2")


if __name__ == "__main__":
    main()
