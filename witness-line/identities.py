"""Exact polynomial checks for STABILITY.md and TRANSITION.md. Python 3 standard library.

Expressions are sparse rational polynomials. Parameters are independent
symbols. Exponentials and the unevaluated integral are symbols with their
calculus rules supplied explicitly. We check algebra. The calculus rules,
inequalities and dynamical argument are justified in the proof. The rational
polynomial implementation is shared with saturation-interval/identities.py.
"""

from fractions import Fraction as F
from itertools import permutations

if not __debug__:
    raise RuntimeError("Enable assertions")


class Poly(dict):
    def __init__(self, value=0):
        if isinstance(value, dict):
            super().__init__((k, v) for k, v in value.items() if v)
        elif isinstance(value, str):
            super().__init__({(value,): F(1)})
        else:
            super().__init__({(): F(value)} if value else {})

    def __add__(self, other):
        d = self.copy()
        for key, val in Poly(other).items():
            d[key] = d.get(key, 0) + val
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return Poly(other) + (-self)

    def __mul__(self, other):
        d = {}
        other = Poly(other)
        for a, x in self.items():
            for b, y in other.items():
                key = tuple(sorted(a + b))
                d[key] = d.get(key, 0) + x*y
        return Poly(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert type(n) is int and n >= 0
        value = Poly(1)
        for _ in range(n):
            value *= self
        return value

    def substitute(self, values):
        ans = Poly()
        for mon, coef in self.items():
            term = Poly(coef)
            for symbol in mon:
                term *= values.get(symbol, Poly(symbol))
            ans += term
        return ans

    def diff(self, velocities):
        ans = Poly()
        for mon, coef in self.items():
            for i, name in enumerate(mon):
                if name in velocities:
                    ans += Poly({mon[:i] + mon[i+1:]: coef}) * velocities[name]
        return ans


def eq(name, lhs, rhs):
    diff = Poly(lhs) - rhs
    assert not diff, (name, diff)
    print("PASS", name, "expanded terms", len(Poly(lhs)))


def determinant(m):
    ans = Poly()
    for perm in permutations(range(len(m))):
        term = Poly(1)
        for i, col in enumerate(perm):
            term *= m[i][col]
            for c in perm[:i]:
                if c > col:
                    term = -term
        ans += term
    return ans


def system():
    x,y,z,b,g,beta,t,a,W = map(Poly, "x y z b g beta t a W".split())
    D = 1+beta*(z-1)
    # Log derivatives divided by gamma or added, with denominators cleared.
    eq("D times log y derivative", x-D*W+D*(W-1), x-D)
    eq("D times S derivative", D*(a+b-a*x)-b*y*x+b*y*(x-D),
       D*(a+b-a*x-b*y))
    eq("D times derivative of S+a*u",D*(a+b-a*x-b*y)+a*(x-D),
       b*D*(1-y)-a*(D-1)*x)
    jac = [[t+a+b,b,-b*beta],[-1,t,beta],[0,-g,t+g]]
    A1,A2,A3 = a+b+g,(a+b)*g+b+beta*g,g*(b+a*beta)
    eq("characteristic polynomial",determinant(jac),
       t**3+A1*t**2+A2*t+A3)
    eq("Hurwitz difference", A1*A2-A3,
       A1*(a+b)*g+(a+b)*b+b*beta*g+beta*g**2)
    m,H,E,K = map(Poly,"m H E K".split())
    L = 1+m*H-m**2*E  # tau*V
    den = 1+m*K
    eq("rescaled x numerator",L-den,m*(H-m*E-K))
    eq("rescaled H after multiplying by 1+m*K",
       (2-L)*den-L*E+E*(L-den), (1-m*H-(1-m**2)*E)*den)
    eq("rescaled log W numerator after dividing by gamma",
       L-den-den*(W-1),L-den*W)


def energy():
    # Adapted from simultaneous/history/identity.py. Q=q/c and I=int_v^u L.
    ell,b,c,u,v,x,y,d,D,Q,I,eps = map(
        Poly, "ell b c u v x y d D Q I eps".split())
    kap = ell-eps
    a,C,k,q = b*ell,D-1,kap*D,c*Q
    G,T = y-1+ell*C,u*(y-1)+ell*C*v
    B = G+k*u
    R = 1-b*(ell+kap*u)
    r = D-x-b*B
    H = G-a*B+d*R*q
    f = D*H+b*k*B
    eq("potential partial u",f,D*(G-b*eps*B+d*R*q))
    eq("mixed cost",B*G,G**2+k*T+ell*k*C*(u-v))
    drift = {"u":x-D, "v":D*b*q, "y":y*(x-D), "D":d*D*b*q,
             "x":b*(D*(1+ell-ell*x)-y*x)}
    eq("D times r derivative",r.diff(drift),b*(D*(H-ell*r)-k*(x-D)))
    du = {"u":1,"y":y}
    dv = {"v":1,"D":d,"d":d,"Q":-(1+b*q)}
    eq("B partial u",B.diff(du),y+k)
    eq("B partial v",B.diff(dv),d*(ell+kap*u))
    L0 = -(1-eps)+(ell+eps)*C
    L0 += b*(kap*(2+u)*y+(2*kap-ell)*(ell*C-1)+(2*kap-ell)*D*(ell+2*kap*u))
    L = L0+R*((d+D)*q-D*c*(1+b*q))
    eq("kernel in equation (5)",f.diff(dv)-(d*R*B).diff(du),d*L)
    raw = -r*r.diff(drift)-b*f*(x-D)-b**2*D*(d*q*(R*B+I)+ell*k*C*Q)
    rhs = eps*r**2+b*(G**2+k*T-b*eps*B**2-ell*k*C*(Q-u+v)-d*q*I)
    eq("negative energy derivative times b*D in equation (6)",raw,D*b*rhs)


if __name__ == "__main__":
    system()
    energy()
