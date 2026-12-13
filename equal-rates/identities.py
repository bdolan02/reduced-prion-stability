"""Exact polynomial checks for PROOF.md. Python 3 standard library.

Expressions are sparse rational polynomials. Rate parameters are independent
symbols. Exponentials and the unevaluated integral are symbols with their
calculus rules supplied explicitly. The checks certify algebra, not the
calculus rules, analytic inequalities or dynamical argument.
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


def check():
    x,y,z,b,c,g,beta,u,v,Q,I,t = map(Poly, "x y z b c g beta u v Q I t".split())
    j = [[t+2*b, b, -b*beta], [-1, t, beta], [0, -g, t+g]]
    eq("characteristic polynomial", determinant(j),
       t**3+(2*b+g)*t**2+(2*b*g+b+beta*g)*t+b*g*(1+beta))
    eq("zero saturation after multiplying by x",
       (x-1)*(2-x-y*x) + x*(y-1)*(x-1), -2*(x-1)**2)

    # Q = q/c, I = integral of L from v to u. D is introduced as 1+C.
    d = beta*z
    C = d-beta
    D = 1+C
    K = F(1,2)*D
    Y = y-1
    G = Y+C
    T = u*Y+C*v
    B = G+K*u
    R = 1-b*(1+F(1,2)*u)
    r = D-x-b*B
    q = c*Q
    # Coordinates (u,v) are varied independently. y=e^u, z=e^v.
    du = {"u": 1, "y": y, "Q": 1+b*q}
    dv = {"v": 1, "z": z, "Q": -(1+b*q)}
    eq("B_u", B.diff(du), y+K)
    eq("B_v", B.diff(dv), d*(1+F(1,2)*u))

    # D times the full vector field. This clears the only state denominator.
    vel = {"x": b*(D*(2-x)-y*x), "y": y*(x-D), "z": z*D*b*q,
           "u": x-D, "v": D*b*q}
    S = x+b*y
    eq("D S prime", S.diff(vel), b*D*(2-x-y))
    eq("upper estimate for D times the z combination",
       D*c*b*(y-z) + c*S.diff(vel) + c*b*vel["u"],
       c*b*(D*(1-z)+x*(1-D)))
    dr = r.diff(vel)
    eq("D r prime", dr, b*(D*(G-b*B+R*d*q-r)-K*(x-D)))

    F0 = D*(G-F(1,2)*b*B+R*d*q)
    L = F(3,2)*D-2+b*(1+F(1,2)*u)*y+R*((d+D)*q-D*c*(1+b*q))
    eq("kernel (5)", F0.diff(dv)-(d*R*B).diff(du), d*L)
    # Substitute W_v=d R B + K C/c + d I. Multiply (4) by b^2 D.
    direct = -r*dr-b*F0*vel["u"]-b**2*D*(q*d*(R*B+I)+Q*K*C)
    target = b*D*(F(1,2)*r**2 +
                b*(G**2+K*T-F(1,2)*b*B**2-K*C*(Q-u+v)-d*q*I))
    eq("scaled dissipation (4)", direct, target)
    # Auxiliary variables yg = y^gamma, zg = z^gamma.
    yg,zg,H,Hp,Lx = map(Poly, "yg zg H Hp Lx".split())
    X = 1-x
    A = (1-D)*(1-zg)
    J = 1-yg+H*(y-D)
    de = (yg-1)*(x-D)+(D-1)*(yg-zg)
    eq("D E0 prime", de, X*(1-yg)-A)
    dx = (x-1)*(D*(2-x)-y*x)
    eq("x D times entropy derivative", dx, x*X*(y-D)-2*D*X**2)
    eq("b x D times (14)", b*(x*de+H*dx)+x*(x-D)*y*Hp*Lx,
       b*x*(-A+X*J)-2*b*D*H*X**2+x*(x-D)*y*Hp*Lx)
    eq("x below D", x*X*(1-D)-D*X**2, -X*(D-x))
    eq("3/20 square completion", 340*(F(3,20)*(2-t**2)-(t-t**2)),
       (17*t-10)**2+2)
    Z,h,f = map(Poly, "Z h f".split())
    eq("upper side", Z**2 + (1+Z)*(h**2-h*Z),
       (1-h)*(Z**2-h*Z+h**2)+h**3)
    eq("complete trajectory filter",
       b*(2-S)+b*(b-1)*y-(b-1)*b*(y-f), -b*(S-2-(b-1)*f))


if __name__ == "__main__":
    check()
