"""Exact polynomial checks for PROOF.md. Python 3 standard library.

Expressions are sparse rational polynomials. Rate parameters are independent
symbols. Exponentials and the unevaluated integral are symbols with their
calculus rules supplied explicitly. We check algebra. The calculus rules,
inequalities and dynamical argument are justified in the proof. The rational
polynomial implementation is shared with equal-rates/identities.py.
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
    x,y,z,b,c,g,beta,u,v,Q,I,t,lam = map(Poly, "x y z b c g beta u v Q I t lam".split())
    a = b*lam
    A = 1+lam
    jac = [[t+a+b, b, -b*beta], [-1,t,beta], [0,-g,t+g]]
    eq("characteristic polynomial", determinant(jac),
       t**3+(a+b+g)*t**2+((a+b)*g+b+beta*g)*t+g*(a*beta+b))
    eq("zero saturation times x",
       (x-1)*(A-lam*x-y*x)+x*(y-1)*(x-1), -A*(x-1)**2)
    d = beta*z
    C = d-beta
    D = 1+C
    K = lam*D
    Y = y-1
    G = Y+lam*C
    T = u*Y+lam*C*v
    B = G+K*u
    R = 1-a*(1+u)
    S = x+b*y
    r = D-x-b*B
    # Q = q/c. Differentiate with D times the full velocity.
    q = c*Q
    vel = {"x": b*(D*(A-lam*x)-y*x), "y": y*(x-D), "z": z*D*b*q,
           "u": x-D, "v": D*b*q}
    eq("D S prime", S.diff(vel), b*D*(A-lam*x-y))
    eq("D times the derivative of S+a u",
       (S+a*u).diff(vel), b*(D*(1-y)+lam*x*(1-D)))
    L,m,n = map(Poly,"L m n".split())
    # m=sqrt(y), n=sqrt(z), L=H'(z).
    eq("square in the upper estimate on z",
       2*L*(m*n-n*n)+1-m*m,
       -(m-L*n)**2+1-n*n+(L-1)**2*n*n)
    e = Poly("eta")
    eq("low excursion remainder, eta = 1/4",
       (A-lam*x-y)-(A-e-lam*(S-b*e)), (1-a)*(e-y))
    eq("shift defined in two ways",r,D*R-S+a+b)
    dr = r.diff(vel)
    eq("D r prime", dr, b*D*(G+R*d*q))

    # Differentiate with respect to u and v, including Q=(e^(bcw)-1)/(bc).
    du = {"u":1, "y":y, "Q":1+b*q}
    dv = {"v":1, "z":z, "Q":-(1+b*q)}
    F0 = D*(G+R*d*q)
    kernel = ((1+a)*(lam*C-1) + a*K*(1+2*u) + a*(2+u)*y
              +R*((d+D)*q-D*c*(1+b*q)))
    eq("integral kernel (6)", F0.diff(dv)-(d*R*B).diff(du), d*kernel)
    eq("logarithmic splitting", u*G,T+lam*C*(u-v))
    # I denotes the integral of the kernel from v to u.
    # Partial derivative W_v from the diagonal formula, multiplied by q.
    qWv = q*d*(R*B+I)+Q*lam*K*C
    # Multiply (7) by b^2 D before comparison.
    direct = -r*dr-b*F0*vel["u"]-b**2*D*qWv
    proposed = b**2*D*(G**2+K*T-lam*K*C*(Q-u+v)-d*q*I)
    eq("dissipation (7)",direct,proposed)
    eq("independence of x",direct.diff({"x":1}),0)

    yg,zg,h,hp,lx = map(Poly, "yg zg h hp lx".split())
    X = 1-x
    U = (1-D)*(1-zg)
    J = 1-yg+h*(y-D)
    de = (yg-1)*(x-D)+(D-1)*(yg-zg)
    eq("D E0 prime", de, X*(1-yg)-U)
    dx = (x-1)*(D*(A-lam*x)-y*x)
    eq("x D times entropy derivative", dx, x*X*(y-D)-A*D*X**2)
    eq("b x D times (13)", b*(x*de+h*dx)+x*(x-D)*y*hp*lx,
       b*x*(-U+X*J)-A*b*D*h*X**2+x*(x-D)*y*hp*lx)
    eq("x below D",x*X*(1-D)-D*X**2,-X*(D-x))
    eq("1/6 overlap, t = sqrt(x)", 504*(F(1,6)*(1+F(3,4)*(1-t**2))-(t-t**2)),
       (21*t-12)**2+3)
    Z,j,f = map(Poly, "Z j f".split())
    eq("x at least one",Z**2+(1+Z)*(j**2-j*Z),
       (1-j)*(Z**2-j*Z+j**2)+j**3)
    eq("filter residual derivative times lambda",
       lam*b*(A-lam*S)+lam*b*(a-1)*y-(a-1)*a*(y-f),
       -a*(lam*S-A-(a-1)*f))
    eq("filter identity",lam*S-A-(a-1)*f,
       lam*(x-1+b*(y-1))-(a-1)*(f-1))


if __name__ == "__main__":
    check()
