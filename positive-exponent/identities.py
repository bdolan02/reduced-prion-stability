"""Exact polynomial checks for PROOF.md. Python 3 standard library.

Expressions are sparse rational polynomials. Rate parameters are independent
symbols. Exponentials and the unevaluated integral are symbols with their
calculus rules supplied explicitly. We check algebra. The calculus rules,
inequalities and dynamical argument are justified in the proof. The rational
polynomial implementation is shared with unequal-rates/identities.py.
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


def check():
    x,y,z,b,c,g,p,beta,u,v,Q,I,t = map(Poly, "x y z b c g p beta u v Q I t".split())
    rho, k, m = 1-p, F(1,2), 1-b
    jac = [[t+2*b,b*(1-p*beta),-b*rho*beta],[-1,t+p*beta,rho*beta],[0,-g,t+g]]
    eq("characteristic polynomial", determinant(jac),
       t**3+(2*b+g+p*beta)*t**2+(2*b*g+b*p*beta+b+beta*g)*t+b*g*(1+beta))
    eq("Hurwitz lower bound gap",
       (2*b+g)*(b+beta*g)-b*g*(1+beta),2*b**2+b*beta*g+beta*g**2)
    eq("large b overlap at t=sqrt(x)",
       340*(F(3,20)*(2-t**2)-(t-t**2)), (17*t-10)**2+2)

    d,C,Cv,Cvv,R,M = map(Poly, "d C Cv Cvv R M".split())
    star = C+k
    D = k+d
    delta = d-star
    Y = y-1
    # Differentiate C+1/2=d_* with yhat=(m-C)/m.
    # d_v = rho d - p d C_v / (m-C) at y=yhat.
    graph_vel = {"C": (m-C)*Cv, "d": rho*d*(m-C)-p*d*Cv}
    eq("graph differentiated with factor m-C",
       (star-d).diff(graph_vel).substitute({"d":star}),
       (m-C)*(Cv-star*rho)+p*star*Cv)
    # Clear the denominator in C_v = rho d_* / (1+pR).
    # From d_*=1/2+C and m yhat=m-C, R=d_* /(m-C).
    eq("implicit graph derivative, times m yhat",
       (m-C)*(Cv-star*rho)+p*star*Cv, (m-C+p*star)*Cv-rho*(m-C)*star)
    eq("R quotient rule numerator", (m-C)*Cv+star*Cv, (m+k)*Cv)
    # R_v = (1+R) C_v/(m-C) = rho R(1+R)/(1+pR).
    # Differentiate (1+pR)C_v=rho d_* and clear 1+pR.
    eq("second derivative graph numerator",
       (1+p*R)*rho*Cv-p*rho*R*(1+R)*Cv, rho*Cv*(1-p*R**2))
    q = c*Q  # Q=(exp(bc(u-v))-1)/(bc)
    vel = {"x": b*(D*(2-x)-y*x), "y": y*(x-D), "z": z*D*b*q,
           "u": x-D, "v": D*b*q, "C": Cv*D*b*q}
    S = x+b*y
    eq("D S prime", S.diff(vel), b*D*(2-x-y))
    e = F(1,4)
    eq("excursion comparison slack", (2-x-y)-(2-e-(S-b*e)), m*(e-y))
    meanx,meany = map(Poly, ["meanx","meany"])
    eq("integrated S identity",
       c*(S-meanx-b*meany)+meanx+meany, c*S+(1-c)*meanx+(1-b*c)*meany)

    r = 1+b-S+C-b*k*u
    B = Y+k*u
    J = delta+b*B
    mG = m*Y+C
    H = mG-b*k*u+Cv*q
    force = D*H+k*J
    eq("D u prime", vel["u"], -(r+J))
    dr = r.diff(vel)
    eq("D r prime", dr, b*(D*(H-r)-k*vel["u"]))
    du = {"u":1, "y":y, "d":p*d, "Q":1+b*q}
    dv = {"v":1, "z":z, "d":rho*d, "C":Cv, "Cv":Cvv, "Q":-(1+b*q)}
    # b Psi_v is Cv J + b k C/c + b I. Its u derivative must be b F_v.
    bK = (b*rho*d*(mG+k*(1-b*u))-p*Cv*d+b*(d-k-y)*Cv
          +b*(rho*d*Cv+D*Cvv)*q-b*D*Cv*c*(1+b*q))
    eq("signed integral kernel (6)", b*force.diff(dv)-(Cv*J).diff(du), bK)
    eq("diagonal piece of J",
       J.substitute({"y":z, "u":v, "d":k*z}),
       b*(z-1+k*v)+k*z-star)
    # I is the integral of K from v to u. Compare -b D E' before
    # simplification to b^2 D times the claimed right side of (6).
    bqPsi = q*Cv*J+b*k*C*Q+b*q*I
    direct = -r*dr-b*force*vel["u"]-b*D*bqPsi
    eq("energy derivative before splitting",
       direct, b*(D-k)*r**2+b*D*J*H+b*k*J**2-b*D*bqPsi)
    U = B*(mG-b*k*u)-k*C*Q
    rhs = b*(D-k)*r**2+b*k*J**2+b**2*D*(U-k*u*delta-q*I)+b*D*mG*delta
    eq("full dissipation (6)", direct, rhs)
    eq("scalar splitting (7)", B*(mG-b*k*u)-k*C*(u-v)*M,
       m*Y**2+k*(m-b)*u*Y-b*k*k*u**2+C*Y+k*M*C*v+k*(1-M)*C*u)
    # Remove mG and the last nonpositive exponential from K, replace
    # Cvv by rho Cv, and collect the terms from q. Times b.
    eq("above diagonal residual collection",
       -p*Cv*d+b*(d-k-y)*Cv+b*(rho*d*Cv+D*rho*Cv)*q,
       Cv*(-b*(k+y)-(p-2*rho*b*q-b)*d+b*rho*q*k))
    eq("cubic comparison",4*(x**3+y**3)-(x+y)**3,3*(x+y)*(x-y)**2)
    eq("square in the final mixed term",
       (2*x*delta-C)**2-C**2, 4*x*(x*delta**2-C*delta))


if __name__ == "__main__":
    check()
