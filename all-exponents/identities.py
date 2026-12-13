"""Exact polynomial checks for PROOF.md. Python 3 standard library.

Expressions are sparse rational polynomials. Rate parameters are independent
symbols. Exponentials and the unevaluated integral are symbols with their
calculus rules supplied explicitly. We check algebra. The calculus rules,
inequalities and dynamical argument are justified in the proof. The rational
polynomial implementation is shared with positive-exponent/identities.py.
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
    eq("signed integral kernel (3)", b*force.diff(dv)-(Cv*J).diff(du), bK)
    eq("diagonal piece of J",
       J.substitute({"y":z, "u":v, "d":k*z}),
       b*(z-1+k*v)+k*z-star)
    # I is the integral of K from v to u. Compare -b D E' before
    # simplification to b^2 D times the claimed right side of (3).
    bqPsi = q*Cv*J+b*k*C*Q+b*q*I
    direct = -r*dr-b*force*vel["u"]-b*D*bqPsi
    eq("energy derivative before splitting",
       direct, b*(D-k)*r**2+b*D*J*H+b*k*J**2-b*D*bqPsi)
    U = B*(mG-b*k*u)-k*C*Q
    rhs = b*(D-k)*r**2+b*k*J**2+b**2*D*(U-k*u*delta-q*I)+b*D*mG*delta
    eq("full dissipation (3)", direct, rhs)
    eq("scalar splitting (3)", B*(mG-b*k*u)-k*C*(u-v)*M,
       m*Y**2+k*(m-b)*u*Y-b*k*k*u**2+C*Y+k*M*C*v+k*(1-M)*C*u)


def product():
    p,m,h,yhat,Cv,R,delta,d,rho = map(Poly,"p m h yhat Cv R delta d rho".split())
    G=h-yhat
    eq("K0 decomposition after rho dstar substitution",
       m*(rho*delta+(1+p*R)*Cv)*G-Cv*h+Cv*yhat,
       m*rho*delta*G+(m-1+m*p*R)*Cv*G)
    eq("derivative of product",(delta*G).diff({"delta":p*d,"h":h}),
       delta*h+p*d*G)
    A = Poly("A")
    eq("comparison slack",
       m*rho*A*(delta*h+p*d*G)-m*rho*delta*G-(m-1+m*p*R)*Cv*G,
       m*rho*delta*((A-1)*h+yhat)+(1-m)*Cv*G+m*p*(rho*A*d-R*Cv)*G)

    # Verify both signed expressions before the nonpositive terms are
    # discarded. W = rho d/Cv is used by multiplying back by Cv.
    b,s,c,E,Cvv,q,hmin = map(Poly,"b s c E Cvv q hmin".split())
    k = F(1,2)
    star = m*(1-yhat)+k
    D = k+d
    cvB = rho*d*Cv+D*Cvv
    A0 = m*(h-1)+star-k*b*s
    bK = (b*rho*d*(m*(h-yhat)+k*(1-b*s))-p*Cv*d
          +b*(d-k-h)*Cv+b*cvB*q-b*D*Cv*c*E)
    eq("below the diagonal before (5)",
       bK, b*rho*d*A0+Cv*(-b*h-b*k+(b-p)*d)+b*cvB*q-b*D*Cv*c*E)
    K0 = m*rho*d*(h-yhat)-Cv*h
    eq("above the diagonal before (8)",
       bK-b*(K0+Cv*hmin),
       b*k*(1-b*s)*rho*d+Cv*(b*(d-k-hmin)-p*d)+b*cvB*q-b*D*Cv*c*E)
    u,t = Poly('u'),Poly('t')
    eq("positive segment expansion",
       (u+t)*(F('.494')*u**2+F('.42')*rho*t*u),
       F('.494')*u**3+(F('.494')+F('.42')*rho)*t*u**2+F('.42')*rho*t**2*u)
    Y,C = Poly('Y'),Poly('C')
    a,d = F('.748'),F('1.288')
    eq("final square completion",
       4*a*(a*Y**2-d*C*Y), (2*a*Y-d*C)**2-d*d*C**2)


if __name__ == "__main__":
    check()
    product()
