"""Exact polynomial checks for PROOF.md. Python 3 standard library.

Expressions are sparse rational polynomials. The ratio and b are independent
symbols. Exponentials and the unevaluated integral are symbols with their
calculus rules supplied explicitly. We check algebra. The calculus rules,
inequalities and dynamical argument are justified in the proof. The rational
polynomial implementation is shared with rate-interval/identities.py.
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
    x,y,z,b,c,g,p,beta,u,v,Q,I,t,ell = map(
        Poly, "x y z b c g p beta u v Q I t ell".split())
    a,k,rho = ell*b,ell*F(1,3),1-p
    A,m = 1+ell,1-a
    jac = [[t+a+b,b*(1-p*beta),-b*rho*beta],[-1,t+p*beta,rho*beta],[0,-g,t+g]]
    eq("characteristic polynomial", determinant(jac),
       t**3+(a+b+g+p*beta)*t**2+((a+b)*g+a*p*beta+b+beta*g)*t+g*(b+a*beta))
    eq("Hurwitz lower bound gap",
       (a+b+g)*(b+beta*g)-g*(b+a*beta),(a+b)*b+b*beta*g+beta*g**2)
    d,C,Cv,Cvv,R,M = map(Poly, "d C Cv Cvv R M".split())
    star = C+beta
    D = 1-beta+d
    delta = d-star
    Y = y-1
    denom = m-ell*C  # m times yhat
    # Differentiate C+beta=d_* after clearing m yhat.
    graph_vel = {"C": denom*Cv, "d": rho*d*denom-p*d*ell*Cv}
    eq("implicit derivative times m yhat",
       (star-d).diff(graph_vel).substitute({"d":star}),
       (denom+p*ell*star)*Cv-rho*denom*star)
    eq("R quotient rule numerator", ell*denom*Cv+ell**2*star*Cv,
       ell*(m+ell*beta)*Cv)
    # R_v = rho R(1+R)/(1+pR). Differentiate (1+pR)C_v=rho d_*.
    eq("second derivative graph numerator",
       (1+p*R)*rho*Cv-p*rho*R*(1+R)*Cv, rho*Cv*(1-p*R**2))
    q = c*Q  # Q=(exp(bc(u-v))-1)/(bc)
    vel = {"x": b*(D*(A-ell*x)-y*x), "y": y*(x-D), "z": z*D*b*q,
           "u": x-D, "v": D*b*q, "C": Cv*D*b*q}
    S = x+b*y
    eq("D S prime", S.diff(vel), b*D*(A-ell*x-y))
    eq("upper comparison slack", (b*A-a*S)-b*(A-ell*x-y), b*m*y)
    e = F(1,4)
    eq("excursion comparison slack", A-ell*x-y-(A-e-ell*(S-b*e)), m*(e-y))
    clipped,eta = map(Poly,["clipped","eta"])
    # clipped=max(pu,-1). The symbolic eta allows both diagonal choices.
    shape = 1+beta*clipped
    eq("D times derivative of S+a Phi", S.diff(vel)+a*shape*vel["u"],
       b*((1-y-ell*beta*clipped)*D+ell*(shape-D)*x))
    # At y=z L0^(42/41), put rootL=L0^(1/41).
    rootL,L0 = map(Poly,["rootL","L0"])
    eq("maximum comparison at the critical point",
       (1+42*z*L0*(rootL-1)-z*L0*rootL),1+z*(41*L0*rootL-42*L0))
    eq("curvature comparison at t=sqrt(p)",
       F('.55')+F('1.35')*t**2-t*(F('1.5')+F('.4')*t**2),
       (1-t)**2*(F('.55')-F('.4')*t))
    q0 = F('.9')
    jnum,jden = q0*rho*F(1,2),1+p*q0
    eq("bound on graph R numerator", q0*jden+jnum,q0*(F('1.5')+F('.4')*p))
    eq("bound on graph R denominator",jden-jnum,F('.55')+F('1.35')*p)

    r = 1+b-S+C-b*k*u
    B = Y+k*u
    J = delta+b*B
    mG = m*Y+ell*C
    H = mG-a*k*u+Cv*q
    force = D*H+k*J
    eq("D u prime", vel["u"], -(r+J))
    dr = r.diff(vel)
    eq("D r prime", dr, b*(D*(H-ell*r)-k*vel["u"]))
    du = {"u":1, "y":y, "d":p*d, "Q":1+b*q}
    dv = {"v":1, "z":z, "d":rho*d, "C":Cv, "Cv":Cvv, "Q":-(1+b*q)}
    # b Psi_v = Cv J + b (ell k + eta) C/c + b I. Its u derivative is b F_v.
    bK = (b*rho*d*(mG+k*(1-a*u))-p*Cv*d+b*(ell*(d-beta)+k-y)*Cv
          +b*(rho*d*Cv+D*Cvv)*q-b*D*Cv*c*(1+b*q))
    eq("signed integral kernel (5)", b*force.diff(dv)-(Cv*J).diff(du), bK)
    eq("diagonal piece of J", J.substitute({"y":z, "u":v, "d":beta*z}),
       b*(z-1+k*v)+beta*z-star)
    # I is the integral of K from v to u. Compare -b D E' before
    # simplification to b^2 D times the claimed right side of (5).
    bqPsi = q*Cv*J+b*(ell*k+eta)*C*Q+b*q*I
    direct = -r*dr-b*force*vel["u"]-b*D*bqPsi
    eq("energy derivative before splitting",
       direct, b*(ell*D-k)*r**2+b*D*J*H+b*k*J**2-b*D*bqPsi)
    U = B*(mG-a*k*u)-(ell*k+eta)*C*Q
    rhs = (b*(ell*D-k)*r**2+b*k*J**2+b**2*D*(U-ell*k*u*delta-q*I)
           +b*D*mG*delta)
    eq("full dissipation (5)", direct, rhs)
    eq("scalar splitting (5)", U.substitute({"Q":M*(u-v)}),
       m*Y**2+k*(m-a)*u*Y-a*k*k*u**2+ell*C*Y+ell*k*M*C*v+ell*k*(1-M)*C*u
       +eta*M*C*(v-u))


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

    # Undo division by Cv in the estimates for K.
    b,s,c,E,Cvv,q,hmin,ell = map(Poly,"b s c E Cvv q hmin ell".split())
    k,a = F(1,3)*ell,b*ell
    beta,star = map(Poly, ["beta","star"])
    D = 1-beta+d
    cvB = rho*d*Cv+D*Cvv
    As = m*(h-yhat)+k*(1-a*s)
    bK = (b*rho*d*As-p*Cv*d
          +b*(ell*(d-beta)+k-h)*Cv+b*cvB*q-b*D*Cv*c*E)
    eq("kernel before (7)", bK,
       b*rho*d*As+Cv*(-b*h+b*k-b*ell*beta+(b*ell-p)*d)+b*cvB*q-b*D*Cv*c*E)
    K0 = m*rho*d*(h-yhat)-Cv*h
    eq("split kernel before (10)", bK-b*(K0+Cv*hmin),
       b*k*(1-a*s)*rho*d+Cv*(b*(ell*(d-beta)+k-hmin)-p*d)+b*cvB*q-b*D*Cv*c*E)
    eq("W_s minus one, times m yhat dstar",
       (m*yhat+p*ell*star)*d-m*yhat*star,
       p*ell*d*star+(d-star)*m*yhat)
    theta,C = map(Poly,["theta","C"])
    # m*(h-yhat)=m*(h-1)+ell*C, and d_s = theta*dstar.
    shifted = m*(h-1)+ell*C+k*(1-a*s)
    sharp = -m-a*h+k*(2-a*s)+2*ell*C
    eq("H sharp in (8)",
       (shifted-h+k+ell*C).substitute({"m":1-a}),
       sharp.substitute({"m":1-a}))
    base = -h+k-ell*beta
    expr = theta*shifted+base+ell*theta*star
    main = shifted+base+ell*star
    eq("smaller theta branch (8)",expr,theta*main+(1-theta)*base)
    eq("larger theta branch (8)",expr,main+(theta-1)*(shifted+ell*star))
    eq("negative s forward comparison",
       (shifted-h+k+ell*beta*(h-1)-ell*C).substitute({"m":1-a}),
       -1+k*(2-a*s)-(ell*beta-a)*(1-h))
    # For (11), X = yhat^(1-p), Z = yhat^p.
    X,Z = map(Poly, ["X","Z"])
    eq("graph tail simplification",
       Z*X*(1+p*R)-Z*(1+p*R*X), Z*(X-1))
    u,t = Poly('u'), Poly('t')
    rho = 1-p
    eq("positive segment expansion (13)",
       (u+t)*(ell*F(1,2)*p*u+F('.50')*rho*(u+t)),
       (ell*F(1,2)*p+F('.50')*rho)*u**2+(ell*F(1,2)*p+rho)*t*u+F('.50')*rho*t**2)
    Y,C,E1,A1 = map(Poly,"Y C E1 A1".split())
    # Verify the Cauchy and square comparisons for variable coefficients.
    weight = Poly("weight")
    eq("Cauchy slack times weight",
       (ell**2+weight)*(weight+E1**2)-weight*(ell+E1)**2,
       (weight-ell*E1)**2)
    eq("final square completion",4*A1*(A1*Y**2-(ell+E1)*C*Y),
       (2*A1*Y-(ell+E1)*C)**2-(ell+E1)**2*C**2)


if __name__ == "__main__":
    check()
    product()
