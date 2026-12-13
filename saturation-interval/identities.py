"""Exact polynomial checks for PROOF.md. Python 3 standard library.

Expressions are sparse rational polynomials. ell, b and beta are independent
symbols. Exponentials and the unevaluated integral are symbols with their
calculus rules supplied explicitly. We check algebra. The calculus rules,
inequalities and dynamical argument are justified in the proof. The rational
polynomial implementation is shared with full-saturation/identities.py.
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
    x,y,z,b,c,g,p,beta,u,v,Q,I,t,ell = map(
        Poly, "x y z b c g p beta u v Q I t ell".split())
    a,rho = ell*b,1-p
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
    denom = 1-ell*C
    # Differentiate C+beta=d_* after clearing w.
    graph_vel = {"C": denom*Cv, "d": rho*d*denom-p*d*ell*Cv}
    eq("implicit derivative times w",
       (star-d).diff(graph_vel).substitute({"d":star}),
       (denom+p*ell*star)*Cv-rho*denom*star)
    eq("R quotient rule numerator", ell*denom*Cv+ell**2*star*Cv,
       ell*(1+ell*beta)*Cv)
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
    # clipped=max(pu,-1).
    shape = 1+beta*clipped
    eq("D times derivative of S+a Phi", S.diff(vel)+a*shape*vel["u"],
       b*((1-y-ell*beta*clipped)*D+ell*(shape-D)*x))
    # At y=z L0^(42/41), put rootL=L0^(1/41).
    rootL,L0 = map(Poly,["rootL","L0"])
    eq("maximum comparison at the critical point",
       (1+42*z*L0*(rootL-1)-z*L0*rootL),1+z*(41*L0*rootL-42*L0))


def energy(weighted):
    print("Weighted shift" if weighted else "Linear shift")
    x,y,b,ell,p,beta,u,Q,c,d,C,Cv,Cvv,j,hat,eta,I,t,Y,cor,M,v = map(
        Poly,"x y b ell p beta u Q c d C Cv Cvv j hat eta I t Y cor M v".split())
    a,k,rho = b*ell,ell*(1-beta)*F(1,2),1-p
    w,m,D = 1-ell*C,1-a,1-beta+d
    nu = ell*F(1,2)
    kap = nu*D if weighted else k
    cap = nu*(1+C) if weighted else k
    G,N = y-w,k*(u-hat)+(nu*Y if weighted else 0)
    # j=1/w, Q=q/c and I denotes the integral before multiplying by q.
    q = c*Q
    zeta = (m-a*cap*j)*Cv-(b*nu*rho*Y if weighted else 0)
    S = x+b*y
    r = 1+b-S+m*C-b*N
    J = d-beta-C+b*(G+N)
    H = m*G-a*N+zeta*q
    force = D*H+kap*J
    du = {"u":1,"y":y,"d":p*d,"Q":1+b*q,"Y":d}
    dv = {"d":rho*d,"C":Cv,"Cv":Cvv,"Q":-(1+b*q),"j":ell*Cv*j**2,
          "hat":-ell*Cv*j,"Y":rho*Y+(beta+C)*ell*Cv*j}
    vel = {"x":b*(D*(1+ell-ell*x)-y*x)}
    for name in set(du)|set(dv):
        vel[name]=du.get(name,0)*(x-D)+dv.get(name,0)*D*b*q
    zetav = zeta.diff(dv)
    eq("r+J",r+J,D-x)
    eq("D r prime",r.diff(vel),b*(D*(H-ell*r)-kap*vel["u"]))
    eq("N partial u",N.diff(du),kap)
    eq("J partial",J.diff(dv),rho*d-zeta)
    eq("centered r",r,1+C-x-b*(G+N))
    eq("r partial v",r.diff(dv),zeta)
    eq("zeta partial u",zeta.diff(du),-b*kap.diff(dv))
    eq("H partial v",H.diff(dv),ell*zeta+zetav*q-zeta*c*(1+b*q))
    B = (rho*d*zeta+D*zetav)*q-D*zeta*c*(1+b*q)
    dk = b*force.diff(dv)-(zeta*J).diff(du)
    eq("general kernel",dk,b*rho*d*(m*G-a*N+kap)+2*b*kap.diff(dv)*J+
       zeta*(b*(ell*D-y-2*kap)-p*d)+b*B)
    if weighted:
        eq("weighted kernel (9)",dk,
           b*rho*d*(G+nu*(1+C)+3*nu*(d-beta-C))-zeta*(b*y+p*d)+b*B)
    else:
        eq("linear kernel (8)",dk,
           b*rho*d*(m*G+k*(1-a*(u-hat)))+zeta*(b*(ell*d-y)-p*d)+b*B)
    # Compute -b D E' before regrouping. cor is delta_1(v).
    bqPsi = q*zeta*J+b*eta*C*Q+b*q*(cor+I)
    direct = -r*r.diff(vel)-b*force*vel["u"]-b*D*bqPsi
    squares = b*(ell*D-kap)*r**2+b*kap*J**2
    eq("energy before cancellation",direct,squares+b*D*J*H-b*D*bqPsi)
    mixed = m*G-a*N
    if weighted:
        mixed = (1-a*F(1,2))*G-a*F(1,2)*N+nu*(d-beta-C)
        squares = b*D*nu*r**2
    eq("dissipation (10) before dropping terms",direct,
       squares+b*D*J*mixed-b**2*D*(eta*C*Q+q*(cor+I)))
    eq("diagonal sign",(-eta*C*Q).substitute({"Q":M*(u-v)}),eta*C*M*(v-u))


def estimates():
    b,beta,p,C,h,T,L,theta,ell = map(Poly,"b beta p C h T L theta ell".split())
    a,k = b*ell,ell*(1-beta)*F(1,2)
    m,w,star = 1-a,1-ell*C,beta+C
    d = theta*star
    eq("B times w",ell*(1+C),1+ell-w)
    eq("normalized multiplier times w",theta*(w+p*ell*star),w*theta+p*ell*d)
    eq("curvature prefactor slack",(1-beta*F(1,2))**2-2*beta*(1-beta),
       (1-F(3,2)*beta)**2)
    # First T=h/w, L=log(T), and f1w=f1*w in the linear case.
    f1w = m*w-a*k
    As = m*(T*w-w)+k*(1-a*L)
    eq("shift identity (12) times w f1",w*As+ell*star*f1w,
       (T*w+ell-1+2*ell*C-2*k)*f1w+k*w*(1+a*(T-1-L)))
    j = ell*C
    eq("smaller theta bound",theta*(h+2*j)-h,2*theta*j-(1-theta)*h)
    eq("larger theta bound",theta*(h+2*j)-h,2*j+(theta-1)*(h+2*j))
    eq("linear majorant (16) times w f1",
       theta*(m*w*(h-w)+f1w*(2*k+ell*star))-h*f1w,
       f1w*((theta-1)*h+theta*(ell-1+2*j))+a*k*theta*(h-w))
    # Next L=Y_s/d_*. H1=ell alpha/w and B=R+H1. Differentiate
    # F_s^circ=1-a-aB/2-a(1+pR)L/2, clearing 1+pR. Use pL=theta-1.
    R,H1 = map(Poly,"R H1".split())
    eq("weighted damping numerator",
       R*(1+R+H1)+R*(1+R)*(theta-1)+(1+p*R)*theta*R,
       R*(H1+theta*(2+R+p*R)))
    eq("damping comparison at theta=1",
       (R+H1)*(H1+2+R+p*R)+(R+H1)*p*R*(1+R+H1),
       (1+p*R)*(R+H1)*(2+R+H1))
    ds,ls = map(Poly,"ds ls".split())
    G = h-w
    eq("product derivative",((ds-star)*G).diff({"ds":p*ds,"h":h}),
       (ds-star)*h+p*ds*G)
    eq("square derivative",(G**2).diff({"h":h}),2*h*G)
    eq("weighted forward comparison slack (18)",
       (ds-star)*h+star*(1-ls)*G-ds*ls*w-(ds*G-star*ls*h),
       (ds-star)*(1-ls)*w)
    eq("weighted constant term",
       ell*F(1,2)*(1+C)-((1-a)*w-a*ell*F(1,2)*(1+C)),
       ell*F(1,2)*(1+a)-m+(3-a)*ell*F(1,2)*C)
    E,X = map(Poly,"E X".split())
    eq("positive v correction slack",(E+(1+ell)*C)**2-4*(1+ell)*C*E,
       (E-(1+ell)*C)**2)
    eq("negative v difference (19)",beta*w-star,(1+ell*beta)*(-C))
    eq("negative v square bound slack",2*(T**2+X**2)-(T+X)**2,(T-X)**2)


if __name__ == "__main__":
    system()
    energy(False)
    energy(True)
    estimates()
