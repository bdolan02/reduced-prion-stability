"""Exact polynomial checks for PROOF.md. Python 3 standard library.

Expressions are sparse rational polynomials. b and beta are independent
symbols. Exponentials and the unevaluated integral are symbols with their
calculus rules supplied explicitly. We check algebra. The calculus rules,
inequalities and dynamical argument are justified in the proof. The rational
polynomial implementation is shared with two-thirds/identities.py.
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
    x,y,z,b,c,g,p,beta,u,v,Q,I,t = map(
        Poly, "x y z b c g p beta u v Q I t".split())
    a,k,rho,m = b,(1-beta)*F(1,2),1-p,1-b
    jac = [[t+a+b,b*(1-p*beta),-b*rho*beta],[-1,t+p*beta,rho*beta],[0,-g,t+g]]
    eq("characteristic polynomial", determinant(jac),
       t**3+(a+b+g+p*beta)*t**2+((a+b)*g+a*p*beta+b+beta*g)*t+g*(b+a*beta))
    eq("Hurwitz lower bound gap",
       (a+b+g)*(b+beta*g)-g*(b+a*beta),(a+b)*b+b*beta*g+beta*g**2)
    d,C,Cv,Cvv,R,M = map(Poly, "d C Cv Cvv R M".split())
    w,star,D = 1-C,beta+C,1-beta+d
    delta = d-star
    # Differentiate C+beta=d_* after clearing w.
    graph_vel = {"C": w*Cv, "d": rho*d*w-p*d*Cv}
    eq("implicit derivative times w",
       (star-d).diff(graph_vel).substitute({"d":star}),
       (w+p*star)*Cv-rho*w*star)
    eq("R quotient numerator", w*Cv+star*Cv, (1+beta)*Cv)
    # R_v = rho R(1+R)/(1+pR). Differentiate (1+pR)C_v=rho d_*.
    eq("second derivative numerator",
       (1+p*R)*rho*Cv-p*rho*R*(1+R)*Cv, rho*Cv*(1-p*R**2))
    eq("graph curvature comparison",2*(1+t**2)-(1+t)**2,(1-t)**2)
    j,hat,eta = map(Poly,"j hat eta".split())  # j=1/w, hat=log w
    q = c*Q  # Q=(exp(bc(u-v))-1)/(bc)
    vel = {"x":b*(D*(2-x)-y*x), "y":y*(x-D), "z":z*D*b*q, "u":x-D,
           "v":D*b*q, "C":Cv*D*b*q, "hat":-Cv*j*D*b*q}
    S = x+b*y
    eq("D S prime", S.diff(vel), b*D*(2-x-y))
    eq("upper comparison slack", b*(2-S)-b*(2-x-y), b*m*y)
    e = F(1,4)
    eq("excursion comparison slack", 2-x-y-(2-e-(S-b*e)), m*(e-y))
    clipped = Poly("clipped")  # max(pu,-1)
    shape = 1+beta*clipped
    eq("D times derivative of S+b Phi", S.diff(vel)+b*shape*vel["u"],
       b*((1-y-beta*clipped)*D+(shape-D)*x))
    rootL,L0 = map(Poly,["rootL","L0"])  # rootL=L0^(1/41)
    eq("maximum comparison at the critical point",
       1+42*z*L0*(rootL-1)-z*L0*rootL, 1+z*(41*L0*rootL-42*L0))

    du = {"u":1, "y":y, "d":p*d, "Q":1+b*q}
    dv = {"v":1, "z":z, "d":rho*d, "C":Cv, "Cv":Cvv, "Q":-(1+b*q),
          "hat":-Cv*j, "j":Cv*j**2}
    G,N = y-w,k*(u-hat)
    f1 = m-b*k*j
    zeta = f1*Cv
    zetav = f1*Cvv-b*k*j**2*Cv**2
    r = 1+b-S+m*C-b*N
    J = delta+b*(G+N)
    H = m*G-b*N+zeta*q
    force = D*H+k*J
    eq("centered form of r", r, 1+C-x-b*(G+N))
    eq("D u prime", vel["u"], -(r+J))
    dr = r.diff(vel)
    eq("D r prime", dr, b*(D*(H-r)-k*vel["u"]))
    eq("r partial v", r.diff(dv), zeta)
    eq("zeta partial v", zeta.diff(dv), zetav)
    eq("J partial v", J.diff(dv), rho*d-zeta)
    eq("H partial v", H.diff(dv), zeta+zetav*q-zeta*c*(1+b*q))
    eq("D minus twice k", D-2*k, d)
    As = m*G+k*(1-b*(u-hat))
    bK = (b*rho*d*As+b*zeta*(d-y)-p*d*zeta
          +b*(rho*d*zeta+D*zetav)*q-b*D*zeta*c*(1+b*q))
    eq("signed integral kernel (5)", b*force.diff(dv)-(zeta*J).diff(du), bK)
    eq("diagonal J", J.substitute({"y":z,"u":v,"d":beta*z}),
       beta*z-star+b*(z-w+k*(v-hat)))
    # I denotes the integral before multiplying by q. The coefficient eta
    # is symbolic. The expressions below are scaled by b^2 D in (6).
    bqPsi = q*zeta*J+b*eta*C*Q+b*q*I
    direct = -r*dr-b*force*vel["u"]-b*D*bqPsi
    squares = b*(D-k)*r**2+b*k*J**2
    eq("energy derivative before splitting", direct, squares+b*D*J*H-b*D*bqPsi)
    rhs = squares+b*D*(delta+b*(G+N))*(m*G-b*N)-b**2*D*(eta*C*Q+q*I)
    eq("full dissipation (6)", direct, rhs)
    eq("sign of correction in (6)", (-eta*C*Q).substitute({"Q":M*(u-v)}),
       eta*C*M*(v-u))


def estimates():
    beta,C,b,p,h,T,L,theta = map(Poly,"beta C b p h T L theta".split())
    w,star,k,m = 1-C,beta+C,(1-beta)*F(1,2),1-b
    d = theta*star
    eq("normalized kernel multiplier times w",theta*(w+p*star),w*theta+p*d)
    # Use T=h/w, L=log T to check the reverse comparison after clearing f1.
    f1w = m*w-b*k
    As = m*(T*w-w)+k*(1-b*L)
    eq("reversed A_s identity times w f1",w*As+star*f1w,
       (T*w+2*C-2*k)*f1w+k*w*(1+b*(T-1-L)))
    eq("smaller theta comparison", theta*(h+2*C)-h, 2*theta*C-(1-theta)*h)
    eq("larger theta comparison", theta*(h+2*C)-h, 2*C+(theta-1)*(h+2*C))
    eq("forward majorant times w f1",
       theta*(m*w*(h-w)+f1w*(2*k+star))-h*f1w,
       f1w*((theta-1)*h+2*theta*C)+b*k*theta*(h-w))
    ds = Poly("ds")
    eq("product derivative", ((ds-star)*(h-w)).diff({"ds":p*ds,"h":h}),
       (ds-star)*h+p*ds*(h-w))
    eq("square derivative", ((h-w)**2).diff({"h":h}),2*h*(h-w))
    E = Poly("E")
    eq("mixed correction slack", (E+2*C)**2-8*C*E,(E-2*C)**2)
    eq("negative-v exponential difference",beta*w-star,(1+beta)*(-C))
    X = Poly("X")
    eq("negative-v square bound slack", 2*(T**2+X**2)-(T+X)**2,(T-X)**2)


if __name__ == "__main__":
    check()
    estimates()
