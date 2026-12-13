"""Exact polynomial checks for PROOF.md. Python 3 standard library.

Expressions are sparse rational polynomials. b, k and beta are independent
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
    x,y,z,b,g,beta,t,u,v,J = map(Poly, "x y z b g beta t u v J".split())
    D = 1+beta*(z-1)
    jac = [[t+2*b,b,-b*beta],[-1,t,beta],[0,-g,t+g]]
    eq("characteristic polynomial",determinant(jac),
       t**3+(2*b+g)*t**2+(2*b*g+b+beta*g)*t+b*g*(1+beta))
    eq("Hurwitz lower bound gap",(2*b+g)*(b+beta*g)-b*g*(1+beta),
       2*b**2+b*beta*g+beta*g**2)
    # J stands for (y/z)^gamma. The two log derivatives add to P-1.
    P = Poly("P")
    eq("log y derivative",J-1+P-J,P-1)
    S = x+b*y
    vel = {"x":b*(D*(2-x)-x*y),"y":y*(x-D),"u":x-D}
    eq("D S prime",S.diff(vel),b*D*(2-x-y))
    eq("comparison for b below one",2*b-b*S-b*(2-x-y),b*(1-b)*y)
    eq("comparison for b above one",2*b-S-b*(2-x-y),(b-1)*x)
    eq("beta zero entropy times x",
       (x-1)*(2-x-x*y)+x*(y-1)*(x-1),-2*(x-1)**2)
    eq("D times derivative of S+bu",(S+b*u).diff(vel),
       b*((1-y)*D-(D-1)*x))
    l,r = map(Poly,"l r".split())  # r=l^(1/12)
    eq("value at the critical point",1+13*z*l*(r-1)-z*l*r,
       1+z*(12*l*r-13*l))
    e = F(1,4)
    eq("low excursion slack",2-x-y-(2-e-(S-b*e)),(1-b)*(e-y))
    # At t=log(r/(r-1)) the integrated deficit has r exp(-t)=r-1.
    eq("integrated deficit",(1-r)*t+r-(r-1),1-(r-1)*t)


def energy():
    x,y,b,k,u,v,Q,c,C,beta,j,hat,eta,I,M = map(
        Poly,"x y b k u v Q c C beta j hat eta I M".split())
    # Q=q/c, j=1/w, I=integral of K before multiplication by q.
    w,m,D,d = 1-C,1-b,1+C,beta+C
    f = m-b*k*j
    Z,q = f*d,c*Q
    G,N = y-w,k*(u-hat)
    J = b*(G+N)
    H = m*G-b*N+Z*q
    r = 1+b-x-b*y+m*C-b*N
    force = D*H+k*J
    du = {"u":1,"y":y,"Q":1+b*q}
    dv = {"C":d,"Q":-(1+b*q),"j":d*j**2,"hat":-d*j}
    vel = {"x":b*(D*(2-x)-y*x)}
    for name in set(du)|set(dv):
        vel[name]=du.get(name,0)*(x-D)+dv.get(name,0)*D*b*q
    eq("D u prime",vel["u"],-(r+J))
    eq("r partial v",r.diff(dv),Z)
    eq("D r prime",r.diff(vel),b*(D*(H-r)-k*vel["u"]))
    eq("J partial u",J.diff(du),b*(y+k))
    eq("J partial v",J.diff(dv),d-Z)
    eq("Z derivative",Z.diff(dv),Z-b*k*d**2*j**2)
    eq("H partial v",H.diff(dv),Z+q*Z.diff(dv)-c*Z*(1+b*q))
    K = b*force.diff(dv)-(Z*J).diff(du)
    BZ = (d+D*(1-b*c))*Z-D*b*k*d**2*j**2
    eq("kernel (7) first line times b",K,
       b*(d*(m*G-b*N+k)+Z*(D-y-2*k-D*c)+BZ*q))
    # L(y/w)=G/w-(u-hat). No relation between k and beta is needed.
    entropy = G*j-(u-hat)
    eq("kernel (7) second line times b",K,
       b*(Z*(2*C-2*k-D*c)+k*d*(1+b*entropy)+BZ*q))
    bqPsi = q*Z*J+b*eta*C*Q+b*q*I
    direct = -r*r.diff(vel)-b*force*vel["u"]-b*D*bqPsi
    squares = b*(D-k)*r**2+b*k*J**2
    eq("minus bD E prime before cancellation",direct,
       squares+b*D*J*H-b*D*bqPsi)
    U = (G+N)*(m*G-b*N)
    eq("dissipation (6) times b squared D",direct,
       squares+b**2*D*(U-eta*C*Q-q*I))
    eq("diagonal sign",(-eta*C*Q).substitute({"Q":M*(u-v)}),eta*C*M*(v-u))
    eq("twice f after clearing w",2*(m*w-b*k),
       2*(m-b*k)*w-2*b*k*C)
    eq("positive graph integral", (G**2).diff(du),2*y*G)


def orientation():
    z,beta,T,X,Y,E,C = map(Poly,"z beta T X Y E C".split())
    d = beta*z
    w = 1+beta-d
    A = beta-d
    eq("distance to graph beyond three C",w-z-3*A,(1-2*beta)*(1-z))
    eq("forward cross term",(E+3*C)**2-12*C*E,(E-3*C)**2)
    eq("T identity (13)",beta*w-d,(1+beta)*A)
    eq("alpha times one plus beta",(1-beta)*(1+beta),1-beta**2)
    eq("T and X squares",2*(T**2+X**2)-(T+X)**2,(T-X)**2)
    eq("triangle integral after clearing the slope",2*X*(Y*T-F(1,2)*X*T**2),
       Y**2-(Y-X*T)**2)


def complementary():
    x,y,D,b,g,Y,Z,L,H,s,t = map(Poly,"x y D b g Y Z L H s t".split())
    # Y=y^gamma, Z=z^gamma, L=entropy(x), H=gamma*y^(gamma-1).
    X,A = 1-x,(1-D)*(1-Z)
    de0 = (Y-1)*(x-D)+(D-1)*(Y-Z)
    dlx = (x-1)*(D*(2-x)-x*y)
    eq("D E0 prime",de0,X*(1-Y)-A)
    eq("x D times derivative of entropy(x)/b",dlx,
       x*X*(y-D)-2*D*X**2)
    J = 1-Y+H*(y-D)
    eq("equation (14) times b x",
       b*x*de0+b*dlx*H+x*(x-D)*(g-1)*H*L,
       b*x*(-A+X*J)-2*b*D*H*X**2+x*(x-D)*(g-1)*H*L)
    eq("x below D rearrangement",x*X*(1-D)-D*X**2,-X*(D-x))
    eq("logarithmic square gap",F(3,20)*(2-s**2)-s+s**2,
       F(1,340)*((17*s-10)**2+2))
    eq("high x tangent slack",g*(x-1)*(D-1)-(X*(1-Y)+g*X*(y-D)),
       (x-1)*(1+g*(y-1)-Y))
    eq("high D square",s**2+(1+s)*(-t*s+t**2),
       (1-t)*(s**2-t*s+t**2)+t**3)
    eq("sum filter",b*(2-x-y),b*(2-x-b*y)+b*(b-1)*y)
    eq("bounded filter identity",2+(b-1)*s-b*y-1,
       -b*(y-1)+(b-1)*(s-1))


if __name__ == "__main__":
    system()
    energy()
    orientation()
    complementary()
