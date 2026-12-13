"""Rational checks for ENERGY.md, Python 3 standard library only.

Sparse polynomial algebra adapted from bdolan02's witness-line/identities.py
at reduced-prion-stability commit ef90c84. The calculus, estimates reducing
to endpoints and dynamical arguments are in the text.
"""
from fractions import Fraction as F
from math import comb, factorial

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
        result = self.copy()
        for key, value in Poly(other).items():
            result[key] = result.get(key, 0) + value
        return Poly(result)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return Poly(other) + (-self)

    def __mul__(self, other):
        result = {}
        other = Poly(other)
        for m, x in self.items():
            for n, y in other.items():
                key = tuple(sorted(m+n))
                result[key] = result.get(key, 0) + x*y
        return Poly(result)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert type(n) is int and n >= 0
        p = Poly(1)
        for _ in range(n):
            p *= self
        return p

    def diff(self, velocities):
        p = Poly()
        for m, value in self.items():
            for i, name in enumerate(m):
                if name in velocities:
                    p += Poly({m[:i]+m[i+1:]: value})*velocities[name]
        return p


def identity(name, p, q):
    assert not (p-q), (name, p-q)
    print("PASS", name)


def algebra():
    x,y,D,d,b,c,u,v,L,Q,e = map(Poly, "x y D d b c u v L Q e".split())
    # L = ell, Q = q/c, e = integral of the kernel.
    C, K, a, q, g = D-1,L*D,b*L,c*Q,b*c
    G = y-1+L*C
    T = u*(y-1)+L*C*v
    R = 1-a*(1+u)
    B = G+K*u
    r = D-x-b*B
    f = D*(G+d*R*q)
    drift = {"x":b*(D*(L+1-L*x)-y*x), "y":y*(x-D), "u":x-D,
             "v":D*b*q, "D":d*D*b*q}
    identity("D times r derivative", r.diff(drift), b*f)
    kernel0 = -1+L*C+a*((2+u)*y+L*C-1+L*D*(1+2*u))
    kernel = kernel0+R*((d+D-D*g)*q-D*c)
    identity("mixed derivative", f.diff({"D":d,"d":d,"Q":-(1+b*q)})
             -(d*R*B).diff({"u":1,"y":y}), d*kernel)
    raw = -r*r.diff(drift)-b*f*(x-D)-b*b*D*(d*q*(R*B+e)+L*K*C*Q)
    cost = G**2+K*T-L*K*C*(Q-u+v)-d*q*e
    identity("negative energy derivative times bD",raw,b*b*D*cost)
    t,h = map(Poly, ("t","h"))
    A1, A2, A3 = a+b+g,(a+b)*g+b+h*g,g*(b+a*h)
    # Determinant of tI-J in (x,u,v) at the equilibrium, h=beta.
    identity("characteristic polynomial",(t+a+b)*(t*(t+g)+h*g)+b*(t+g)-b*h*g,
             t**3+A1*t**2+A2*t+A3)
    identity("Hurwitz difference",A1*A2-A3,A1*(a+b)*g+(a+b)*b+b*h*g+h*g**2)
    identity("parameter interpolation",32+c**2*F(1,128)-c,(64-c)**2*F(1,128))


def eb(x):
    # x >= 0. From term 61 onward, ratios are at most x/62.
    x = F(x)
    assert 0 <= x < 62
    lo = sum(x**n/factorial(n) for n in range(61))
    return lo,lo+x**61/factorial(61)/(1-x/62)


def positive(name, p):
    # For each j=0,...,15 check p(j/4+r) after setting
    # r=s/(4(1+s)), clearing (1+s)^degree. For j=16 check p(4+s).
    assert p and all(m == ("w",)*len(m) for m in p)
    n = max(map(len,p))
    coeff = [p.get(("w",)*i,F(0)) for i in range(n+1)]
    count = 0
    for j in range(17):
        left = F(j,4)
        shift = [sum(coeff[k]*comb(k,i)*left**(k-i)
                     for k in range(i,n+1)) for i in range(n+1)]
        if j == 16:
            transformed = shift
        else:
            transformed = [sum(shift[k]*comb(n-k,i-k)/4**k
                               for k in range(i+1)) for i in range(n+1)]
        assert all(isinstance(x,F) and x >= 0 for x in transformed), (name,j,transformed)
        count += len(transformed)
    print("PASS",name,"degree",n,"nonnegative coefficients",count)


algebra()
ell, a, b, beta = F(513), F(1,16384), F(1,8404992), F(256,513)
tau,h0 = F(1,8192), F(512)
V,Q = (1+h0)/(tau+a*h0),(tau/a-1)/(tau/a+h0)
alpha,X,M = 1-beta,1+1/ell,F(64)
assert V==F(4202496,257) and Q==F(1,514) and Q/V==b and h0*Q/(1+h0*Q)==beta
assert a==ell*b and X==2*alpha and ell*beta==256 and M*b==F(1,131328)
assert X/b<eb(16)[0] and eb(16*M*b)[1]<F("1.001")
assert F(".49")<F(1,2)-F(".064")**2/24
assert F("1.001")*M*b*16**2/2 < F(".245")*F(".064")**2
assert eb(".004")[0]>F(257,256)
Cmax,dmax,Dmax = F(".036"), F(".536"), F("1.036")
assert beta*(eb(".068")[1]-1)<Cmax
assert beta+Cmax<=dmax and 1+Cmax==Dmax
assert 1-17*a>=F(".998") and M*b<F(".001")
assert a*ell*Dmax*Cmax/beta<F(".003")
assert 18*a<F(".0011")
for s,cap in [(12,0),(16,F(".08"))]:
    assert -1+a*ell*(Cmax+Dmax*(1+2*s))<cap
assert F(".08") < F(".0001")*eb(12)[0]
assert -1+a*(2+ell)<0
assert ell*Cmax+F(".003")+F(".0012")*eb(".068")[1]<19
assert F(".998")*(beta+1-M*b)/2>F(".74") and 19*b<F(".74")
assert F(2)+F(1,256)<F("2.01")
assert dmax*F("2.01")*19**2/(4*F(".998")*ell)<F(".19")
assert 2*F("1.068")==F("2.136")
assert dmax*F("2.136")*19**2/(2*F(".74")*ell)<F(".55")
assert 2<eb(1)[0] and eb(1)[1]<3 and F(".499")*eb(1)[0]>1
assert 2*(17+2)<=40 and 2*3<=40*256
assert F(".0012")*F("1.001")*M*40/ell<F(".006")
print("PASS parameters, trajectory bounds, kernel, reversed and exponential costs")

w = Poly("w")
E = sum((w**j*F(1,factorial(j)) for j in range(9)),Poly())
# The upper estimate 1+r+.52r^2 follows by bounding the series from degree two.
assert F(1,2)/(1-F(".068")/3)<F(".52")
assert dmax*F("1.001")*19*32 < F(".98")*ell
for i in range(8):
    left,right = F(17*i,2000),F(17*(i+1),2000)
    Dl = 1+beta*left
    dr = beta*(1+right+F(".52")*right**2)
    Dr = alpha+dr
    H = ell*(dr-beta)+F(".003")
    assert H<19 and dr<=dmax
    Z = (1+left)*E-1
    N = ell*Dl*((w+left)*Z+256*left**2)+(Z+256*left)**2
    U = dr*w**2*(M**2*(F("1.001")**2*(dr+Dr)*w*F(1,2)-F(".998")*Dl)
                  +M*F("1.001")*H)
    positive("v slice "+str(i+1),F(".98")*N-U)

assert beta*(1+beta)*F("1.001")**2/2<F(".376")
assert F(".998")*beta>F(".498") and a+2*M*b<F(".001")
assert F(".498")*F(".001")<F(".0005")
A,B,k = F(".376"),F(".498"),F(".0005")
assert 3*A+k+(3*A+2*k)/10<F("1.25")
assert A+k+(3*A+2*k)*F(5,2)<F("3.3")
positive("signed cubic", F(".104")*(E-1)-w*(A*w-B))
positive("mixed term", F("1.3")*(E-1)-w*(F("1.25")*w-F(".996"))**2)
assert F("1.3")/(4*F(".015"))+F("3.3")<256*F(".119")
assert F(".104")+F(".015")==F(".119")
assert M**2*F(".119")/ell<F(".951")
assert max(F(".55"), F(".006")+max(F(".98"),F(".951")))<=F(".986")
print("PASS negative v and final dissipation through gamma=1/131328")
