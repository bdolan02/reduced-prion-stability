"""Exact polynomial residuals for SQUARE.md, Python 3 standard library.

Each integer polynomial is a dictionary indexed by sorted monomials.
Rate and face inequalities are proved in the note. Here we check the
underlying algebra after clearing the stated positive denominators.
"""
from collections import Counter
from itertools import product
from fractions import Fraction as F


class P(dict):
    @staticmethod
    def of(x):
        if isinstance(x, P):
            return x
        if isinstance(x, int):
            return P({():x})
        raise TypeError(x)

    def __add__(self, other):
        t = Counter(self)
        t.update(P.of(other))
        return P({e:c for e,c in t.items() if c})

    __radd__ = __add__

    def __neg__(self):
        return P({e:-c for e,c in self.items()})

    def __sub__(self, other):
        return self + (-P.of(other))

    def __rsub__(self, other):
        return P.of(other) + (-self)

    def __mul__(self, other):
        t = Counter()
        for (e, c), (f, d) in product(self.items(), P.of(other).items()):
            t[tuple(sorted(e+f))] += c*d
        return P({e:c for e,c in t.items() if c})

    __rmul__ = __mul__

    def __pow__(self, n):
        if not isinstance(n, int) or not 0 <= n <= 4:
            raise ValueError(n)
        return P.of(1) if n == 0 else self * self**(n-1)


def xs(names):
    return [P({(n,):1}) for n in names.split()]


def prove(name, left, right):
    if P.of(left) - right:
        raise ArithmeticError(name, left - right)
    print(name, "zero coefficients")


a,d,U,V,q,eps,y,f,m,C,H,k,eta,h,B,J,Y,F0=xs("a d U V q eps y f m C H k eta h B J Y F")
b=a*d
beta=q*d
lam=(1-a)*d


def affine(Y,F):
    return 1-b*(Y-1)-lam*(F-1)


# All comparisons x / D <= x / Dlo or x / D >= x / Dhi have
# positive x and ordered, positive denominators by hypothesis.
prove("upper_slope", (d+beta)*V+lam*eps-b*(y-(1-V))-(affine(y,f)-(1-beta*V)),
      lam*(f-(1-V-eps)))
prove("lower_slope", affine(y,f)-(1+beta*U)+(d+beta)*U,
      b*(1+U-y)+lam*(1+U-f))
prove("affine_anti", affine(y,f)-affine(Y,F0), b*(Y-y)+lam*(F0-f))
prove("upper_margin", (1-beta*V)-affine(1+U,C*(1+U)+eta*(U+V)**2),
      d*(a*U+(1-a)*(C*(1+U)-1)-q*V)+lam*eta*(U+V)**2)
prove("lower_margin", affine(1-V,B*(1-V))-(1+beta*U),
      d*(a*V+(1-a)*(1-B*(1-V))-q*U))
prove("corrected_sign",
      a*(y-f)-C*y*h-2*eta*(y-m)*y*h+a*(f-C*y-eta*(y-m)**2),
      C*y*(H-k*(y-m)-h)+2*eta*(y-m)*y*(H-h)+eta*a*m*(y-m)
      +y*(a-C*(a+H))+y*(y-m)*(C*k-eta*(a+2*H)))
prove("linear_upper",a*(y-f)-B*y*h+a*(f-B*y),
      -B*y*(h+J)+y*(a-B*(a-J)))

R,L,e,K,c = xs("R L e K c")
A = U*(1+d*V)-V*(c+e*V)+K*(U+V)**2
T = V*(1-d*U)-U*(c-e*U)
prove("sum", A+T, (U+V)*(1-c+(K-e)*V+(e+K)*U))
prove("factorization", V*(1-d*U)-U*(q+L-q*(d+L)*U),
      (1-(d+L)*U)*(V-(q+L)*U)+L*U*(V-(d+L)*U))
prove("gain", d**2 - 4*q*(d-q), (d-2*q)**2)
prove("gain gap", q*(d-q)-q*(d+L-1), q*(1-L-q))
# For the two identities below replace L by (1-a)*(d+beta)/a.
# Clear the denominator by using d=a*s-beta with s=(d+beta)/a.
s, beta = xs("s beta")
d = a*s-beta
L = (1-a)*s
R = d+L
c = L+q
e = q*R
prove("upper face",
      a*U*(1+R*V)+(1-a)*((1-beta*V)*(1+U)-(1+R*V))-q*V*(1+R*V),
      U*(1+d*V)-V*(c+e*V))
prove("lower face",
      a*V*(1-R*U)+(1-a)*((1-R*U)-(1+beta*U)*(1-V))-q*U*(1-R*U),
      V*(1-d*U)-U*(c-e*U))

# At b=a^2 and beta=a^2/(2-a), clear denominators with t=2-a.
t = 2-a
prove("family c", (1-a)*(t+a)+a, t)
prove("family old bound", (1-a)*(t+a)*t+a*(t+a*t-a), t**2+a**2*(1-a))
for a in (F(1, 100), F(1, 10), F(1, 3), F(1, 2)):
    b = a*a
    beta = b/(2-a)
    d = b/a
    q = beta/d
    L = (1-a)*(d+beta)/a
    R = d+L
    K = (1-a)*b/(a+2*(d+beta)/(1-beta))
    if L+q != 1 or L+q*R != 1+b*(1-a)/(2-a)**2:
        raise ArithmeticError(a)
    if a <= F(1, 3) and not K > q*(R-1):
        raise ArithmeticError(K)
    print("a", a, "b", b, "beta", beta, "new", L+q, "old", L+q*R)
