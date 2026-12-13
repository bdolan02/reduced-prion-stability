"""Exact polynomial identities for the p=0 family in this directory.

Only Python's standard library is needed. We take q=c*Q, cb*(u-v)
as the exponent, and exp(cb*(u-v))=1+b*q. Variables y,d,D,Q and u,v
are algebraically independent. Their analytic dependence enters through
the directional derivatives listed at the point of use.
"""
from fractions import Fraction
from collections import Counter

if not __debug__:
    raise RuntimeError("Enable assertions")


class Expr:
    def __init__(self, data):
        if isinstance(data, str):
            self.terms = {(data,): Fraction(1)}
        elif isinstance(data, dict):
            self.terms = {k: v for k, v in data.items() if v}
        elif isinstance(data, Expr):
            self.terms = data.terms
        else:
            self.terms = {(): Fraction(data)} if data else {}

    def __add__(self, other):
        out = Counter(self.terms)
        out.update(Expr(other).terms)
        return Expr(out)

    __radd__ = __add__

    def __neg__(self):
        return Expr({k: -v for k, v in self.terms.items()})

    def __sub__(self, other):
        return self + (-Expr(other))

    def __rsub__(self, other):
        return Expr(other) - self

    def __mul__(self, other):
        out = Counter()
        for k, v in self.terms.items():
            for key, value in Expr(other).terms.items():
                out[tuple(sorted(k+key))] += v*value
        return Expr(out)

    __rmul__ = __mul__

    def variation(self, rates):
        out = Expr(0)
        for k, v in self.terms.items():
            for j, variable in enumerate(k):
                if variable in rates:
                    out += Expr({k[:j]+k[j+1:]: v})*rates[variable]
        return out


def verify(name, left, right):
    assert not (left - right).terms, (name, (left-right).terms)
    print(name, "accepted, expanded monomials", len(left.terms))


lam, b, c, u, v, x, y, d, D, Q, I, kap = map(
    Expr, "lam b c u v x y d D Q I kap".split())
a = lam*b
q = c*Q
C = D-1
G = y-1+lam*C
T = u*(y-1)+lam*C*v
half = Fraction(1, 2)
for label, k in (("general", kap), ("SIGN", half*lam), ("LARGER_RATIO", lam-half)):
    K = k*D
    B = G+K*u
    R = 1-b*(lam+k*u)
    r = D-x-b*B
    F = D*(G-b*(lam-k)*B+R*d*q)

    # Directional derivative D*d/dt on the variables in r.
    drift = {"u": x-D, "v": D*b*q, "y": y*(x-D), "D": d*D*b*q,
             "x": b*(D*(1+lam-lam*x)-y*x)}
    # I = integral of L from v to u. Multiply -E' by b*D.
    raw = -r*r.variation(drift)-b*F*(x-D)-b*b*D*(d*q*(R*B+I)+lam*K*C*Q)
    target = (lam-k)*r*r+b*(G*G+K*T-b*(lam-k)*B*B-lam*K*C*(Q-u+v)-d*q*I)
    verify(label+" drift", raw, D*b*target)

    d_u = {"u": 1, "y": y}
    d_v = {"v": 1, "D": d, "d": d, "Q": -(1+b*q)}
    kernel = F.variation(d_v)-(d*R*B).variation(d_u)
    if label == "SIGN":
        L0 = 3*half*lam*D-lam-1+a*(1+half*u)*y
    else:
        # Expand the coefficients a*theta=b*k and a*h=b*(2*k-lam).
        L0 = (2*lam-k)*D-lam-1
        L0 += b*((2*k+k*u)*y+(2*k-lam)*(lam*C-1)+(2*k-lam)*D*(lam+2*k*u))
    L = L0+R*((d+D)*q-D*c*(1+b*q))
    verify(label+" kernel", kernel, d*L)
