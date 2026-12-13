"""Polynomial derivative identity and exact constants for QUADRATIC.md."""
from fractions import Fraction as Q
from math import factorial

if not __debug__:
    raise RuntimeError("Assertions required")


class Poly(dict):
    """Sparse multivariate polynomials over the rationals."""

    def __init__(self, x):
        if isinstance(x, dict):
            super().__init__((k, v) for k, v in x.items() if v)
        elif isinstance(x, str):
            super().__init__({(x,): Q(1)})
        else:
            super().__init__({(): Q(x)} if x else {})

    def __add__(self, other):
        m = dict(self)
        for key, coeff in Poly(other).items():
            m[key] = m.get(key, 0) + coeff
        return Poly(m)

    __radd__ = __add__

    def __neg__(self):
        return Poly({key: -coeff for key, coeff in self.items()})

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        result = {}
        for m, c in self.items():
            for n, d in Poly(other).items():
                key = tuple(sorted(m + n))
                result[key] = result.get(key, 0) + c * d
        return Poly(result)

    __rmul__ = __mul__


def derivative():
    b, lam, y, D, d, s, w, j, h, H, k = map(Poly, "b l y D d s w j h H k".split())
    v = D*j
    c = lam-1+2*lam*(D-1)-k
    Y = y-1+lam*(D-1)
    # Differentiate the energy term by term, with h/gamma=H+s-w.
    dv = b*(1+lam*(1-D-v)-y*(1+j))-d*h
    U = y-1-(1-lam*(D-1))*s
    derivative = (v*dv + b*d*h*U + b*D*(Y*j + lam*d*h*s)
                  + (D+d)*d*h*H + D*d*h*(j-h)
                  + k*b*b*lam*(D-1)*(H+s-w)-b*d*c*w*h + k*b*(j*v+s*dv))
    claimed = (-b*D*(lam*D+y-k)*j*j - k*b*b*s*(lam*D+y)*j
               - k*b*b*(s*(y-1) + lam*(D-1)*w)
               + b*b*k*lam*(D-1)*H + d*h*b*(y-1)
               + d*h*(b*c*(s-w)+(D+d)*H)-D*d*h*h)
    assert not (derivative-claimed)
    print("Polynomial derivative identity verified,", len(claimed), "nonzero monomials")


def exp_lower(x):
    assert x >= 0
    return sum(x**i / factorial(i) for i in range(16))


def exp_upper(x):
    assert 0 <= x <= 1
    return exp_lower(x) + x**16/factorial(16)/(1-x/17)


def constants():
    # Every decimal below is exact.
    k, b, sig, beta = Q(1,8), Q(1,6), Q('.01'), Q(1,2)
    g = b*sig
    z, w = Q('1.51'), Q('.42')
    assert (1+beta+sig*(1-beta))/(1-g) < z < exp_lower(w)
    assert 1 + beta*(z-1) < Q('1.26') and beta*z < Q('.76')
    assert exp_lower(Q('2.94')) > 18 and exp_lower(Q('1.5')) > 4
    assert exp_upper(Q(1)) < 3
    for lam in (Q(1,2), Q(1)):
        assert (1+Q(3,4)/lam)*(1-1/exp_lower(Q(3,2)*lam)) > Q('1.31')
    assert Q('1.31')-b/4 > Q('1.26')
    assert Q(3,2)*k*(b+Q(7,4)) < Q(3,8)
    assert k*Q(5,8) >= Q(1,16) and k/2 == Q(1,16)
    assert 2*(z-1)-k/beta == Q('.77')
    print("State bounds and square cost verified")
    # Negative r, cases q<=4 and q>=4. A coefficient multiplying beta B
    # is recorded after dividing by beta, before using beta<=1/2.
    assert sig*(Q(7,4)+b*w) < Q('.02')
    assert Q(1,2)-Q('.02')/6 > Q('.49')
    assert (1-w/4)*(1-1/exp_lower(4-w)) > Q('.85')
    assert k*Q('.51')*g/2*max(10*beta,2) < Q('.001')
    assert k*Q('.255')*Q('.02')/(2*Q('.85')) < Q('.001')
    assert z*sig*max(Q('1.5')*beta,Q('.5')) < Q('.012')
    small = z*Q('.77')*sig*max(10*beta*beta,2*beta)
    large = z*Q('.77')**2*beta**3 / (4*Q('.49')*(1+beta)*Q('.85'))
    assert small < Q('.03') and large < Q('.045')
    negative = Q('.001')+Q('.012')+Q('.045')
    print("Negative log ratio, lag cost at most",negative)
    # Positive r.
    assert exp_upper(2*sig*Q('.49')) < Q('1.01')
    assert z*Q('1.01') < Q('1.53') and 2*g < Q(1,2)
    assert k*Q('.255')*Q('1.01')*g/2 < Q('.001')
    assert Q('1.53')*sig*max(2*beta,1) < Q('.016')
    assert Q('1.53')*Q('.77')*sig*beta**2 < Q('.003')
    assert 2*Q('1.53')*Q('2.02')*sig**2*max(2*beta,3) < Q('.002')
    positive = Q('.001')+Q('.016')+Q('.003')+Q('.002')
    print("Nonnegative log ratio, lag cost at most",positive)
    assert max(positive, negative) < Q('.06')
    assert Q(1,16)-Q('.06') == Q(1,400)
    print("Retained dissipation at least 1/400")


if __name__ == "__main__":
    derivative()
    constants()
