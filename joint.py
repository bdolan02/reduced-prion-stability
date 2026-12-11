"""Finite checks for JOINT.md. No third-party dependencies.

Exact rational bounds cover the regression inequalities. Decimal evaluations
are consistency tests of the derivative and the scalar bound only. They do
not certify signs between samples, compactness, or global convergence.
"""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product
from math import factorial


def regression():
    # e>65/24 by the first six terms, e<3 by n! >= 2^(n-1), strict at n=3.
    if sum(F(1, factorial(j)) for j in range(6)) <= F(65, 24):
        raise ArithmeticError("exp(1)")
    if not (F(41,100) > F(11,10)*F(24,65)):
        raise ArithmeticError("excursion threshold")
    m = F(1, 10**6)
    if F(9, 100*3**10) <= m:
        raise ArithmeticError("lower bound")
    log_upper = F(231, 100)
    if sum(log_upper**j/factorial(j) for j in range(12)) <= 10:
        raise ArithmeticError("exp(2.31)")
    if (m-1+6*log_upper)/(1-m)**2 >= 13:
        raise ArithmeticError("C")
    k = F(1,7)
    upper = max(k*13, (1-k)**2/(4*k)+k/2+F(1,3))
    if upper >= 2:
        raise ArithmeticError("small gamma")
    print("Exact regression bounds passed. Upper cost for gamma <= 1/3:",upper)


def G(v,p):
    second = v.ln() if p == 0 else (v**p-1)/p
    return (v**(1+p)-1)/(1+p)-second


def sample(y,z,p,gamma):
    Y,Z = y-1,z-1
    T = z*((y/z)**gamma-1)
    r = y**p * z**(1-p)
    k = D(1)/7 if gamma<=D(1)/3 else D(1)
    C = D(13) if gamma<=D(1)/3 else 1/gamma-1
    if z<1:
        phi = k*z**(gamma-1)*Z/gamma - (1-p)*z**(-p)*G(z,p)
    else:
        phi = Z/(gamma*z)
    Ez = (1-p)*z**(-p)*G(y,p)+phi
    E = (r-1)*Y-T*Ez
    cost = max(k*C,(1-k)**2/(4*k)+k*(1-gamma)/2+gamma)
    if E+cost*Y**2 < D("-1e-50"):
        raise ArithmeticError(("bound",y,z,p,gamma,E))
    if y>=max(1,z):
        transfer = T*(1-p)*z**(-p)*G(y,p)
        if transfer > gamma*Y**2+D("1e-50"):
            raise ArithmeticError("transfer")
    # Check both signs of the feedback coefficient and its zero boundary.
    for a,b,beta,f in [(D("0.1"),D(1),D("0.5"),D("0.4")),
                        (D(1),D(2),D("0.2"),D("0.3")),
                        (D("2.5"),D("0.5"),D("0.8"),D("-0.2"))]:
        lam = b*(1-a)/a
        den = 1-beta+beta*r
        x = 1-b*Y-lam*f
        dlogy = x/den-1
        chain = ((1-beta)*Y+beta*z**(1-p)*y**p*Y)*dlogy
        chain += abs(lam)*f*(Y-f)+beta*Ez*T
        square = f if a<=1 else f-Y
        target = -(b/max(1,a))*Y**2-abs(lam)*square**2-beta*E
        if abs(chain-target) > D("1e-50"):
            raise ArithmeticError("chain rule")


def check():
    grid = list(map(D,["1e-6","0.001","0.1","0.9","1","1.1","2","10","100"]))
    tests = [(0,"0.01"),(0,"0.3"),(0,"0.7"),(0,1),("0.01","0.01"),
             ("0.2","0.4"),("0.25","0.75"),("0.5","0.1"),("0.99","0.01")]
    n = 0
    with localcontext() as ctx:
        ctx.prec = 80
        for (p,gamma),y,z in product(tests,grid,grid):
            sample(y,z,D(p),D(gamma))
            n += 1
    print("Decimal tests passed:",n,"scalar bounds and",3*n,"algebraic substitutions.")


if __name__ == "__main__":
    regression()
    check()
