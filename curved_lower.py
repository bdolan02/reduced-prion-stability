"""Rational enclosure of the lower sector, with saturation at most 7/10."""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

beta = Q(7,10)
c = Q(39,10)


@lru_cache(None)
def M(t):
    return sum(t**i for i in range(10))


def verify(t,T,u,U,case):
    # Short history bound for lambda <= 4. Ignore the bound at t >= 1/2.
    if case == "small" and u > Q(2,5)+Q(129,100)*T:
        return True
    D = 1-beta+beta*u**10
    F = 1
    if case == "large":
        g = c*T/M(T)
        assert 0 <= g < 1
        F = (1+4*(1-D))/(1+4*(1-D)+4*D*(1-g))
    k = beta*M(U)*F/M(t)-1-D
    return k <= 0 or k*k < 4*D


def run(case):
    lo = Q(1,2) if case == "tail" else Q(0)
    stack = [(lo,Q(1,2),Q(0),Q(1))]
    leaves = 0
    while stack:
        t,T,u,U = stack.pop()
        assert 0 <= t <= T <= Q(1,2) and 0 <= u < U <= 1
        if verify(t,T,u,U,case):
            leaves += 1
            continue
        if max(T-t,U-u) < Q(1,10000) or leaves > 200000:
            raise ArithmeticError(("unresolved",case,t,T,u,U))
        if T-t >= U-u:
            mid = (t+T)/2
            stack.extend(((t,mid,u,U),(mid,T,u,U)))
        else:
            mid = (u+U)/2
            stack.extend(((t,T,u,mid),(t,T,mid,U)))
    print(case, leaves)
    return leaves


if __name__ == "__main__":
    assert Q(27,50)**2 < 1-beta
    assert beta < (1-beta)*(1+Q(27,50))**2
    assert beta < Q(27,50)*(1+Q(27,50))
    assert 38 < Q(36,25)**10
    assert sum(Q(129,100)**i/factorial(i) for i in range(12)) > Q(18,5)
    assert c*40/7 > Q(81,4)
    print("lower total",sum(run(case) for case in ("small","large","tail")))
