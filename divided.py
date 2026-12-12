"""Exact enclosures for the scalar threshold and spot checks of the new identities."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Assertions are required")


def stationary_test(x, n=100):
    # L(x) = sum_{k>=2} (1-x)^k/k. The tail is bounded geometrically.
    s = 1-x
    lo = sum(s**k/k for k in range(2, n+1))
    hi = lo+s**(n+1)/((n+1)*x)
    return lo-s*s, hi-s*s


def constant():
    x0, x1 = F(".3161973762479"), F(".3161973762480")
    assert stationary_test(x0)[0] > 0 > stationary_test(x1)[1]
    assert 0 < x0 < x1 < F(1, 2)
    lo, hi = F(".2162165955018"), F(".2162165955020")
    assert lo < x0*(1-x0) < x1*(1-x1) < hi
    print("stationary x between", x0, "and", x1)
    print("c_star between", lo, "and", hi)
    assert F(1,4) > F(".99")*hi
    assert F(".01") + F(".01") + F(".25") < F(".99")


def grid():
    # y = u^n, z = v^n, gamma = j/n, d = k/n. No logarithms or floats.
    nodes = [F(1,5), F(1,2), F(4,5), F(1), F(5,4), F(2)]
    seen = [0]*4
    for n in range(2, 6):
        for j, k in product(range(1, n), range(2, n+1)):
            if k <= j:
                continue
            gamma, d = F(j,n), F(k,n)
            for u, v, beta in product(nodes, nodes, [F(1,9), F(9,10), F(1)]):
                y, z = u**n, v**n
                D1 = 1-beta+beta*v**k
                D = 1-beta+beta*u**(n-k)*v**k
                q, delta = D/D1, 1-D
                R = (1-q)*(1-u**j)+q*(1-D1)*(1-v**j)
                H = gamma/d*(u**j-u**(j-k))/(y-1) if y != 1 else gamma
                ell = 1-gamma+1/(y-1)-d/(u**k-1) if y != 1 else (1+d)/2-gamma
                K = 1-u**j+H*(y-D)
                assert 0 <= ell <= 1-gamma and H > 0 and R >= 0
                assert K <= H*delta
                assert R == delta*(1-u**j)+q*(1-D1)*(u**j-v**j)
                if D < 1:
                    assert R >= delta*K
                    seen[0] += 1
                if D > 1:
                    assert D*R >= gamma*delta**2
                    seen[1] += 1
                if max(y,z) < 1 and z != y:
                    T = (1-v**k)/(1-u**(n-k)*v**k)*(v**j-u**j)/(v**k-u**k)
                    lower = q*delta*(v**k-u**k)*(H-T)
                    assert R-delta*K >= lower >= 0
                    seen[2+(z>y)] += 1
    assert min(seen) > 0
    print("exact test counts D<1, D>1, z<y<1, y<z<1", *seen)


if __name__ == "__main__":
    constant()
    grid()
