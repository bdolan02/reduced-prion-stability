"""Arithmetic checks for COMPOUND.md and HALF.md.

The constants use exact integer or rational comparisons. The finite
examples test the formulas, leaving the universal inequalities and the
dynamical argument to the written proofs. Run python3 -IB area_checks.py.
"""
from fractions import Fraction as Q
from itertools import product


def rates(a, b, beta, n, k, y0, z0, fraction):
    gamma, p, d = Q(1, n), Q(k, n), Q(n-k, n)
    alpha, xstar = 1 - beta, 1 + b/a
    ell = b*(1-a)/a
    y, z = y0**(2*n), z0**(2*n)
    if b*y >= xstar:
        return
    x = fraction*(xstar - b*y)
    f = (xstar - b*y - x)/ell
    w, r = (y0/z0)**2, y0**(2*k) * z0**(2*(n-k))
    small = xstar/alpha < Q(9, 8)
    if small and w > Q(9, 8):
        return
    D = alpha + beta*r
    P = x/D
    h, j = P-1, w-1
    dy, dz, df = y*h, z*j, a*(y-f)
    dx = -ell*df - b*dy
    assert dx == a*(1-x) + b*(1-y*P)
    dr = r*(p*dy/y + d*dz/z)
    dD = beta*dr
    dP = dx/D - P*dD/D
    dw = gamma*w*(dy/y - dz/z)
    A, g, sigma = a*y/f, gamma*w, beta*r/D
    c, F, B = b*y/D, ell*f/D, d*sigma*P
    dA, dg = A*(dy/y - df/f), gamma*dw
    dF = F*(df/f - dD/D)
    dB = B*(dr/r + dP/P - dD/D)
    # Doubled symmetric diagonal for tangent weights sqrt(F/A), 1, sqrt(B/g).
    m1 = -2*A + dF/F - dA/A
    m2 = -2*(c + p*sigma*P)
    m3 = -2*g + dB/B - dg/g
    gauge = 3*dD/D - dx/x - (p-gamma)*dy/y - (d-gamma)*dz/z
    L = 1+p-gamma
    base = (m1+m3+gauge, m2+m3+gauge, m1+m2+gauge)
    assert base == (
        -2*(a+gamma)-h,
        -2*gamma-2*c-p*sigma*(1+P)+d*sigma*j,
        -a-c-(a+b)/x+L*(1-P)-2*p*sigma+(2*d*sigma-d+gamma)*j,
    )
    A0 = d+gamma-2*gamma*d
    adjusted = tuple(q - 2*gamma*dD/D for q in base)
    assert adjusted == (
        -2*(a+gamma)-h-2*gamma*sigma*(p*h+d*j),
        -2*gamma-2*c-p*sigma*((1-2*gamma)+(1+2*gamma)*P)+sigma*d*(1-2*gamma)*j,
        -a-c-(a+b)/x+L*(1-P)-2*p*(1-gamma)*sigma-2*gamma*p*sigma*P
        +(sigma*A0-(1-sigma)*(d-gamma))*j,
    )
    s = d/gamma
    assert s >= Q(13, 5) and 2*s-1-1/gamma > Q(8, 5)
    assert c == b/beta*sigma*w**int(s)
    assert s.denominator == 1
    assert adjusted[1] < -c
    if small:
        assert max(adjusted) < dx/x
        return "small"
    if s > 4 or w <= 1:
        assert max(adjusted) < 0
        return "base"
    change = gamma*(P-w)/2
    e13, e23, e12 = adjusted
    assert e13+change < 0 and e12+change < 0
    t = y0/z0
    cross_square = F*A*(t+1/t-2)
    assert cross_square == (1-a)*c*(t-1)**2/t
    assert cross_square <= Q(2, 27)*c*w
    assert (e13+change)*e23 > cross_square
    return "scaled"


def constants():
    # Bound (3) on five intervals, using the two endpoints of the first.
    assert 100**5 * Q(8, 5)**8 < 8**13
    bounds = (Q(27, 4096), Q(27, 256)*Q(3, 5)**5,
              Q(256, 3125)*Q(2, 3)**6, Q(3125, 46656)/7)
    assert max(bounds) < Q(1, 100)
    # exp(2) > 7 and exp(.7) > 2 by truncation.
    from math import factorial
    assert sum(Q(2)**i/factorial(i) for i in range(6)) > 7
    assert sum(Q(7, 10)**i/factorial(i) for i in range(5)) > 2
    assert 1+Q(109, 1000)+Q(1, 100) > Q(10, 9)
    print("First scalar estimate and the small-u bounds passed")
    for s, B, t, r, H, h, K, target in (
        (Q(13, 5), Q(961, 2080), Q(10, 13), 7, Q(4468, 1000), Q(89, 1000), Q(2, 5), -19),
        (Q(4), Q(81, 128), Q(1, 2), 5, Q(2237, 1000), Q(89, 1000), Q(2, 5), -89),
        (Q(4), Q(3, 4), Q(1, 2), 5, Q(2237, 1000), Q(109, 1000), Q(3, 5), -29),
    ):
        assert t == 2/s
        assert B == ((s+Q(1, 2))**2/(8*s) if K == Q(2, 5) else 1-1/s)
        assert H**t.denominator >= r**t.numerator
        assert h**2 < 2*K/100
        discr = (h-B*H*t/r)**2-Q(4, 100)*(1-B*H*(1-t))
        assert discr < Q(target, 10000)
        print("Tangent at", r, "with coefficient", B, "has discriminant", discr)
    for K, left in ((Q(2, 5), Q(11, 26)), (Q(3, 5), Q(3, 4))):
        for L in (left, Q(2)):
            assert 2*(L-K) >= (L-Q(1, 2))**2
    j = Q(1, 8)
    assert j*j/(1+Q(13, 5)*j) == Q(5, 424) < Q(4, 325)
    assert Q(2, 27) < Q(5, 54)
    print("Splitting constants, small ratio and cross term bounds passed")


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    constants()
    counts = dict(small=0, base=0, scaled=0)
    for a, beta in product((Q(1, 2), Q(9, 10)), (Q(1, 100), Q(1, 10), Q(9, 10))):
        for b, exponents, y0, z0, fraction in product(
                (beta/100, Q(1, 20), Q(1)), ((3, 0), (4, 0), (5, 1), (8, 1), (13, 0)),
                (Q(1, 2), Q(1), Q(9, 8)), (Q(1, 2), Q(1), Q(2)),
                (Q(1, 100), Q(1, 2), Q(999, 1000))):
            check = rates(a, b, beta, *exponents, y0, z0, fraction)
            if check is not None:
                counts[check] += 1
    assert min(counts.values()) > 0
    print("Exact sample states by case", counts)


if __name__ == "__main__":
    main()
