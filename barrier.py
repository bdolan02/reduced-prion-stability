"""Rational upper bounds in the filter difference argument in BARRIER.md.

Run with python3 -I -B barrier.py. No third-party packages or input.
"""
from fractions import Fraction as F
from itertools import product

ONE = F(1)
A = F(1, 10)
STEP = 2**16


def require(test, detail):
    if not test:
        raise ArithmeticError(detail)


def upper_root(x, degree):
    """Outward rounding to a multiple of 1 / STEP by integer powers."""
    target = x.numerator * STEP**degree
    den = x.denominator
    low, high = 0, STEP
    while high**degree * den < target:
        high *= 2
    while high - low > 1:
        mid = (low + high) // 2
        if mid**degree * den < target:
            low = mid
        else:
            high = mid
    require(high**degree * den >= target, (x, degree))
    return F(high, STEP)


def certify(a0, a1, g0, g1, b0, b1, beta0, beta1):
    """Return the number of z intervals, or zero for the simple energy bound."""
    R = (1 + b1/a0)/(1-beta1)
    c = 1 + (1-a1)/(a1+R-1)
    P = upper_root(R**g0.denominator, g0.numerator)
    M = max(1/(a0*c), (b0/a0 + beta1)/(b0*c + beta1/P))
    K = (1-a0)*b1/(4*a0*(1-beta1))
    if 4*K*M <= A:
        return 0
    require(beta0 > 0, "low saturation")

    Z = 1 + b1/(a0*beta0)
    r = (1-beta0)/beta0
    limit = min(ONE, 2*Z/(Z+r))
    zeta = min(a0/((1-a0)*K) - r, 1/((10-1/a1)*K))
    require(zeta >= Z, "zeta")
    # Any strict exponent test is sufficient. Try larger exponents first.
    choices = [F(4, 3), F(13, 10), F(5, 4), F(6, 5), F(7, 6),
               F(11, 10), ONE, F(9, 10), F(4, 5), F(3, 4), F(2, 3)]
    nu = next(v for v in choices if (R-1)*v < limit or
              (M/Z)**g1.numerator < (1+limit/v)**g1.denominator)
    m, n = nu.numerator, nu.denominator

    def height_power(z):
        T = ONE if z <= Z else 4*Z*z/(Z+z)**2
        return M**n * T**m

    require(height_power(zeta) <= zeta**n, ("height", nu))

    def cover(left, right, depth):
        H = height_power(left)
        if H < left**n:
            return 1
        # Bound the sum at (height(left), right) by monotonicity of
        # each monomial, without bounding the actual ratio at left.
        w = upper_root(H / right**n, 10*n)
        W = A/g0 * right * sum(w**i for i in range(10))
        theta = (1-beta1)/(1-beta1 + beta1*right)
        cross = K*(W - left/a1) - theta
        if cross <= 0 or cross**2 < 1 + F(4, 9)*K*theta*W:
            return 1
        require(depth > 0, ("upper", nu, left, right))
        mid = (left+right)/2
        return cover(left, mid, depth-1) + cover(mid, right, depth-1)

    return cover(F(0), zeta, 15)


def grid():
    a = [F(i, 1000) for i in (100, 105, 160, 1000)]
    g = [F(i, 1000) for i in (100, 102, 105, 110, 115, 120, 125, 135, 1000)]
    b = [F(i, 1000000) for i in (0, 200, 400, 600, 700, 800, 850,
                                 900, 930, 960, 980, 990, 1000)]
    beta = [F(i, 1000) for i in (0, 150, 300, 400, 450, 480, 495, 500)]
    axes = a, g, b, beta
    for axis, extent in zip(axes, [(A, ONE), (A, ONE), (0, F(1, 1000)), (0, F(1, 2))]):
        require((axis[0], axis[-1]) == extent, "endpoints")
        require(all(l < r for l, r in zip(axis, axis[1:])), "increasing partition")
    for box in product(*(zip(x, x[1:]) for x in axes)):
        yield tuple(value for side in box for value in side)


def main():
    boxes = cells = skipped = 0
    for box in grid():
        leaves = certify(*box)
        skipped += leaves == 0
        cells += leaves
        boxes += 1
    print("Verified", boxes, "parameter boxes, including", skipped, "by the simple criterion.")
    print("Verified", cells, "covering intervals in the remaining boxes.")


if __name__ == "__main__":
    main()
