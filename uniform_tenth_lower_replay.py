"""Independent rational verification of the lower comparison for lambda >= 20.

Use t and X as the interval coordinates. The hypotheses left by the prior
theorems are 1/10 <= a <= 1/8, 0 < gamma <= 1/10, gamma < 1-p <= 1,
and 0 < beta < 1.
This calculation concerns 0 < y < 1 and D <= x < 1 on complete trajectories.
The aim is 5 H < 2 L0, with the derivative estimate in RATIO_TWENTY (3).

History gives 1 + lambda X <= t (1 + lambda)^(9/10). Thus X <= 39 t/50
and 1/lambda <= min(1/20, t/(1-t)). Minimizing the tenth power after
division by (1 + lambda)^(9/10) gives the second exclusion test at
lambda = (9 - 10 X)/X for X > 0. The minimum is
10^10 (1-X) X^9 / 9^9, increasing up to X = 39/50 and zero at X = 0
by continuous extension.

For s = t^(1/4) we have L0 = s(1+s^2) M/2 <= (1-y)/(-log t) using
-log(s^2) <= (1-s^2)/s. Monotonicity in gamma gives F/M <= g <= F/L0.
The range s <= 1/4 has an analytic bound checked in small_s().

From 10 ell >= n, bound 10 T below by
min(n,eta) I1 + max(eta-n,0) (I1-I2).
Jensen uses the densities 2v and 3v^2 with means 2/3 and 3/4, respectively.
Indeed I1-I2 = x J h times the integral of v^2/((1-Xv)(1+hv)^2).
Both reciprocal factors after extracting the densities are log-convex.
These estimates and 1/(10a) >= 4/5 give the two terms in the bound on
lambda X T/(aJ) below. This contribution is favorable because x >= D.

Use B >= max(0, 1 - lambda X T/(aJ)), 0 < C <= lambda (1-g)/J.
For H = B(B+CX)/(B+C), the difference of H(1-sqrt(D))^2 and
B X(x-D)/x - C D X^2/x is (B x - (B+C X)sqrt(D))^2/(x(B+C)).
Thus 5H < 2L0 suffices by RATIO_TWENTY (4) for y < z < 1.
The other z cases follow there from g < 1 and R/m >= (1-D)^2.
"""

from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt

if not __debug__:
    raise RuntimeError("Enable assertions for the interval proof")

CAP = Q(39, 50)
START = Q(1, 256)
KNOTS = (START, Q(3, 20), Q(2, 5), Q(1, 2), Q(1))

# Expanded coefficients in ascending powers. Check both sides at each knot.
PIECES = (
    (184, 0, 0),
    (121, 480, -400),
    (185, 160, 0),
    (270, -150, 280),
)


def coefficient(i, t):
    a, b, c = PIECES[i]
    return (a + t * (b + t * c)) / 100, (b + 2 * c * t) / 100


def small_s():
    # (1+lambda)^(9/10)/lambda decreases for lambda > 0.
    assert 21**9 < (20 * CAP) ** 10
    for i, (l, u) in enumerate(zip(KNOTS, KNOTS[1:])):
        cl, dl = coefficient(i, l)
        cu, du = coefficient(i, u)
        assert 0 < cl <= cu and min(dl, du) >= 0
        if i:
            assert cl == coefficient(i - 1, l)[0]

    # For 0 < s <= 1/4 we have g <= 2 c s^3 < 3/50.
    g = Q(3, 50)
    assert 2 * coefficient(0, Q(0))[0] / 64 < g
    # B <= 1 gives H <= X + 1/C. Bound this by 3t using t <= 1/256.
    assert CAP + (1 / (1 - START) + CAP * g) / (1 - g) < 3
    # 5H < 15 s^4 < s <= 2 L0.
    assert Q(15, 64) < 1


@lru_cache(maxsize=8192)
def values(t):
    powers = [t**i for i in range(10)]
    m = sum(powers)
    n = sum(i * v for i, v in enumerate(powers)) / m
    grid = 2**48
    j = isqrt(isqrt((t.numerator * grid**4) // t.denominator))
    s = Q(j, grid)
    assert 0 < s and s**4 <= t < Q(j + 1, grid) ** 4
    return m, n, s * (1 + s * s) * m / 2


def test(i, l, u, left, right):
    """Return 0 to bisect, 1 or 2 for exclusion, 3 for the strict bound."""
    assert KNOTS[i] <= l < u <= KNOTS[i + 1] and 0 <= left < right <= CAP
    upper = min(right, CAP * u)
    if left > upper:
        return 1
    if 10**10 * (1 - left) * left**9 > 9**9 * u**10:
        return 2

    _, nl, L = values(l)
    mu, nu, _ = values(u)
    cl, dl = coefficient(i, l)
    cu, du = coefficient(i, u)
    gl, gu = l * cl / mu, u * cu / L
    if gu >= 1:
        return 0
    assert 0 < gl <= gu
    # c' is affine on each piece. n increases by the variance identity.
    eta = 1 + l * min(dl, du) / cu
    x = 1 - upper
    b = 20 * left  # lower bound for lambda X, distinct from the ODE parameter

    # Each x/(1-rX) decreases in X. The remaining factors increase in b.
    first = Q(2, 5) * min(nl, eta) * x / (1 - 2 * upper / 3) * b / (1 + 2 * b * gu / 3)

    def factor(g):
        return g * (b / (1 + 3 * b * g / 4)) ** 2

    # The derivative in g has the sign of 1 - 3 b g/4.
    second = (
        Q(4, 15)
        * max(0, eta - nu)
        * x
        / (1 - 3 * upper / 4)
        * min(factor(gl), factor(gu))
    )
    B = max(0, 1 - first - second)
    rho = Q(1, 20) if 21 * u >= 1 else u / (1 - u)
    C = (1 - gu) / (rho + upper * gu)
    assert C > 0 and 0 <= B <= 1
    # H = B(B+CX)/(B+C) increases in B and X and decreases in C.
    return 3 if 5 * B * (B + C * upper) < 2 * L * (B + C) else 0


def cover(i):
    lo, hi = KNOTS[i : i + 2]
    stack = [(lo, hi, Q(0), CAP, 0)]
    count = [0] * 4
    area = Q(0)
    while stack:
        l, u, left, right, depth = stack.pop()
        outcome = test(i, l, u, left, right)
        if outcome:
            count[outcome] += 1
            area += (u - l) * (right - left)
            continue
        if depth >= 50 or sum(count) > 50000:
            raise ArithmeticError(("unresolved", i, l, u, left, right))
        if 3 * (u - l) >= right - left:
            middle = (l + u) / 2
            stack.extend(
                (
                    (l, middle, left, right, depth + 1),
                    (middle, u, left, right, depth + 1),
                )
            )
        else:
            middle = (left + right) / 2
            stack.extend(
                ((l, u, left, middle, depth + 1), (l, u, middle, right, depth + 1))
            )
    assert area == (hi - lo) * CAP
    print(lo, hi, *count[1:], sum(count))
    return area, count


if __name__ == "__main__":
    small_s()
    print("analytic 0 < t <= 1/256")
    print("t_lo t_hi linear_exclusion power_exclusion strict leaves")
    rows = [cover(i) for i in range(len(PIECES))]
    area = sum(v for v, _ in rows)
    assert area == (1 - START) * CAP
    totals = list(map(sum, zip(*(counts for _, counts in rows))))
    print("all", *totals[1:], sum(totals))
    print("interval area", area)
