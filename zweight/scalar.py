"""Check the scalar inequalities in ZWEIGHT.md using exact rational arithmetic.

Run from the repository root with python3 -I -B zweight/scalar.py.
"""

from fractions import Fraction as Q
from math import factorial


if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")


def exp_bounds(argument):
    """Taylor through degree 30, then a geometric bound on the positive tail."""
    x = Q(argument)
    assert 0 < x < 10
    partial = sum(x**k / factorial(k) for k in range(31))
    tail = x**31 / factorial(31) / (1 - x / 32)
    return partial, partial + tail


def lower_exp(x):
    return exp_bounds(x)[0]


def upper_exp(x):
    return exp_bounds(x)[1]


def check_orbit_bounds():
    # Upper bounds in log coordinates.
    assert lower_exp(3) > 20 and lower_exp(".75") > Q("2.1")

    # Excursions below 1/5, for all p.
    assert Q(".98")**100 > Q(1, 9)
    assert Q("2.1") / lower_exp(".16") < Q("1.8")
    assert 10 + 8 * Q(15, 155) + 2 < 13 and lower_exp(2) > 5

    # Excursions below 1/8, for p >= 1/2.
    assert Q("2.1") / 8 < Q(".6")**2
    assert upper_exp(".83") < Q(7, 3)
    assert 10 * (1 - Q(".75") * Q(".83")) == Q("3.775")
    assert lower_exp("2.1") > 8 and Q("2.1") + Q("3.775") < 6

    # q < 20 gives a positive quadratic coefficient for F.
    assert upper_exp(".16") < Q("1.2")


def check_neighborhood():
    # Common bounds for A, C, J, T and z in the local argument.
    lo, hi = Q(".998"), Q("1.002")
    assert 1 / upper_exp(".001") > lo and upper_exp(".001") < hi
    k_lo = Q(".085") + Q(".26") * lo
    k_hi = Q(".085") + Q(".26") * hi
    assert Q(".344") < k_lo and k_hi < Q(".346")
    assert Q(".342") < k_lo * lo**2 and k_hi * hi**2 < Q(".348")
    assert lo**2 > Q(".995") and hi**2 < Q("1.005")

    q_max = hi * Q(".002")
    assert q_max / 100 * (1 + 2 * hi**2) < Q(".001")
    assert 1 - q_max / 20 > Q(".999")
    correction = Q(".1") * hi * (2 * hi - 1)
    assert correction < Q(".101") and hi + correction < Q("1.103")

    # Each row lists rho, the square cost, the v^2 coefficient, the two
    # mixed-term intercepts (before and after the square), and the p endpoints.
    branches = [
        (".7", ".137", ".175", ".054", ".085", "0", ".5"),
        (".5", ".070", ".256", "-.146", "-.130", ".5", "1"),
    ]
    for row in branches:
        rho, cost, v2, before, after, p_lo, p_hi = map(Q, row)
        assert rho**2 / Q("3.6") / Q(".999") < cost
        assert Q(".1") * lo**2 - Q(".001") - cost * Q(".101")**2 >= Q(".096")
        assert Q(".342") - cost * Q("1.103")**2 >= v2
        assert before + 2 * cost * Q("1.103") * Q(".101") < after

        # The coefficient bounds are affine. The determinant is concave.
        # Test p=1/2 for both continuations, even though rho=.7 there.
        for p in (p_lo, p_hi):
            left = (1 - rho) * lo**2 - p * hi**2 - Q(".348")
            right = (1 - rho) * hi**2 - p * lo**2 - Q(".342")
            assert max(abs(left), abs(right)) < before + Q("1.005") * p
            u2 = Q(".096") + Q(".995") * p
            mixed = after + Q("1.005") * p
            determinant4 = 4 * v2 * u2 - mixed**2
            assert determinant4 > 0
            print("rho", rho, "p", p, "determinant times four", determinant4)


if __name__ == "__main__":
    check_orbit_bounds()
    check_neighborhood()
    print("All scalar checks passed")
