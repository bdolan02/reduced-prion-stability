"""Exact substitutions in UNIFORM.md. Run python3 -I -B uniform.py."""

from fractions import Fraction as Q
from itertools import product


if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def check(n, j, u, v, q, k, beta, reverse=False):
    """Set gamma = 1/n, p = j/n, y = u^n, z = v^n, f = q^n on the right."""
    gamma, p = Q(1, n), Q(j, n)
    a = k / (k + 1)
    y, z = u**n, v**n
    F = q**n - 1 if q > 1 else q - 1
    Y = y - 1
    b = k / (2 * F) if reverse else 1 / (2 * (1 + abs(Y) + abs(F) / k))
    ell = b / k
    x = 1 - b * Y - ell * F
    assert x > 0
    r1 = v ** (n - j)
    r = u**j * r1
    D = 1 + beta * (r - 1)
    D1 = 1 + beta * (r1 - 1)
    P = x / D
    w = u / v
    dx = a * (1 - x) + b * (1 - y * P)
    dy = y * (P - 1)
    dz = z * (w - 1)
    dF = -(dx + b * dy) / ell
    assert dF == a * (Y - F)
    dD = beta * r * (p * dy / y + (1 - p) * dz / z)
    C = -dD / D
    assert C < 1
    if F > 0:
        H = ((1 + F) * (q - 1) - gamma * F) / (1 + gamma)
        J, dJ = H / gamma, (q - 1) / gamma
    else:
        J, dJ = gamma * F**2 / 2, gamma * F
    assert J >= 0 and (J == 0) == (F == 0)
    # Differentiate the three terms separately.
    rate = (u - 1) * dy / y
    rate += ell / a * (dJ * dF * D - J * dD) / D**2
    rate += beta * (r1 - 1) / D1 * v * dz / z
    A = Y * (u - 1)
    R = ((r - r1) * (u - 1) + D * (r1 - 1) * (v - 1)) / D1
    B = k * A + F * (u - 1) + (F - Y) * dJ - C / a * J
    assert -D * rate / ell == B + beta * R / ell
    assert R >= 0 and (z == 1 or R > 0)
    if F > 0:
        terms = gamma * k * A + gamma * F * u - y * (q - 1)
        assert gamma * B == terms + (1 + gamma - C / a) * H
        assert terms >= (gamma * k - 1 + gamma) * A + gamma * Y - (u - 1)
    if reverse:
        assert k * gamma < 1 and rate > 0
        return
    assert k * gamma >= 1 and rate <= 0
    assert (rate == 0) == (x == y == z == 1)


def main():
    count = 0
    for n in [1, 2, 4, 10, 100]:
        for j, u, v, q, k, beta in product(
            sorted({0, n // 2, n - 1}),
            [Q(1, 2), Q(1), Q(3, 2)],
            [Q(2, 3), Q(1), Q(4, 3)],
            [Q(-1), Q(0), Q(1, 2), Q(1), Q(5, 4), Q(2)],
            [Q(n), Q(2 * n)],
            [Q(1, 10), Q(1, 2), Q(99, 100)],
        ):
            check(n, j, u, v, q, k, beta)
            count += 1
    print("Exact rate identities and signs verified in", count, "cases.")
    check(4, 0, Q(1, 10), Q(1), Q(100), Q(1), Q(9, 10), reverse=True)
    print("Verified a positive derivative below the uniform threshold.")


if __name__ == "__main__":
    main()
