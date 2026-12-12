"""Exact endpoint comparisons from ADAPTIVE_JOINT.md. Uses only the standard library."""

from fractions import Fraction as R
from math import lcm


def check(n, beta, a, c, eta):
    """Test one endpoint with gamma = 1/n using the bound independent of b and p."""
    gamma = R(1, n)
    alpha = 1 - beta
    rho = a * (1 + gamma - eta)
    assert n > 1 and 0 < beta < 1 and 0 < a < 1
    assert 0 < c <= 1 and 0 <= eta < 1 + gamma
    assert eta > 0 or c == 1

    m = max(alpha ** (-n), (1 + n * beta) / a)
    bound = alpha + beta * m
    sigma = 1 - alpha / bound
    assert sigma <= 2 * a

    # Raise q(B) to a common power that also clears the exponent 1 - gamma.
    power = lcm(n, rho.denominator)
    q_power = c ** power
    if rho < sigma:
        threshold = alpha / (1 - rho)
        assert alpha < threshold < bound
        exponent = power * rho.numerator // rho.denominator
        q_power *= (bound / threshold) ** power
        q_power *= ((threshold - alpha) / (bound - alpha)) ** exponent

    budget = gamma * a / (1 - a)
    ratio = budget / (1 - gamma)
    assert q_power <= ratio ** power
    assert q_power <= ratio ** (power * (n - 1) // n)

    cost = R(0)
    if eta:
        s = gamma * (1 - c) / (c * eta)
        psi = ((1 + s) ** (n + 1) - 1) / (n + 1) - s
        cost = c * eta * psi
        assert cost <= budget

    print(f"gamma={gamma} beta={beta} a={a} c={c} eta={eta} "
          f"B={bound} sigma={sigma} rho={rho} "
          f"power={power} ratio={ratio} cost={cost} budget={budget} OK")


if __name__ == "__main__":
    check(3, R(1, 2), R(2, 3), R(1), R(0))
    check(4, R(3, 4), R(7, 9), R(1), R(0))
    check(3, R(1, 2), R(3, 5), R(1, 2), R(1, 3))
    check(4, R(1, 2), R(7, 10), R(5, 9), R(1, 4))
    check(3, R(1, 12), R(4, 9), R(2, 5), R(5, 6))
