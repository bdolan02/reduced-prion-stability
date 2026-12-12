"""Rational bounds for the all-exponent region. Run with python3 -IB region.py."""
from fractions import Fraction as Q


def upper(u):
    """Upper bound on exp(-u) for u nonnegative."""
    assert u >= 0
    return 1 / (1 + u + u**2 / 2 + u**3 / 6)


def lower_x(t):
    """Lower comparison at an integer time t."""
    if t <= 5:
        return min(1, Q(9, 5) - Q(133, 100) * upper(Q(t, 10)))
    return 1 + Q(8, 15) * (1 - upper(Q(3, 20) * (t - Q(26, 5))))


def lower_drift(t, z, rate):
    denominator = max(1, (1 + z * upper(rate * t)) / 2)
    return lower_x(t) / denominator - 1


def main():
    # Split the reference integral at log(0.2/y).
    coefficient = 2 + Q(2, 225) - Q(24, 25) * Q(47, 100)
    assert coefficient == Q(8762, 5625)
    assert 5 * coefficient**10 < Q(183, 100)**10

    # Comparison constants and the two exponential decay rates.
    assert Q(9, 5) - Q(133, 100) * upper(Q(52, 100)) > 1
    assert 5 * Q(97, 100)**50 > 1
    assert 5 * Q(86, 100)**10 > 1
    assert 183 * 57 > 10000
    assert Q(183, 100) * Q(57, 100) > Q(9, 10)
    print("Kernel, transition and projection constants pass.")
    for z, rate in [(Q(37, 20), Q(0)), (Q(9, 4), Q(3, 100)), (Q(4), Q(7, 50))]:
        assert lower_drift(20, z, rate) > 0
        cost = sum(max(0, -lower_drift(t, z, rate)) for t in range(20))
        assert cost < 4
        print("Z", z, "rate", rate, "decrease below", Q(int(1000*cost) + 1, 1000))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    main()
