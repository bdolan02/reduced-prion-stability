"""Exact arithmetic for the constants and polynomial in EXCURSIONS.md.

Use python3 -I -B excursions.py. The orbit and analytic inequalities are proved
in the note. No external packages or interval floating point are used.
"""
from fractions import Fraction as F
from math import factorial


def exp_bounds(x, n=15):
    """Rational Taylor enclosure with a geometric upper bound on the tail."""
    x = F(x)
    if x < 0:
        lo, hi = exp_bounds(-x, n)
        return 1 / hi, 1 / lo
    if x >= n + 2:
        raise ValueError("Argument too large for this tail estimate")
    lo = sum(x**k / factorial(k) for k in range(n + 1))
    hi = lo + x ** (n + 1) / factorial(n + 1) / (1 - x / (n + 2))
    return lo, hi


def lo(x):
    return exp_bounds(x)[0]


def hi(x):
    return exp_bounds(x)[1]


def check_entrance():
    assert lo(1) > F('2.7') and hi(1) < F('2.72')
    costs = tuple(map(F, ('0.08', '0.30', '0.73', '1.71')))
    areas = tuple(map(F, ('0.92', '0.74', '0.48', '0.18')))
    for i, (cost, area) in enumerate(zip(costs, areas)):
        e = F('2.72')
        assert (i + F(1, 2)) / 10 + (e**i * (e - 1) - 1) / 25 < cost
        assert lo(-cost) > area
    assert sum(areas) / 5 == F('0.464') > F(9, 20)
    assert hi('1.5') < F(9, 2)
    assert lo('2.4') > 10 and F('6.4') / 100 < F(1, 15)
    print('Entrance and unconditional floor pass')


def check_conditional():
    # J_0 is increasing on [0,10]. Its derivative decreases beyond 10.
    assert F('1.8') * lo(-1) > F('0.6')
    assert 0 < F('1.8') * lo(-1) - F('.65')
    assert F('1.8') * hi(-1) - F('.65') < F('.02')
    assert F('8.5') - 18 * lo(-1) < F('1.9')
    assert F('1.8') - F('.45') * hi(1) > 0
    assert (F('1.8') - F('.45') * lo(1)) * hi('-1.2') < F('.2')
    assert F('1.9') + 2 * F('.02') < 2
    # J_3 is increasing to at least time 6 and decreasing after time 7.
    assert F('1.8') - F('1.35') * lo('-.3') < 1
    k_lo = F('.45') + F('1.35') * lo('-.3')
    k_hi = F('.45') + F('1.35') * hi('-.3')
    assert k_lo * lo('-.4') > F('.6')
    assert 0 < k_lo * lo('-.3') - F('1.07')
    assert k_hi * hi('-.3') - F('1.07') < F('.005')
    assert k_hi * hi('-.4') - F('1.01') < 0
    assert k_hi * hi(-1) - F('.65') < 0
    assert F('12.12') - F('4.5') * lo('-.3') - F('13.5') * lo('-.6') < F('1.392')
    assert F('1.392') + F('.005') < F('1.4')
    print('Both conditional floor estimates pass')


def check_energy():
    assert lo('1.62') > 5 and lo('1.4') > 4 and lo(2) > 7
    assert (F('1.62') + F('1.4')) / (1 - F(1, 20)) < F('3.2')
    assert (F('1.62') + 2) / (1 - F(1, 35)) < F('3.8')
    assert F('2.4') / F('.9') < F('3.2')
    assert F('.6')**2 / 2 < F('.2')
    assert F('.9') * F('.2') / F('.9') == F('.2')
    # Multiply the quadratic discriminant identity by 72 and expand.
    # The array represents 6 * (1 - (1 - q)(1 + q^2/3)/2).
    linear = (3, 3, -1, 1)
    polynomial = [27, 27, 9, 9, 0, 0, 0]
    for i, x in enumerate(linear):
        for j, y in enumerate(linear):
            polynomial[i + j] -= 2 * x * y
    factor = [9, 0, 3, 12, -2, 2]
    assert polynomial == [x - y for x, y in zip(factor + [0], [0] + factor)]
    assert F(3, 16) + F(1, 100) < F(1, 5)
    print('Energy constants and discriminant identity pass')
    assert sum(F(7, 3)**j / factorial(j) for j in range(7)) > 10
    a = F(1, 10)
    assert 65*a >= 6
    assert (2*a - F(3,16)) * (35*a + 6) - 10*a*a == F(3,160)
    assert 60*a*a + F(87,16)*a - F(9,8) == F(3,160)
    print('Time rescaling and endpoint margin pass')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    check_entrance()
    check_conditional()
    check_energy()
