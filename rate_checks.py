"""Rational scalar checks for THIRD.md, LARGE.md and SMALLER.md, Python 3 standard library."""
from fractions import Fraction as F
from math import factorial


def third():
    s = F(13, 5)
    v = s - 1
    assert v**2 - v - 1 < 0 and 1 - 1/s < F(2, 3)
    # The two comparisons in (1), raised to the fifth power.
    assert 32 * (1 - 1/s)**8 < 1
    assert (4 * (1 + 1/s))**5 * (s - 1)**8 < s**13
    assert 4 * F(1, 6) > F(2, 3)**2
    assert 16 * 2 > 5**2
    assert F(4, 3) > F(8, 7)**2 and 2 > F(7, 5)**2
    # Each pair is a polynomial identity of degree at most two.
    # The three distinct rational evaluations prove each identity.
    for g in map(F, range(3)):
        t = 1 - g
        m0 = 1 / (3 * (1 + 2*g))
        assert (F(2, 3) + t*m0 - t) * (1 + 2*g) == 2*g**2
        diff = (1+g)/3 + F(8, 7)*(1+g/2) - 2 + 2*m0
        assert 21 * (1 + 2*g) * diff == 3 - 3*g + 38*g**2
        assert (1+g)/3 + F(7, 5)*(1+g/2) - F(5, 3) - g == F(1, 15) + g/30
    print("THIRD passed both power bounds, radical comparisons and three identities")


def large():
    tenth = F(1, 10)
    assert F(1, 3) * (F(1, 3) + 1) < F(9, 10)
    assert F(4, 3) / F(18, 100) < 8
    slope = 2*tenth + tenth / F(8, 5)
    assert slope == F(21, 80)
    assert (1 + 2*tenth) / (1-slope) < 2
    assert (10 + 2*tenth) / (1-slope) < 14
    assert 14 / F(9, 5) < 8
    e = F(8, 3)
    assert sum(F(1, factorial(i)) for i in range(5)) > e
    assert e**2 > 5 and e**5 > 10**2 and e**10 > 22
    assert F(21, 2) / (1 - F(1, 22)) == 11
    assert F(4, 5) + F(1, 5) == 1 and F(5, 8) < F(4, 5)
    # The second derivative of the joint cost is smallest at the upper end.
    assert F(5, 12) / F(1, 2)**3 - F(6, 5) > 0
    costs = []
    for g in (F(1, 5), F(1, 2)):
        k = 6*g/5
        assert 0 < k <= 1 and k * (1-g)/g < 1
        cost = (1-k)**2/(4*k) + k*(1-g)/2 + g
        assert cost == 5/(24*g) - F(1, 2) + 19*g/10 - 3*g**2/5 < 1
        costs.append(str(cost))
    print("LARGE passed the excursion and logarithm bounds")
    print("Joint costs at the endpoints:", ", ".join(costs))


def smaller():
    def lower(x):
        return sum(x**i / factorial(i) for i in range(8))

    assert lower(F(5, 3)) > 5 and lower(F("2.32")) > 10
    assert lower(F(1)) + F(9, 8*factorial(8)) < F("2.72")
    assert F("2.72")**5 / F(".85") < 180
    c = F(".215")
    assert (F("5.15") - 1 + F(1, 180) + (1 - F(1, 180**2))/6)/20 > c
    assert F(1, 3) * (F(1, 3) + 2) < F(".9")
    assert 1 + F(".1") + F(".1")/3 < F("1.16")
    assert F(".1") + F(".05")**2 / (4*F(".05")) == F(".1125")
    for row in ((".05", ".85", ".05", "1.16", "10.9"),
                (".1", ".7", ".1125", "1.42", "13.7")):
        g, h, j, D, threshold = map(F, row)
        slope = 2*g + j/(2*h)
        assert slope < 1 and (1+j/6)/(1-slope) < D and D+c < 2
        assert F("2.32") + (D-c)**2/(F(".09")*D) < threshold
    assert F(8, 3)**10 > 1000
    assert 2 * (F(1, 3) + F(1, 81)) > F(".69")
    assert F("13.7")*F(".05") == F(".69") - F(".005")
    assert (1 - F("1.005")/2) / (F(".05")*F(".999")) < 10
    print("SMALLER passed the entrance, two excursion and power bounds")


if __name__ == "__main__":
    third()
    large()
    smaller()
