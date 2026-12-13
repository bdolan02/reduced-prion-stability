"""Exact rational comparisons supporting Sections 3-6 of PROOF.md.

This file checks scalar arithmetic and rational enclosures at the specified
endpoints. The reductions to these endpoints are proved in the text.
"""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("Enable assertions")


def exp_box(t):
    """Taylor sum through degree 12 with a geometric upper tail."""
    assert 0 <= t < 14
    lo = sum(t**j / factorial(j) for j in range(13))
    hi = lo + t**13 / factorial(13) / (1-t/14)
    return lo, hi


def le(name, used, limit):
    assert isinstance(used, F) and isinstance(limit, F)
    assert used <= limit, (name, used, limit)
    print(name, used, "<=", limit, "slack", limit-used)


def run():
    b,c,beta = F(3,20),F(1,4),F(1,2)
    up,down = F(2,5),F(9,10)
    # Check all exponential/logarithm estimates via rational series on t >= 0.
    assert exp_box(F(1))[1] < 3 < exp_box(F(6,5))[0]
    assert exp_box(F(1))[0] > F(5,2)
    assert exp_box(up/b)[0] > 2/b
    assert exp_box(F(1,2))[0] > F(8,5)
    assert exp_box((down-F(2,3))/b)[0] > 4
    assert c*(up+down) == F(13,40)
    assert exp_box(c*(up+down))[1] < F(7,5)
    print("PASS rational exponential comparisons")

    z = 1+c*(2+up)
    D = 1+beta*(z-1)
    K = D/2
    d = beta*z
    assert z == F(8,5) and D == F(13,10) < F(4,3)
    assert K == F(13,20) and d == F(4,5)
    assert d/D == F(8,13) and 1-1/z == F(3,8)
    assert b+down == F(21,20)
    assert 1-b-up/2 == F(13,20)
    max_R = 1+down/2
    assert max_R == F(29,20)
    q = c*F(7,5)
    assert q == F(7,20)
    print("PASS state bounds and slopes", z, D, K, d, max_R, q)

    # (6), Young with weights 1/6 and 5/6, and (2).
    B_g = 3*b
    assert B_g == F(9,20)
    B_pos, B_other = F(3,50), F(21,50)
    le("(6) positive u", F(3,5)*K*b, B_pos)
    le("(6) all u", F(3,5)*K*(b+down), B_other)
    padding = 3*D/2-2+b*K*(1-1/z)
    assert padding < 0
    print("(7) constant plus correction", padding)

    # d w <= (4/5) u for y >= 3 and v < 0, using u > 1 and e > 5/2.
    assert beta + beta*F(2,5) <= d
    # log(y) <= y/2 by maximizing log(y)/y at e.
    assert b+up/2 == F(7,20)
    I0_g = F(1,5)
    le("(8) large y", (b+up/2)*q*d*F(1,2)*4, I0_g)
    small = b*(1+F(6,5)/2)
    assert small == F(6,25) and -F(1,2)+2*small < 0
    I0_pos = F(17,100)
    le("(9) upper order", small*q*2, I0_pos)
    mix = F(16,5)
    le("(10) moderate u", 2*z, mix)
    le("(10) negative u below -1", beta*F(3,2)*z*2, mix)
    small_z = b*(1+F(1,2)/2)
    assert small_z == F(3,16)
    I0_other = F(12,25)
    le("(11) reversed order", small_z*c*z*mix*2, I0_other)

    # (12), t + t^3/6 >= 2 t^2 / sqrt(6), then use Jensen weights.
    assert 4*F(1,6) >= F(3,4)**2
    assert F(1,2)+F(3,4) == F(5,4)
    weight = F(2,5)
    assert beta*F(4,5)/weight**2 == F(5,2)
    assert F(4,5)/(1-weight)**2 == F(20,9) < F(5,2)
    factor = max_R*(1+d/D)*q**2
    I1_other, I1_pos = F(23,100),F(18,25)
    le("(12) nonpositive u", factor*F(4,5), I1_other)
    le("(12) positive u", factor*F(5,2), I1_pos)

    # Preserve the correlation between the branches in the proof.
    total_g = B_g+I0_g
    branches = {"u <= v": B_other+I0_other,
                "v < u <= 0": B_other+I1_other,
                "v < u and u > 0": B_pos+I0_pos+I1_pos}
    for label, value in branches.items():
        le("(13) "+label, value, F(19,20))
    assert 1-total_g == F(7,20)
    assert 1-max(branches.values()) == F(1,20)
    print("Residual weights for G^2 and K T", 1-total_g, 1-max(branches.values()))
    assert b*340 == 51 and 340-17**2 == 51 and 2*b*340-10**2 == 2
    print("PASS 3/20 matching point, strict square numerator remainder 2")


if __name__ == "__main__":
    run()
