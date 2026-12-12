"""Verify the six polynomial identities used in ASYMMETRIC.md, over Z.

Each variable has degree at most four on each side after substitution.
A polynomial of degree at most four in each variable vanishing on this
five-point tensor grid is zero, by the univariate root bound applied one
variable at a time. The grid includes zero, so all expressions below
are already cleared of denominators. No differential equation is solved.
"""
from fractions import Fraction
from itertools import product


def verify(a, H, beta, q, U, V):
    # H = (d+beta)/a. The identities require no relation between beta and q.
    d = a*H-beta
    L = (1-a)*H
    R = d+L
    c, e = L+q, q*R
    upper = U*(1+d*V)-V*(c+e*V)
    lower = V*(1-d*U)-U*(c-e*U)
    # Multiply the extremal inequalities after the exponential estimates
    # by 1+RV and 1-RU, respectively.
    return (
        a*U*(1+R*V)+(1-a)*(U*(1-beta*V)-H*V)-q*V*(1+R*V) == upper,
        a*V*(1-R*U)+(1-a)*(V*(1+beta*U)-H*U)-q*U*(1-R*U) == lower,
        1+d*V-R*V*(c+e*V) == (1-V)*(1+R*e*V)+V*(1+R)*(1-L-e),
        upper+lower == (U+V)*(1-c-e*(V-U)),
        lower == (1-R*U)*(V-c*U)+L*U*(V-R*U),
        (1-V)*c+V*(L+e)-(c+e*(V-U)) == q*(R*U-V),
    )


def criterion(a, b, beta):
    d = b/a
    L = (1-a)*(d+beta)/a
    R = L+d
    return R, L+(beta/d)*max(1, R)


if __name__ == "__main__":
    for values in product(range(5), repeat=6):
        if not all(verify(*values)):
            raise ArithmeticError(values)
    print("6 polynomial identities verified on the full 5^6 interpolation grid")
    F = Fraction
    examples = (
        (F(1, 10), F(1, 300), F(1, 60), F(29, 60), F(19, 20)),
        (F(1, 10), F(1, 100), F(1, 200), F(209, 200), F(3989, 4000)),
        (F(3, 5), F(3, 10), F(1, 4), F(1), F(1)),
        (F(8, 11), F(8, 11), F(1, 3), F(3, 2), F(1)),
    )
    for a, b, beta, R, bound in examples:
        if criterion(a, b, beta) != (R, bound) or bound > 1:
            raise ArithmeticError((a, b, beta))
        print(f"a={a} b={b} beta={beta} R={R} criterion={bound}")
