"""Exact example checks for AREA.md, DIFFERENCE.md and BARRIER.md.

The finite substitutions here test formulas. The interval proof is in barrier.py.
Run with python3 -I -B extension_checks.py.
"""
from fractions import Fraction as F
from itertools import product


def check(test, detail):
    if not test:
        raise ArithmeticError(detail)


def area_bounds(a, g, R):
    S = max(0, 2*(1-a-g))
    left = 1+1/R-2*a
    margin = 2*g-S*(R-1)
    check(left <= 0 or left**2 <= 4/R, "first area test")
    check(margin >= 0, "second area budget")
    residual = g*R+1-margin
    check(g*R <= 1 or residual <= 0 or residual**2 <= 4*g*R, "second area test")


def area_rates(a, g, R, p, w, sigma, P):
    # Relax c to zero and (a+b)/x to a in the three old rates.
    d, L = 1-p, 1+p-g
    h, j = P-1, w-1
    S = max(0, 2*(1-a-g))
    q = min(max(d-2*a, g), 1/w)-g
    eta = S-q
    U = sigma*(p*h+d*j)
    old = (-2*(a+g)-h,
           -2*g-p*sigma*(1+P)+d*sigma*j,
           -2*a+L*(1-P)-2*p*sigma+(2*d*sigma-d+g)*j)
    rates = (-2*(a+g)+(eta-1)*h+q*j-U,
             -2*g-2*p*sigma*P+eta*h+q*j,
             -2*a+(L-eta)*(1-P)-p*sigma*(1+P)+(q+g-d+d*sigma)*j)
    change = -U + S*h - q*(P-w)
    check(rates == tuple(v+change for v in old), "common derivative")
    check(rates[0] < 0 and max(rates[1:]) <= 0, (a, g, R, p, w, sigma, P))
    return rates


def area_examples():
    triples = [(F(1, 100), F(1, 4), F(4, 3)), (F(1, 100), F(1, 10), F(99, 89)),
               (F(1, 8), F(1, 2), F(2)), (F(1, 2), F(1, 4), F(2)),
               (F(3, 4), F(1, 4), F(9)), (F(1, 2), F(1, 2), F(8)),
               (F(1, 4), F(1, 2), F(5, 2)), (F(9, 10), F(1, 4), F(8)),
               (F(1, 32), F(1, 3), F(3, 2)), (F(1, 8), F(3, 4), F(4))]
    values = []
    for a, g, R in triples:
        area_bounds(a, g, R)
        for v in (0, F(1, 4), F(3, 4)):
            p = v*(1-g)
            cuts = (F(1, 9999), F(1, 2), F(1), min(R, 1/max(1-p-2*a, g)), (1+R)/2, R)
            for w, sigma, u in product(cuts, (0, F(1, 3), F(2, 3), 1), (0, F(1, 2), 1)):
                values.append(area_rates(a, g, R, p, w, sigma, u*(1-sigma)*R))
    print("Relaxed area substitutions including repetitions", len(values))
    print("Maximal rates in order 13, 23, 12", *(max(col) for col in zip(*values)))
    a, g, b, beta = F(1, 100), F(1, 4), F(1, 1000), F(7, 40)
    area_bounds(a, g, F(99, 74))
    R = (1+b/a)/(1-beta)
    check(R == F(4, 3), "area example")
    t = (1-a)*b/a**2
    print("Area endpoint", F(99, 74), "and example R, K1, K0", R, t+beta/g, t+beta/a)


def energy_examples():
    a = F(1, 100)
    for b, beta, cap in [(F(1, 10**9), F(1, 10), 41000),
                         (F(1, 10**35), F(1, 2), 13*10**29)]:
        d, alpha = b/a, 1-beta
        k, R = (1-a)*d, (1+d)/alpha
        check((1+d/beta)*R**100 < cap, "difference ceiling")
        check(k*cap < alpha*a, "difference test")
        check(k/a+beta/a > 1 and a*beta/b > 1, "earlier tests")
        check(R < 2 or R*beta/k > F(100, 9), "kinetic range")
        print("Difference example", b, beta, "with", k*cap, "<", alpha*a)

    lam, delta, mu, tau, h = F(101, 1000), F(1, 10), F(1), F(2), F(1000)
    R = lam*tau/(delta*mu)
    V, Q = (mu+lam*h)/(tau+delta*h), (R-1)/(tau/delta+h)
    a, b, beta = delta/mu, Q/V, h*Q/(1+h*Q)
    check((V, b, beta, R) == (1, F(1, 1000), F(1, 2), F(101, 50)), "normalization")
    k = (1-a)*b/a
    M = (b/a+beta)/(b+k*a/(a+R-1)+beta/R**10)
    check(k*M > (1-beta)*a and k/a+beta/a == F(509, 100), "separation")
    print("Excursion example R, K1, K0", R, k/a+beta/a, k/a+beta/a)


if __name__ == "__main__":
    area_examples()
    energy_examples()
