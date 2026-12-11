"""Verify the entropy derivative for the normalized autonomous ODE when p > 1.

Run with Python 3.9+ and the standard library, e.g. python3 -I -B check.py.

The first check compares polynomials over the integers after multiplying
the chain rule and the proposed derivative by p*P. It treats log(P),
log(V) and J(r/z) as formal variables. The second check estimates the
directional derivative of the entropy itself at selected points, using
closed forms of J for gamma = p and gamma = p/2.

These checks do not verify the calculus, the sign argument over the
whole orthant, compactness, or convergence. See the mathematical proof.
"""

from collections import Counter
from decimal import Decimal, localcontext
from itertools import product


class Polynomial(dict):
    """Sparse integer polynomial with a sorted tuple of symbols per monomial."""

    def __add__(self, other):
        terms = Counter(self)
        terms.update(other)
        return Polynomial({m: c for m, c in terms.items() if c})

    def __neg__(self):
        return Polynomial({m: -c for m, c in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        terms = Counter()
        for i, a in self.items():
            for j, b in other.items():
                terms[tuple(sorted(i + j))] += a * b
        return Polynomial({m: c for m, c in terms.items() if c})


def verify_identity():
    one = Polynomial({(): 1})
    names = "a b beta r y z P w p logP logV J".split()
    a, b, beta, r, y, z, P, w, p, logP, logV, J = (
        Polynomial({(name,): 1}) for name in names
    )
    h, q = P - one, w - one
    D = one + beta * (r - one)
    dx = a + b - (a * D + b * y) * P
    k = p * h - (p - one) * q  # r'/r
    p_times_V = one + (p - one) * w

    # Derivatives, multiplied by p*P, of D*L(P), b*L(y),
    # (a*beta/p)*(L(r)+(p-1)*L(z)), and beta*z*J(r/z).
    chain = p * h * dx - p * P * beta * r * k * logP
    chain += p * P * b * (y - one) * h
    chain += a * beta * P * ((r - one) * k + (p - one) * (z - one) * q)
    chain += beta * p * P * (z * q * J + r * (k - q) * logV)

    # The four dissipation terms. Here z*I(r/z) = r*log(V) - z*J(r/z).
    target = -p * (a + b) * h * h
    target -= beta * p * P * r * (p * P - p_times_V) * (logP - logV)
    target -= a * beta * P * (p - one) * (r - z) * q
    target -= beta * p * P * q * (r * logV - z * J)

    if chain != target or not chain:
        raise ArithmeticError(f"polynomial mismatch: {chain - target}")
    print(f"Exact identity passed with {len(chain)} nonzero monomials per side.")


def entropy_term(t):
    return t - 1 - t.ln()


def primitive(t, p, divisor):
    """Integral from 1 to t of log((1+(p-1)*s**(1/divisor))/p)."""
    c = p - 1
    if divisor == 1:
        v = (1 + c * t) / p
        return p * (v * v.ln() - v + 1) / c
    if divisor == 2:
        root = t.sqrt()
        log_v = ((1 + c * root) / p).ln()
        return t * log_v - (t - 1) / 2 + (root - 1) / c - log_v / c**2
    raise ValueError("no elementary primitive specified for this test")


def entropy(x, y, z, p, a, b, beta, divisor):
    r = z * (y / z) ** p
    D = 1 + beta * (r - 1)
    return (
        D * entropy_term(x / D)
        + b * entropy_term(y)
        + a * beta / p * (entropy_term(r) + (p - 1) * entropy_term(z))
        + beta * z * primitive(r / z, p, divisor)
    )


def compare_derivative(x, y, z, p, a, b, beta, divisor):
    gamma = p / divisor
    r = z * (y / z) ** p
    w = (y / z) ** gamma
    D = 1 + beta * (r - 1)
    P = x / D
    V = (1 + (p - 1) * w) / p
    dx = a * (1 - x) + b * (1 - y * P)
    dy = y * (P - 1)
    dz = z * (w - 1)

    def shifted(step):
        return entropy(x + step*dx, y + step*dy, z + step*dz, p, a, b, beta, divisor)

    step = Decimal("1e-24")
    observed = (shifted(step) - shifted(-step)) / (2 * step)
    I = (r / z) * V.ln() - primitive(r / z, p, divisor)
    terms = (
        (a + b) * (P - 1)**2 / P,
        beta * p * r * (P - V) * (P / V).ln(),
        a * beta * (p - 1) / p * (r - z) * (w - 1),
        beta * z * (w - 1) * I,
    )
    expected = -sum(terms)
    error = abs(observed - expected) / max(1, abs(expected))
    if min(terms) < 0 or error > Decimal("1e-25"):
        raise ArithmeticError((p, gamma, a, b, beta, x, y, z, terms, error))
    return error, expected == 0


def numerical_checks():
    with localcontext() as ctx:
        ctx.prec = 100
        grid = tuple(map(Decimal, ("0.8", "1", "1.2")))
        parameters = list(product(
            map(Decimal, ("1.01", "2", "5", "50")),
            map(Decimal, ("0.1", "4")),
            map(Decimal, ("0.5", "2")),
            map(Decimal, ("0.01", "0.99")),
        ))
        for divisor in (1, 2):
            count = zeros = 0
            maximum = 0
            for p, a, b, beta in parameters:
                points = list(product(grid, repeat=3))
                # Nonstationary points with zero instantaneous dissipation.
                points += [(1 + beta*(s-1), s, s) for s in grid if s != 1]
                for x, y, z in points:
                    error, zero = compare_derivative(x, y, z, p, a, b, beta, divisor)
                    count += 1
                    zeros += int(zero)
                    maximum = max(maximum, error)
            if zeros != 3 * len(parameters):
                raise ArithmeticError("unexpected number of zero derivatives")
            print(f"gamma = p/{divisor}: {count} numerical comparisons, {zeros} zero derivatives.")
            print(f"Maximum absolute error / max(1, |prediction|) = {maximum:.4E}")


if __name__ == "__main__":
    verify_identity()
    numerical_checks()
