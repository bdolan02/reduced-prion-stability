"""Exact polynomial checks for ROBUSTNESS.md, using only the standard library."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise SystemExit('assertions required')


def determinant(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def linear(a, b, beta, p, g):
    return (
        (-a-b, -b*(1-beta*p), b*beta*(1-p)),
        (1, -beta*p, -beta*(1-p)),
        (0, g, -g)
    )


# Each matrix entry and each stated characteristic coefficient has degree
# at most one separately in every parameter. The determinant uses three
# factors. Four distinct values in each variable verify the identities.
for a, b, beta, p, g, r in product(range(4), repeat=6):
    A = a+b
    c1 = A+beta*p+g
    c2 = b+a*beta*p+(A+beta)*g
    c3 = g*(b+a*beta)
    L = linear(a, b, beta, p, g)
    matrix = [[r*(i == j)-L[i][j] for j in range(3)] for i in range(3)]
    assert determinant(matrix) == r**3+c1*r**2+c2*r+c3
    assert c1*c2-c3 == (A*b+g*(A*A+b*beta)+g*g*(A+beta)
                         +beta*p*c2+(A+g)*a*beta*p)
print('PASS characteristic polynomial and Hurwitz identity')

# Here x = D P and b Y = A - a D. Multiply the frozen energy derivative
# by P to clear its denominator. Separate degrees are at most two.
for a, b, D, P, y in product(range(3), repeat=5):
    A = a+b
    dx = A-a*D*P-b*y*P
    bY = A-a*D
    assert dx+b*y*(P-1) == A-a*D*P-b*y
    assert (P-1)*dx+P*(b*y-bY)*(P-1) == -A*(P-1)**2
print('PASS sum equation and frozen energy derivative')

# The limiting kernel vector has last coordinate b. The fast block
# has trace -(a+b) and determinant b. All separate degrees are at most two.
for a, b, beta, z in product(range(3), repeat=4):
    L = linear(a, b, beta, 0, 0)
    vector = (b*beta, -a*beta, b)
    assert all(sum(x*y for x, y in zip(row, vector)) == 0 for row in L)
    assert L[0][0]+L[1][1] == -a-b
    assert L[0][0]*L[1][1]-L[0][1]*L[1][0] == b
    D = 1+beta*(z-1)
    assert a+b-a*D-b*z == (b+a*beta)*(1-z)
print('PASS limiting kernel, fast block and extremum condition')

tau, delta, omega = F(1, 8192), F(1, 16384), F(512)
V, Q = (1+omega)/(tau+delta*omega), (tau/delta-1)/(tau/delta+omega)
a, b, beta = delta, Q/V, omega*Q/(1+omega*Q)
assert (V, Q) == (F(4202496, 257), F(1, 514))
assert (a, b, beta) == (F(1, 16384), F(1, 8404992), F(256, 513))
assert tau*V == 1/(1-beta) and delta*V+Q == 1
assert a*beta == 256*b and 2*Q == F(1, 257)
print('PASS central normalization and kernel slope')
