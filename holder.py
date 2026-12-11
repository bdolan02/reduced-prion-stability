"""Rational endpoint and discriminant checks for HOLDER.md."""
from fractions import Fraction as F

rows = """
.12 .4 .635 .2 1.35
.12 .5 .6 .2 1.7
.12 .7 .5 .2 3
.15 .5 .635 .22 1.8
.15 .7 .5 .22 3.5
.225 .5 .635 .25 2.5
.225 .7 .5 .25 3.5
"""
if not __debug__:
    raise RuntimeError("Assertions must be enabled")
for row in rows.strip().splitlines():
    A, G, H, B, k = map(F, row.split())
    u = k/5
    for g in (F(1,10), G):
        m, n = g.numerator, g.denominator
        assert g**m * (1-g)**(n-m) <= u**m * (1-A)**n
    p = G - F(1,10)
    m, n = p.numerator, p.denominator
    assert p**m * (1-p)**(n-m) <= u**m
    d = F(1,2) + 2*k
    a = 5*H*(k+1) - 6*B*k
    b = 6*B*(d-k) - H*(5*d-k-1)
    c = (6*B-H)*d
    q = F(1,2)+k
    assert a > 0 and 4*a*c > b*b
    assert H > 0 and 4*H*B*q > ((B-H)*q)**2
    print(row, 4*a*c-b*b, 4*H*B*q-((B-H)*q)**2)
