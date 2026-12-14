"""Integer comparison from the level y=-18 to the impossible ceiling -79/16."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from pathlib import Path
import re

if not __debug__:
    raise SystemExit('assertions required')

S = 1 << 20
U = 1 << 30


def ceiling(a, b):
    return -((-a)//b)


def k_bound(j):
    # Upper endpoint of 32768 exp(j/16).
    s = v = F(1)
    for i in range(1, 65):
        v *= F(-j, 16*i)
        s += v
    q = 32768*S/s
    return ceiling(q.numerator, q.denominator)


levels = [k_bound(j) for j in range(-287, -78)]
assert len(levels) == 209


@lru_cache(maxsize=None)
def speed(g):
    assert 0 < g <= F(1, 1250)
    z = F(isqrt((30*g*S*S).__floor__())+1, S)
    assert 30*g <= z*z and z < F(1, 6)
    c2 = 128**2 * (1-z/2)**2 * (2*g) * (1-z/3)
    return isqrt((c2*S*S).__floor__())


def reaches(g, B, u):
    # H >= B, x <= -u, y = -18.
    assert -52 <= B <= 128 and u >= 18
    c = speed(g)
    X = B*S - S//1024
    energy = int(g*(u-18)**2*U/2)
    for K in levels:
        L = X
        for _ in range(32):
            if L <= -128*S:
                return False
            change = (L-K)*U // (16*(128*S+K))
            end = energy + change
            if end <= 0:
                return False
            roots = isqrt(energy*U) + isqrt(end*U)
            a, b = S*U, 8*c*roots
            assert b > 0
            # X-L covers the loss over time a/b.
            if 128*b*(X-L) >= (128*S-L)*a:
                X, energy = L, end
                break
            L = X-ceiling((128*S-L)*a, 128*b)
        else:
            return False
    return True


def column(name):
    s = (Path(__file__).resolve().parent/'edges.hpp').read_text()
    row, = re.findall(r'constexpr int '+name+r'\[\]=\{([^}]+)\};',s)
    return list(map(int,row.split(',')))


edges = column('edges')
caps = [column(key) for key in ('topB','leftA','middleA','rightA')]
assert len(edges) == 17 and all(len(row)==16 for row in caps)
assert F(7,10**6) < F(edges[0],2560000) < F(1,131328)
assert F(edges[12],2560000) == F(1,2500)
assert F(edges[-1],2560000) == F(1,1250)
assert 1368 * 2**39 < 2**53 and 32 * 2**45 < 2**53
def lower_exp(x):
    s = v = F(1)
    for i in range(1, 41):
        v *= x/i
        s += v
    return s


assert F(257)/lower_exp(F(17,4)) < F('3.86')
assert F(257)/lower_exp(F(1)) < 95
assert 1/lower_exp(F(17,4)) + F(13,4) < 4 < 17-F(128,500)
assert 1/lower_exp(F(18))/128 < F(1,1024)
for n in range(16):
    g = F(edges[n],2560000)
    assert edges[n] < edges[n+1]
    cap, left, mid, right = (row[n] for row in caps)
    assert 9 < cap <= 128 and 18 < min(left,mid,right) <= max(left,mid,right) <= 1368
    assert reaches(g, cap, 18)
    for B,u in zip((-52,-8,9),(left,mid,right)):
        assert reaches(g, B, u)
    print(f'{n:02d} gamma floor {g}   H below {cap}   -x below {left}, {mid}, {right}')
print('PASS 64 upper bounds at the contact and all exponent joins')
