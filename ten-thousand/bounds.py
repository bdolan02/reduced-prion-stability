"""Rational checks for EXTENSION.md, using the series from lower-band/bounds.py."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import ast
import re

if not __debug__:
    raise SystemExit('assertions required')


@lru_cache(maxsize=None)
def exp_bounds(x):
    """Positive Taylor terms and a geometric upper tail after degree 96."""
    if x < 0:
        lo, hi = exp_bounds(-x)
        return 1/hi, 1/lo
    assert 0 <= x <= 50
    x = F(x)
    s = t = F(1)
    for i in range(1, 97):
        t *= x/i
        s += t
    return s, s+t*x/97/(1-x/98)


def lo(x):
    return exp_bounds(F(x))[0]


def hi(x):
    return exp_bounds(F(x))[1]


m = F(1, 128)
g0, g1 = F(1,10000), F(71,320000)
ends = [F(71,8), F(15,2), F(25,4), F(5), F(4)]
assert g0 < F(1,8000) < F(1,5000) < g1 < F(1,4500)
assert ends[-1] == 40000*g0 and ends[0] == 40000*g1
assert all(x > y for x,y in zip(ends,ends[1:]))
print('ok exponent endpoints and overlaps')


def entry():
    # Notation of first-loss/TRAP.md, separate from the chart.
    a, b = F(1,16384), F(1,8404992)
    alpha, beta = F(257,513), F(256,513)
    B, X = b/beta, 2*alpha
    A = a+B
    l, P, J = F('.87'), F('.065'), F('4.39')
    r, L, M, J0 = 34, F('8.2829'), 35, F('3.7')
    R = l-alpha
    T = A*(1-l)/R
    k0, k1 = 1/(X-alpha+alpha*P), 1/(R-alpha*P)
    i, o = F('.994'), F('1.006')
    assert alpha+beta == 1 and A*(X-1)/(X-alpha) == B
    assert a*X == a+b and 0 < alpha*P < R < beta and P < 1
    assert hi(g1*J) < o and lo(-g1*J) > i
    assert A*(1-l) > B*((R+alpha*P)*hi(J)-R)
    c = i/2-(A+T)/(2*r*g0)-g1*(k1/4)**2/F('.8')
    assert c > 0 and c*J**2 > L and F('.8')*P**2 > L*g1
    # Positive definiteness of the minorant in |Y|, |q|, |d0|.
    N = B*(hi(J)-1)/(J*g0)
    U = B*alpha*hi(J)/R
    Dinv = (1+P)/l
    assert i > Dinv/4 and i > 1/(4*l)
    assert g0/4 > B*alpha*hi(J)+alpha*(T+B)
    A1 = i*(i-Dinv/4)
    A2 = k0*(g0/4-B*alpha*hi(J)-alpha*(T+B))
    C1 = max(o+(A+T)/g0,r*N)
    C2 = max((A+T)/g0,1/(4*l)+r*N)
    C3, C4 = g1*o*k1/4+U*C2, r*U
    minor = A1*A2-C3**2/4
    det = r*minor-(A1*C4**2+A2*C1**2+C1*C3*C4)/4
    assert A1 > 0 and minor > 0 and det > 0
    # Additional certificate from weighted Young inequalities. Use the deliberately
    # coarser exp(J) < 81 and round all five coefficients against the claim.
    assert hi(J) < 81
    Uw = B*alpha*81/R
    Nw = B*80/(J*g0)
    assert A1 > F('.683')
    assert k0*(g0/4-B*alpha*81-alpha*(T+B)) > F('.0000082')
    assert max(o+(A+T)/g0,r*Nw) < F('1.835')
    assert g1*o*k1/4+Uw*max((A+T)/g0,1/(4*l)+r*Nw) < F('.000213')
    assert r*Uw < F('.000892')
    t, v, w = F('1.835'), F('.000213'), F('.000892')
    assert F('.683') - t/20 - 50*v == F('.5806')
    assert F('.0000082') - v/200 - w/2000 == F('.000006689')
    assert r - 5*t - 500*w == F('24.379')
    print('ok weighted Young remainder .5806 .000006689 24.379')
    # Upper bound at a hypothetical maximum of the normalized population.
    x0 = 1-F(M-1,513)-b*M
    T0 = A*(1-x0)/(x0-alpha)
    assert l < x0 < 1 and B <= T0 and 0 < J0 < J
    assert lo(J0) > max((X-alpha)/beta,M*beta/(x0-alpha))
    w = o*J0**2/2+(B*J0+B*(hi(J0)-1-J0)+r*T0**2/(2*(A-B)))/g0
    assert w < L and 257*hi(-2) < M
    for name, margin in [('j face', c*J**2-L), ('q face', F('.8')*P**2-L*g1),
                         ('determinant',det), ('entry',L-w)]:
        n = margin*10**12
        assert n >= 1
        print('ok trap',name,'margin times 10^12 at least',n.numerator//n.denominator)


entry()

# Exponent envelope and new bounds for reverse flow.
assert 128*g1*hi(30*g1) < F('.029')
assert lo('.695') > 2
gmaj = F(1,4500)
assert 128*gmaj*hi(F('.25')+gmaj) < F('.04')
assert 128*gmaj*F('3.5')*hi(F('.25')+F('3.5')*gmaj) < F('.14')
assert hi(3) < 21 and hi('.5') < F('1.65')
assert 2*(hi('.5')-1) < F('1.4')
assert (1+F(1,10**11))**49 < F('1.000001')
for M,B in [('4.5',83), ('5.5',237), ('6.5',657), ('7.5',1790), ('8.5',4900)]:
    assert lo(M)-F(M)-1 > B
print('ok Taylor increment bounds and energy ceilings')

# The constants and panel endpoints are also inspected in the C++ sources.
a = 18-F('4.75')
assert 618-18 == 600
assert max(hi(-2)+1,hi(3)-4) < 17-F(128,500)
assert 1+256*hi('-4.75') < lo(F(150,128))
for i, (C, J) in enumerate(zip([89,105,130,162],map(F,['4.25','5.125','6.375','8']))):
    q = ends[i+1]
    assert J*128*(1-hi(-20*q/40000)) > 2
    assert C*128*(1-hi(-600*q/40000)) > 1200
    slack = 600**2-401-C*(150+a*(F('52.01')+J*a/2))
    assert slack > 0
    print('ok panel',q,ends[i],'cutoff slack with guard',slack)


def arrays():
    # Accept only decimal integer literals in the four arrays.
    data = (Path(__file__).resolve().parent/'levels.hpp').read_text()
    data = re.sub(r'//[^\n]*', '', data).strip()
    pre = '#pragma once'
    assert data.startswith(pre)
    data = data[len(pre):].strip()
    rows = {}
    for name, suffix, length in [('heights','[]',19),('levels','[][19]',17),
                                 ('floors','[][19]',17),('costs','[]',245)]:
        prefix = 'constexpr int '+name+suffix+'='
        assert data.startswith(prefix)
        nums, data = data[len(prefix):].split(';',1)
        assert re.fullmatch(r'[\d\s,{}-]+', nums, flags=re.ASCII)
        arr = ast.literal_eval(nums.replace('{','[').replace('}',']'))
        data = data.strip()
        assert type(arr) == list and len(arr) == length
        for row in (arr if length == 17 else [arr]):
            assert type(row) == list and len(row) == (19 if length == 17 else length)
            assert all(type(v) == int and abs(v) <= 1000 for v in row)
        rows[name] = arr
    assert not data
    return rows


def levels():
    tab = arrays()
    assert tab['heights'] == sorted(set(tab['heights']))
    for n, cost in enumerate(tab['costs'], -320):
        assert 0 < cost <= 150 and 1+256*hi(F(n,16)) < lo(F(cost,128))
    l = 1-m*m
    valid = skip = 0
    for i in range(17):
        M = 2+F(i,2)
        for j, h in enumerate(tab['heights']):
            Y, b = F(tab['levels'][i][j],16), F(tab['floors'][i][j],32)
            if Y == 0:
                assert b == 0
                skip += 1
                continue
            assert -20 <= b < Y < F('-4.75')
            assert m*h-1+hi('-4.75') < 0
            kL, kU = 32768*lo(b), 32768*hi(b)
            Du = 1+m*kU
            assert kL > h and (kL-h)**2 > 2*Du*l*hi(M)
            cost = F('.029')*((M-b)**2/2+F('1.39')*(M-b))
            assert (Y-b)**2*2*l*lo(M) > cost**2*Du
            valid += 1
    assert valid+skip == 17*19
    print('ok',valid,'speed tests,',skip,'unused cells and 245 primitive bounds')


levels()
