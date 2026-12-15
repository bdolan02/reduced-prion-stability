"""Exact scalar inequalities in PAIR.md. No orbit integration."""
from fractions import Fraction as F
from pathlib import Path
from itertools import product

if not __debug__:
    raise RuntimeError("assertions required")
HERE = Path(__file__).resolve().parent


def exact(*values):
    return tuple(map(F, values))


hf, yf, lf, s0, rf = map(F, (HERE/'right.txt').read_text().split())
q0, q1 = F(10907,128), F(2727,32)
rad, delta = exact('1e-22', '.001125')
assert s0 == 0 and 0 < rf-rad-F(4,25)*q0 < rf+rad-F(4,25)*q0 < delta
assert rf+rad < F(4,25)*q1
assert q0/40000 == F('.0021302734375') == F(10907,5120000)
assert q1 == F('85.21875')
print('PASS fixed left endpoint 10907/5120000 and fold overlap')

h0, v0, vi, R = exact('.06','.016','.002','.0016')
A, C, Vh, B, F1, E, G = exact('1.113','.065','.06','.343','.235','.149','.336')
L = F('.046')
assert G*h0*h0 + F1*delta + C*vi < vi
assert (G*h0*h0 + F1*delta)/(1-C) < R
assert hf+rad + h0 + A*v0 + E*h0*h0 < F('-5.91')
assert F('14.66')+F('5.91')/2 > F('16.5')
assert G*h0*h0 + F1*delta + C*v0 < F('.0026')
assert max(v0, F('.0026'))+R < F(1,32)
assert F(1,32)*(F(7,4)-F(11,8)) < F(1,64)
assert F(1,32)*(F(3,4)-F(1,2)) == F(1,128)
print('PASS vertical contraction, clipped graph, first mark and inner slopes')

cap, level, bend, rate = exact('.025','.117','1.25','.45')
dmax = level*delta
assert rate*cap*cap/2 > dmax
assert bend*cap == F(1,32)
detmax = F('1.04')*C+Vh*A
trace = F('.96')-F('.036')
assert detmax < F('.14') and trace > F('.92') and (trace**2 > 4*detmax)
assert detmax/(trace/2) < F('.31')
print('PASS two roots, reduced derivative bound 1/32 and transverse multipliers')

for s, p, a, c in product([F(3,4),F(11,8)], [-L,L], [-A,-F('.99')], [-F('.036'),C]):
    assert F('-1.275') < (1+s*p)*a - s*c < F('-.85')
    assert 0 < 1+s*p < F('1.1')
assert F('1.275') + F('.1') == F(11,8)
assert F('.85') - F('.1') == F(3,4)
assert R+11*dmax < F('.0031') < v0
print('PASS strict descent alternative with transverse margin 1/10')

for k, step, out in [(11,14,F('2.5')), (F('2.5'),4,F('.4')), (F('.4'),4,F('.4'))]:
    assert 1+A*k < step < 32
    assert C*k+L*step < out*(1-F(step,32))
assert 1-A*F('.4') > F('.55')
print('PASS capture estimates 11 -> 5/2 -> 2/5 -> 2/5')

slope = L+F('.00000018')
assert slope < F.from_float(.04601) < F.from_float(.0461)
offset = F.from_float(.0008)
for width in map(F.from_float, (.000803,.000801)):
    assert offset-width < -F('5e-7') and offset+width > R+F('5e-7')
assert '85.2109375,85.21875' in (HERE/'cover.cpp').read_text()
assert 'q1=2727*(scale/32)' in (HERE/'rescaled/recheck.cpp').read_text()
print('PASS two shifted comparisons and the dyadic section interval')
