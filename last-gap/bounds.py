"""Exact one-variable comparisons for height, speed and the sharper maximum cuts."""
from fractions import Fraction as F

if not __debug__:
    raise SystemExit("assertions required")


def exp(x):
    x = F(x)
    if x < 0:
        a, b = exp(-x)
        return 1/b, 1/a
    assert 0 <= x <= 16
    a = t = F(1)
    for j in range(1, 61):
        t *= x/j
        a += t
    return a, a+t*x/61/(1-x/62)


def lower(x):
    return exp(x)[0]


def upper(x):
    return exp(x)[1]


m = F(1,128)
l = 1-m*m
assert upper(F(5545177444,10**9)) < 256
assert lower(F(1,2)) > 1 and lower(-F(1,2)) > F(3,5)
assert upper(F('8.525')-F('14.1'))*256 < 1
assert F('8.53125')+28 < 37 and lower('5.55') > 257
s = F('14.1')
# exp(A(y)) = (r+1)^2/(4r), r=256 exp(y)>1. Use strict intermediate values.
for end,y,mid,rate in [(200,'-4','.5',141),(400,'-3.375','.96',156),
                       (800,'-2.375','1.84',191),(2000,'-.125','4',372)]:
    gamma = F(end,40000)
    r = 256*lower(y)
    assert r > 1
    assert 4*r*upper(mid)<(1+r)**2
    assert s+(upper(-gamma*s)-1)/gamma < F(mid)
    assert 128*(upper(37*gamma)-1) < rate*37*gamma
    print('PASS q endpoint', end, 'height below',y,'speed coefficient',rate)


def flight(x, y):
    d = F(y)-F(x)
    g = F(1,400)
    margin = g*d*d*(F(1,2)+g*d/6) - (F(76,128)*(-F(y))+F(52,128)*F('5.55'))
    assert margin > 0
    print('PASS flight, x <=',x,'y >=',y,'strict surplus',margin)


flight(-110,'-15.5')
flight(-90,-9)
# New exclusion at h <= -28. Bound Phi(-v) at v=u-m by a fourth-degree polynomial.
u = 28
v = u-m
assert m*u*u > 6 > 32768*upper(-9)
assert v*v/2+v**3/384+v**4/65536-u*u*F(1,2) > 66
assert m*v*v>m and m*v*(1+m*v)/(1-m*v) > F(1,3)
assert 66+F(90,3)>90
print('PASS sharper h > -28 comparison using reverse X')

# For K >= 256, t<.751, G>-9, sufficient gain. For 130<=K<=256, E>K/32768.
for r in [-50*m,F(1)]:
    assert F('1.5')*r*r+2*m/256 < F('.751')*l*(1+r)
    assert l*(1+r)>F('.609')
    for k in (130,256):
        assert k*l*(1+r)*(1-F(k,32768)) > (k+128)*r*r+2*m
assert upper(-F(9,1)/(128*F('.05'))) < F('.249')
assert m*(m*m+4)<F('.032')<F('.001')*130*F('.609')
assert F('.999')*F('.249')*128/3-9*F('.751')>3
assert F('.999')*130*F('.609')/4>2*m*m
assert (130-m)/(1+130*m)>64 and F(130,32768)*64>F(1,4)
assert 256 < 32768*lower('-4.85') and 130 < 32768*lower('-5.52')
print('PASS original K < 256 and stronger K < 130, hence y < -5.52')

# Uniform lag in band four with U_*=19. The actual estimate uses an upper bound.
peak_exp = F(19,32768)*(1+19*m)**50
assert 128*l*(1-peak_exp)>19
print("PASS U_*=19 contradiction for gamma >= .02")

assert 128*upper(F(1,4))*F(1,4)**13*2**72 < 2000000*6227020800
assert 128*upper(F('4.226')) < 9000
assert 0 < F('.050001')*F('84.5')+F(1,2**72) < F('4.226')
assert upper(F('0.5')) < F('1.65')
assert upper(F('0.5'))-1 < F('0.7')
assert upper(-10)**5*2**72 < 1
assert upper(-16)**5*2**72 < 1
assert upper(-14)**4*2**72 < 1
assert upper(-11)**3*2**72 < 23611833
assert upper(-9)**2 < F('2e-8')
assert upper(-10) < F('5e-5')
assert upper(-4) < F('.019')
print('PASS log lower bound, force and tube allowances')
