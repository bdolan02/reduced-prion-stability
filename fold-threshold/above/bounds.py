"""Rational arithmetic for the signed return comparison in TWO_CYCLES.md."""
from fractions import Fraction as Q

if not __debug__:
    raise SystemExit("assertions required")

a, b = Q(67892,2048), Q(67897,2048)
assert (a,b) == (Q('33.150390625'),Q('33.15283203125'))
g0, g1 = Q('0.000828765891437608503154'), Q('0.000828765891437608503155')
assert Q('32.5') < a < 40000*g0 < 40000*g1 < b < Q('33.15625')
assert b/40000 == Q(67897,81920000) == Q('.00082882080078125')
d = Q('.00036')
assert Q('5.25') < Q('5.3041') < 6400*g0 < b*Q(4,25) < Q('5.3041')+d < Q('5.31')
print('PASS exponent joins and r gap <', d)
h, slope, t = Q('.022'), Q('.084'), Q('.18')
assert d < Q('.75')*h*h
assert -Q('4.08') < -Q('4.045')-h < -Q('4.044')+h < -Q('4.02')
assert Q('3.13')/Q('.91')**2*h < slope and t*h < Q('.008')
assert Q('3.1')*Q('.008')+Q('.30')*d < Q('4.02')-Q('3.995')
assert 12+Q('3.995')/2 > Q('13.75')
assert Q('.31')*Q('.008')+Q('.14')*d < Q(1,64)
print('PASS graph, window and elapsed time bounds')
assert 6 > 12*Q('.31')**2 and 12*Q('.14')**2*d < Q('.000085')
for alpha, cost, gain in [(Q(13,4),Q('.175'),Q('.0825')),(5,Q('.44'),Q('.31'))]:
    assert Q('.14')+(alpha-3)*Q('.14') <= cost
    assert Q('3.30')+(alpha-3)*Q('.13')-Q(13,4) >= gain
    assert 5-Q('4.60') >= Q('.40') >= gain
    assert (cost+Q('.000085'))/gain < Q('2.13')
assert Q('2.13')*slope < t
print('PASS both output slopes for each input sign')
motion = Q('3.1')*t+Q('.30')*slope
height = Q('.31')*t+Q('.14')*slope
assert motion == Q('.5832') < 1
assert height == Q('.06756') < t*(1-motion)
assert min(Q('3.30')-3,5-Q('4.60'),5-4) >= Q('.30')
assert 5*t < 1
print('PASS forward invariance and second strict comparison')
