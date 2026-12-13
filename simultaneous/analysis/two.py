"""Rational bound checks for TWO.md, supplemental to the analytical proof."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("Enable assertions")


def ex(t):
    t = F(t)
    assert 0 <= t <= 25
    s = sum(t**i/factorial(i) for i in range(85))
    return s, s + t**85/factorial(85)/(1-t/86)


a, Z, h, th = map(F, ('1e-10', '1.03', '.0051', '.65'))
assert ex(25)[0] > 3/a > ex(2)[1]
assert a*25 < F('1e-8') and a*25**2 < F('1e-6')
assert ex('1.3')[1] < F('1.4')/F('.37')
assert 2*a + 1 - F('.37')/Z*F('1.3') < F('.55')
assert ex(F('.56')/200)[1] < F('1.01')
assert F('1.01')/200 < h
assert 2*Z/F('.94') < F('2.2')
assert F('2.2')**2*F('.2') < 1
assert 1/F(4) > F('.23')
assert F('1.25')*(1-1/ex(4)[0])/Z > F('1.15')
assert (10-4)*F('.15') > F('.55')
assert ex('1.387')[0] > 4
assert F('1.387')*ex(10*h)[1] < F('1.46')
assert ex('1.46')[1]*F('.23') < 1
assert F('.04')/F('1.1') > F('.03')
assert ex('.7')[0]>2 and F('.03')*425 > F('12.7')
assert 425*a*(3 + ex(12)[1]) < F('.02')
assert ex(2)[0]>5 and 425*h*a*14<F('.01')
assert F('.23') > F('.2')*ex('.01')[1]
assert F('.2')*ex('2.4')[0] > F('2.1')
assert Z/ex('3.4')[0]<F('.04')
print("Past segment and first-exit comparisons hold")

n = 1-F('.70')*a
assert n*th*F('.96')>=F('.62') and n*th*F('.98')>=F('.63')
assert 1-th+F('.3')**2/th<F('.49')
assert F('.49')*F('.551')*2*Z*th*th<F('.24')
assert th*F('.55')<F('.36') and th*F('.06')<F('.04')
assert ex('1.08')[1] < 3 and ex('1.37')[1] < 4
assert F('2.2')*F('1.37') > 3
assert F('.46')**2*th**2*2*Z*2 < F('.37')
assert F('.49')*a*(2*th*Z)**2*16 < F('.001')
assert 2*th*F('.56')*h < F('.01')
assert ex('.07')[0]*F('.94')>1
assert th*h*h*(Z*F('1e-6')+a)*Z*16 < F('.001')
assert F('.62')-max(F('.24')+F('.04'),F('.37')+F('.001'))-F('.001')>=F('.24')
assert 1-F('.35')*a-F('.25')-2*F('.001') >= F('.74')
print("Scalar estimates hold")

assert -1+F('.021')+F('1.3')*(2*Z-1)+F('.3')*a*F('.06') < F('.4')
assert F('.94')**9 > F('.988')**50
assert (1-a)*F('.988')/(1+F('.18')*F('2.2')) > F('.70')
assert -1+F('.021')+2*(th*(2*Z-1)-F('.21')*Z)+F('.3')*a*F('.06')<0
assert 3+th*F('.55') < F('3.5')
assert F('.4')/F('.18')<F('2.23')
assert Z*F('1.401')<F('1.5')
assert F('3.83')*h*3<F('.06') and F('3.83')*h*F('2.1')*3<F('.124')
assert 17**2/(1-1/ex(17)[0]) < 290
assert F('1.6')*h*h*4*290<F('.05') and F('1.6')*h*h*4*F('.09')<F('.001')
assert F('1.4')*Z<F('1.5') and ex('1.4')[0]>4
assert 3+F('3.2')*3<13
little_u = 8*h*2+F('2.23')*h/2+56*h*h*F('1.5')
little_v = 8*h*13+F('2.23')*h*3+56*h*h*3
assert little_u < F('.09') and little_v < F('.58')
assert F('4.2')*h*16 < F('.35')
assert F('2.23')*h*F('2.03')*4 < F('.10')
assert th*Z*(1+F('.6')*F('2.1')+F('2.1')*h)*16*h*F('.56')/2 < F('.04')
assert F('3.5')*h*h*2*Z*16<F('.004')
assert F('3.5')*h*h*2*3<F('.001')
assert 216/ex(3)[0]<11 and 2*(Z+F('.25')) < 3
assert F('3.5')*h*h*2*max(Z*11*4,2*3*16)<F('.018')
assert sum(map(F,('.35','.10','.04','.004','.018'))) < F('.52')
print("Moderate-y integral maximum costs for U, V",little_u,little_v)
result = [F(x)-F(y) for x,y in zip(('.74','.24','.63'),('.52','.11','.58'))]
assert result == list(map(F,('.22','.13','.05')))
print("Net G^2, U, V coefficients", *result)
