"""Bounds for the integer Taylor checker, in rational arithmetic."""
from fractions import Fraction as F
from math import factorial
if not __debug__:
    raise SystemExit("enable assertions")
B = 2**72
assert sum(F(50**n, factorial(n)) for n in range(111)) > B
assert 3*F(50,64)**26/factorial(26) < F(1,B)
assert sum(F(1,factorial(n)) for n in range(15))+F(16,15*factorial(15)) < 3
assert F(3,24) == F(1,8)
assert 128*F(13,10)*F(1,4)**13/factorial(13) < F(2000000,B)
assert sum(F(1,4)**n/factorial(n) for n in range(12))+2*F(1,4)**12/factorial(12) < F(13,10)
assert F(23611833,B)>F('5e-15') and F(1,B)>F('1e-24')
assert 89 == 84+5
assert (2**97)**2//B+1000 < 2**123
assert 12*(2**122+1)+128 < 2**127
assert 12000*4*B < 2**89
assert 160*B < 2**97 and 9278201*B < 2**97
assert (2**63)*2**28 < 2**97
def high(x):
    assert 0<=x<=1
    return sum(x**i/factorial(i) for i in range(25))+2*x**25/factorial(25)
assert 128*high(F(1,4)+F(214,100000)*F(169,2)) < 204
assert high(F(1,2)) < F(165,100)
for distance,num,den in [(82,1,B),(56,1,B),(33,23611833,B),(18,2,10**8),(10,5,10**5),(4,19,1000)]:
    assert sum(F(distance**i,factorial(i)) for i in range(160)) > F(den,num)
assert 1<<36 < 1<<38 and 24000*(1<<36)<2**53
assert F(27,8) == F("3.375") and F(10907,128)==F("85.2109375")
assert F(2727,32)==F("85.21875") and F(171,2)==F("85.5")
assert F(4600018,10**8)==F(".046")+F(".00000018")
print("PASS degree 25 exponential, force, tube constants, grids and integer sizes")
