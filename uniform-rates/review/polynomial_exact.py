"""Independent rational coefficient audit for POLYNOMIAL.md."""
from fractions import Fraction as F
from itertools import product
from math import factorial

if not __debug__:
    raise RuntimeError('assertions required')


def exp_lower(v):
    return sum(F(v**i,factorial(i)) for i in range(21))


# Recheck the SMALL_EXPONENT input X<=100 when a,gamma<=b/100.
delta = F(1,100)
assert delta+delta**2+delta*(1+delta)<F(1,8)
assert exp_lower(4)>8
assert 6*(1+delta)/100+6*delta+F(5,10)<1
# At X>=100 divide by X. The right side decreases with X.
eps = F(1,10**7)
assert eps<delta
assert 1+1/delta+1==102
# At worst b=1 after dividing the two errors by b.
drop = eps*(4096*(1+102*eps)+204)
mean = 102*eps+F(204,4096)
assert drop<F(1,8) and mean<F(1,8)
print('maximum z comparison, drop/b <=',drop,'mean excess/b <=',mean)
assert 4*(1+F(1,2))<=6
assert exp_lower(7)>408 and exp_lower(3)>8
assert F(5,2)+6+7<16
assert 6+7==13 and 6+3==9 and 2*(1+9)==20
assert 13*eps < F(1,2)
# For 0<=x<1/2 one has exp(x)<=1/(1-x)<2.

# Frozen dissipation identity. Treat D_f, v=y/Y and U as independent.
# After clearing U*D_f, the difference is of degree <=2 in each variable.
# Interpolation at three distinct rational points per variable is exact.
points = (F(1,1000),F(1),F(1000))
for U,v,D in product(points,repeat=3):
    drift=(1-1/U)*(1-v*U/D)+(v-D)*(U/D-1)
    assert drift==-(U-1)**2/U-(D-1)*(v/D-1)
print('frozen derivative identity checked on tensor grid of 27 points')
root = F(5,4)
assert 16*root==20 and 20<5**2
assert 1-F(20,40)>=F(1,40)
assert 20*6==120
integral = 6*((root+1)*20+(2*root+1))
total = integral+root+root/20
assert integral==291 and total<300
print('upper coefficient integral',integral,'whole derivative',total)
damping = F(5,2)
diagonal = F(300*120)
cross = 300+damping*120
cost = diagonal+cross**2/(4*damping)
margin = F(1,40)-2*eps*cost
assert (diagonal,cross,cost)==(36000,600,72000)
assert margin==F(53,5000)>0
print('completed square cost',cost,'strict R^2 margin',margin)
