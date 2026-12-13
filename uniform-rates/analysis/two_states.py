"""Exact rational arithmetic for the two-state obstruction in BARRIER.md."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Enable assertions")
# State A. X = 20/n, hence X <= 1/10 for n >= 200.
X = F(1,10)
J = 1+X
I2 = (1-X)/(2*J)
gain = F(199,400)*I2-F(2,20)
assert I2==F(9,22) and gain>F(1,10)
need = F(1,10)*3/(J*20)
assert need==F(3,220)
print('State A gap divided by n', gain, 'required -eta*g / n^2 >',need)
# The same join condition at X=1/10 cannot hold with eta>=0 for n>=100.
assert 100*X*F(199,400)*I2-2==F(31,880)
# State B. The limiting slope from below y=1 is used.
X=F(1,4)
x=1-X
z=F(1,4)
D=(1+z)/2
J=1+X
P=x/D
diff=x*X/(3*J)
assert P==F(6,5) and diff==F(1,20)
assert 1+F(3,2)+F(9,8)+F(27,48)>4  # log 4 < 3/2
cost=x*J/X**2*(1-D)/D*F(3,2)
assert cost==F(27,2)
def gap(n):
    return (P-1)*(1/X+need*n**2*diff-F(n,4))-1-cost
assert gap(600)>0 and gap(601)>gap(600)
print('State B lower drift if A passes, n=600', gap(600))
# For A and B, k<=5/4, x>=3/4 and c=k-y/n is strictly above 1.
assert (F(5,4))**2 < 2
assert 1+F(5,4)/x == F(8,3)
assert 1+1+F(1,2)+F(1,6)+F(1,24)>F(8,3)
print('Elementary support and the single past inequality have strict slack.')

