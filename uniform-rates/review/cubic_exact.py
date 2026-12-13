"""Independent rational coefficient and quadratic-form checks for CUBIC.md."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("run with assertions enabled")


def pivots(matrix):
    """Diagonal entries after symmetric elimination, all strictly positive."""
    M = [list(map(F,row)) for row in matrix]
    out = []
    while M:
        x = M[0][0]
        assert x > 0
        assert M == list(map(list,zip(*M)))
        out.append(x)
        M = [[v-row[0]*h/x for v,h in zip(row[1:],M[0][1:])] for row in M[1:]]
    return tuple(map(str,out))


large = F(1,10**7)
small = F(1,10**9)
eps = F(1,10**5)
assert small/large == F(1,100)
assert large < F(1,100)
# Negative slope after division by b and contact drop after division by b.
assert max(102,204)*large < F(1,8)
# 2 < log(8) < 3 via the series of exp(1). Terms from 1/3! have ratio <=1/4.
assert (1+1+F(1,2)+F(1,6)/(1-F(1,4)))**2 < 8 < (1+1+F(1,2))**3
assert 2+F(3,2)*2==5 and 5+3==8 and 2*(1+8)<20
assert 13*large<F(1,2)
assert 6*(F(9,4)*20+F(7,2))+F(5,4)+F(1,16)<300
large_margin=F(1,40)-2*large*72000
assert large_margin==F(53,5000)
print('large A margin',large_margin)

# At fixed ell define C=b sqrt(zeta*q)>=0. Then |a b xi q| <=
# 5 sqrt(22) |u| C, and 550 u^2 + C^2/4 dominates by a perfect square.
assert 4*550*F(1,4)==5**2*22
assert 16+F(5,4)+102+2<=122
total=550+max(1,2*122)+2*6
assert total==806
q_fixed=F(3,4)*eps/22
assert F(1,40)-eps*total>F(1,80)
assert q_fixed>F(3,10**7)
print('fixed loss',total,'q^2 coefficient',q_fixed)
assert F(5,4)+F(1,16)+eps*F(5,2)<2
assert F(9,4)+eps*(F(5,4)+122)<3
assert 32*small*9*F(5,2)<1

# Units s=R/A, t=|q|, h=|r|, w=|v|. Verify the difference
# 12s^2+27t^2+6h^2-w^2/2 - ((2s+3t)(h+w)+2hw+h^2-w^2)
# as a positive definite quadratic via exact Schur complements.
c = -F(3,2)
print('mixed-form pivots',*pivots([[12,0,-1,-1],[0,27,c,c],
                                    [-1,c,5,-1],[-1,c,-1,F(1,2)]]))
# All four branches of the one-sided term.
assert 12 <= 176
assert (12+32)*4==176
assert 12-32*(F(3,2)-1)<0
assert (1-F(3,4))**2/F(3,4)==F(1,12)
last=(12+32)*9**2*12
assert last==42768 and last+24<43000 and 54+176==230
R_margin = F(1,80)-43000*small
q_margin = F(3,10**7)-230*small
assert R_margin==F(12457,10**6)>0
assert q_margin==F(7,10**8)>0
print('small A margins, R^2 and b^3 q^2',R_margin,q_margin)
