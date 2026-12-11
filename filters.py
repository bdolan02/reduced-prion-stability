"""Small exact checks of two filter criteria, including the boundary of (I)."""
from fractions import Fraction as F
from itertools import product


def det(A):
    if not A:
        return F(1)
    return sum((-1)**i * c * det([row[:i]+row[i+1:] for row in A[1:]])
               for i,c in enumerate(A[0]))


def check_linearization():
    count = 0
    for a,b,g,p,beta in product(map(F,['1/10','2/3','1','3']),
                                map(F,['1/7','5']), map(F,['1/10','1/2','1']),
                                map(F,['0','1/3','9/10']), map(F,['1/4','9/10'])):
        J = [[-a-b,-b*(1-beta*p),b*beta*(1-p)],
             [1,-p*beta,-(1-p)*beta],[0,g,-g]]
        c1 = a+b+g+p*beta
        c2 = (a+b)*g+a*p*beta+b+beta*g
        c3 = g*(a*beta+b)
        for x in range(4):
            value=det([[x*(i==j)-J[i][j] for j in range(3)] for i in range(3)])
            if value != ((x+c1)*x+c2)*x+c3 or c1*c2<=c3:
                raise ArithmeticError('linearization')
        count += 1
    print("Exact characteristic polynomial checks on",count,"parameter tuples.")


def criteria(a,b,beta,gamma,p):
    s=(1-p)/gamma
    if s.denominator!=1:
        raise ValueError('test uses integral exponents')
    k=b*abs(1-a)/a
    alpha=1-beta
    R0=(1+b/a)/alpha
    M=(b/a+beta)/(b/max(1,a)+beta/R0**int(s))
    first=b>=k+beta
    second=M*(k/a+beta*s)*(b+k+beta)<=alpha*(b/a+beta)
    return first,second


if __name__=='__main__':
    check_linearization()
    for values,expected in [
            (('2','1','1/2','1/100','0'),(True,False)),
            (('1/10','1/1000000','1/10000','1/100','0'),(False,True)),
            (('1/10','1','1/2','1/100','0'),(False,False))]:
        result=criteria(*map(F,values))
        if result!=expected:
            raise ArithmeticError('criterion mismatch')
        print("a b beta gamma p",*values,"I and II",*result)
