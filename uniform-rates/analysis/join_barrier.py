"""Rational regression for the left derivative at the current profile join."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Assertions required")


def log_bounds(x):
    assert 1 <= x <= 7
    v=(x-1)/(x+1)
    lo=sum(2*v**i/i for i in range(1,81,2))
    return lo, lo+2*v**81/(81*(1-v*v))


def integral_floor(h, order):
    J=1+h
    x=F(2,5)
    X=1-x
    if order==1:
        z=log_bounds(J)[1]/h if h else 1
        return x*J/(X+h)*(log_bounds(1/x)[0]/X-z)
    assert order==2
    return x*J/(X+h)*(log_bounds(J/x)[0]/(X+h)-1/J)


def test(n,eta,panel,i1,i2,ratio=F(3)):
    assert panel[1]<=ratio*F(3,5)
    h0,h1=panel
    assert i1<=integral_floor(h0,1)
    assert i2<=integral_floor(h1,2)
    pi=F(n*199,400)
    slack=F(3,5)*(eta*i1+(pi-eta)*i2)-1-1/ratio
    assert slack>0
    print("lambda",ratio,"n >=",n,"eta >=",eta,"h",str(h0),str(h1),"slack >=",slack)


assert F(14,5)**19<4**18
test(19,1,(F(0),F(3,2)),F(351,1000),F(225,1000))
test(19,1,(F(3,2),F(9,5)),F(436,1000),F(2117,10000))
test(22,0,(F(0),F(9,5)),F(0),F(2117,10000))
assert F(5,2)**21<F(7,2)**20
test(21,0,(F(0),F(3,2)),F(0),F(225,1000),F(5,2))
print("This is a pointwise obstruction only.")

