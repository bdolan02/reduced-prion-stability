"""Numerical sign search under (B), plus exact checks of two obstructions."""
from fractions import Fraction as R
from itertools import product
from math import expm1, log

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled")

z, w, alpha = R(10), R(2), R(1,50)
D=alpha+(1-alpha)*z
E=(z-1)*(z*w**4/D-1)+4*w**3*(z*(w**-3-1)/(-3)-z+1)*(w-1)
assert E == -R(84001,1473)
print('Original weight without exponent restriction, E =',E)
a=b=R(1,1000)
alpha=R(1,2)
x=R(2)
z=R(20)
D=alpha+(1-alpha)*z
E=alpha*(z-1)**2/D
bound=-(a+b)*(x-1)**2/x + R(1,2)*R(1,4)*(1-x/D)-b*(1-alpha)*E
assert bound==R(3847,42000)
print('Original weight without rate restriction, b*y^theta*Uprime >=',bound)

n=cases=0
for s,t,X,alpha,rate in product((1.04,1.2,1.75,2,2.5,3,4,6,8,13),
                                (0,0.2,0.5,1,2,4,6,10),
                                (1.025,1.25,2,4,8),
                                (0.01,0.1,0.5,0.75,0.95),
                                (0.05,0.15,0.4,0.6,1)):
    W=X/alpha
    ell=log(expm1(s*log(W))/(s*(W-1)))/log(W)
    theta=ell/(s+t)
    m=X*(X-1-log(X))/(X-1)**2
    u=t-ell
    v=max(-u,0)
    J=1 if v<=1 else v/(1-W**(-v))-1/(W-1)
    if s<v*J or rate<theta*m:
        continue
    cases+=1
    for w in (0.00001,0.01,0.2,0.5,0.99,1.01,W**.5,W**.9,W):
        assert w<=W
        gap=1-w**s+s*w**ell*(w-1)
        B=expm1(u*log(w))/u if u else log(w)
        Q=w**u*(w**s-1)-s*(w-1)+s*B*(w-1)
        assert gap >= -1e-10*max(1,w**s)
        assert Q>= -1e-10*max(1,w**(u+s))
        n+=1
print('Floating-point parameter grid:', cases, 'passing criterion B')
print('Gap and Q sign tests at',n,'parameter/w tuples, tolerances given in code')
