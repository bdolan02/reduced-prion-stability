"""Exact arithmetic spot checks of the uniform small-exponent argument."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
if not __debug__:
    raise RuntimeError("Need assertions")
stats=Counter()
# The ceiling on aZ is obtained pointwise in a,b,gamma.
for b in (F(1,10**6),F(1,201),F(1,7),F(1)):
    for a,gamma in product((b/100,b/100000),repeat=2):
        x=1+b/a
        Z=1+a/b+gamma*x/b
        assert a*Z==a+(a*a+gamma*(a+b))/b < b/8
        assert a*(1-2*Z)+3*b/4 > b/2
        assert 6*(1+a/b+gamma*x/b) <= F(606,100)+F(6,100)*x
        assert 1+a/b+gamma*100/b<3
        stats["scale_estimates"]+=1
# For any y/Y=q^n and p=m/n, D(y)/D(Y)=1-v+v q^m,
# with v=beta Y^p z^(1-p)/X_f. Reparameterize by v and X_f.
# We sample the full [0,1] including both saturation endpoints.
for n,m in ((2,0),(3,1),(4,3),(5,5),(8,4)):
    for b,ratio,v,X,U,root in product((F(1,1000),F(1)),(F(0),F(1,100)),
                         (F(0),F(1,4),F(1)),(F(1,4),F(1),F(3)),
                         (F(3,5),F(1),F(7,4)),(F(1,2),F(1),F(5,4))):
        a=b*ratio
        Y=1+ratio*(1-X)
        assert Y>F(1,2) and a*X+b*Y==a+b
        V=root**n
        D=1-v+v*root**m
        x,y=X*U,Y*V
        P=U/D
        xp=a+b-a*x-b*y*P
        yp=y*(P-1)
        Eprime=(1-1/U)*xp+b*(y-Y*D)*(P-1)
        assert Eprime==-(a+b)*(U-1)**2/U-b*Y*(D-1)*(V/D-1)
        assert (D-1)*(V/D-1)>=0
        xi,eta=x-X,y-Y
        N=xi+b*eta
        Np=xp+b*yp
        assert Np==-N+(1-a)*xi
        assert 2*N*Np<=-N*N+xi*xi
        assert Eprime<=0
        stats["frozen_identities"]+=1
# The quadratic for X cannot hold when sqrt(X)>=10.
assert 94*10**2-500*10-606>0 and 2*94*10-500>0
for key in sorted(stats):
    print(key,stats[key])
print("Exact samples only. Continuous comparison and uniform constants use the written proof.")
