"""Finite rational checks of Section 6 of NOTE.md. Run with assertions enabled. No tests of dynamics or asymptotics."""
from fractions import Fraction as R
from itertools import product
from collections import Counter

cases = Counter()
# Coordinates y, z and f are Nth powers of rational numbers.
# p=m/N and gamma=h/N are rational, so all powers used here are exact.
indices = ((2,0,1),(2,0,2),(2,1,1),(4,1,1),(4,1,3),(4,2,1),(10,1,1),(10,3,2))
base = tuple(map(R,('1/4','4/5','1','11/10','5/4','3/2','2','5/2')))
for (N,m,h),q,s,j in product(indices,base,base,base):
    gamma,p=R(h,N),R(m,N)
    y,z,f=q**N,s**N,j**N
    Y,Z,F=q**h,s**h,j**h
    G=Y-1
    H=(f*F-1)/(1+gamma)-(f-1)
    A=G*(y-1)
    B=(G-F+1)*(y-f)
    W=Y/Z
    r1=s**(N-m)
    r=q**m*r1
    if f>y>1:
        region='f at most 16' if f<=16 else ('y at least 4' if y>=4 else 'other f>y>1')
        assert H<=A+B+G*(f-y)
    else:
        region='other orders'
        assert H<=A+B or (H-A-B)**2<=A*B
    for a,alpha in product(map(R,('1','101/100','2','4','30')),map(R,('1/17','1/2','20/21'))):
        beta=1-alpha
        # Test the maximum allowed d given y,f,z plus a smaller one.
        maxd=beta/max(R(1,100),max(y,f,z)-1)
        for d in (maxd,maxd/101):
            b=a*d
            k=(a-1)*d
            x=1-b*(y-1)+k*(f-1)
            if x<=0:
                continue
            delta=(a-1)/a
            D=alpha+beta*r
            D1=alpha+beta*r1
            P=x/D
            dp=beta*r*(p*(P-1)+(1-p)*(W-1))
            C=-dp/D
            fp=a*(y-f)
            Up=G*(P-1)+k/a*((F-1)*fp/D-H*dp/(D**2))+beta*(r1-1)/D1*(Y-Z)
            E=((r-r1)*G+D*(r1-1)*(Z-1))/D1
            loss=A+(a-1)*B+beta/d*E-delta*C*H
            assert -D*Up/d==loss
            assert C<1 and E>=0 and loss>=0
            assert (loss==0)==(x==y==z==1 and (a==1 or f==1))
            cases['all']+=1
            if a>1 and C>0:
                cases[region]+=1
                if f>y>1:
                    assert beta/d*D/D1*(r1-1)*(Z-1)>=max(1-W,0)*G*(f-y)
                    if f<=16:
                        assert (p*G*(f-y))**2<=4*A*B
                    elif y>=4:
                        assert (r-r1)/D1>=p*beta*r/D
                    else:
                        assert C*(B+G*(f-y))<=B+max(1-W,0)*G*(f-y)
print('Exact identity and sign checks:',cases['all'])
for key in ('other orders','f at most 16','y at least 4','other f>y>1'):
    print('Adverse-term cases,',key,cases[key])
    assert cases[key]>0
