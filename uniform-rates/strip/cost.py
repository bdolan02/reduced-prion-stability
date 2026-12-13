"""Exact D<=x tilt and short-history certificate, using rational bounds.
A row supplies 1000 gamma endpoints, lambda endpoints (upper 0 means
infinity), 10000 c(1), 10000 M and 10000 psi at 1+i/100.
Combinatorial coverage of the input rows is checked separately.
"""
from fractions import Fraction as F
from math import factorial, isqrt
from functools import lru_cache
from collections import Counter
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")

S = 10**12
stats = Counter()


def down(v):
    assert isinstance(v,(int,F))
    return F((v*S)//1, S)


def up(v):
    return -down(-v)


@lru_cache(None)
def logs(t):
    assert t >= 1
    h = (t-1)/(t+1)
    v = sum(2*h**i/i for i in range(1, 18, 2))
    return down(v), up(v+2*h**19/(19*(1-h*h)))


@lru_cache(None)
def above_exp(x):
    assert 0 <= x < 15
    return up(sum(x**i/factorial(i) for i in range(14))+
              x**14/factorial(14)/(1-x/15))


def neg_exp(x):
    assert x >= 0
    return down(max(F(0), 1-F(x)/64)**64)


def lower_A(t, a):
    L = 14*logs(t)[0]
    return down(L*sum((L*a)**i/factorial(i+1) for i in range(5)))


def lift(D, y, Ylog, G, l, r):
    """Lower bound on 14 k/y, given D1 >= D and y_current >= y."""
    assert l > 0 and y > 1
    dt = F(1, 16)
    ratio, integral = F(1), F(0)
    for i in range(1, 17):
        E = above_exp(G*(Ylog+i*dt))
        D = down(D*neg_exp(max(F(0), E-1-G*E)*dt)-G*E*dt)
        if D <= 0:
            break
        h = 1/y
        for _ in range(3):
            top = 1-y*h/14
            cap = 1+(top/l if top >= 0 else top/r if r else 0)
            h = down(ratio*neg_exp(dt*max(F(0), cap/D-1)))
            if h*y <= 1:
                break
        if h*y <= 1:
            break
        ratio = h
        integral += dt*ratio*(1-i*dt/13)
    return 1+F(12,13)*integral


@lru_cache(None)
def endpoints(t, u, a, c):
    y,Y=t**14,u**14
    A=lower_A(t, a)
    m=down(lower_A(u,a)/(Y-1))
    g=down(c*t*m/14)
    mup=up(4/(1+t**3+t**6+t**9))
    return y,Y,A,m,g,mup,14*logs(u)[1]


def passed(X,U,t,u,psi,peak,q,a,G,l,r,c,M):
    y,Y,A,m,g,mup,Ylog=endpoints(t,u,a,c)
    L=max(l,down((y/14-1)/U))
    for j in range(7):
        if r and L>r:
            stats['infeasible' if j==0 else 'lag impossible']+=1
            return True
        Cmin=down(m/(1+L*U*c*u*m/14))
        Cmax=up(mup/(1+L*X*c*t*mup/14))
        J=down(L*g/(1+L*U*g))
        B=down(L*Cmin+3*psi*(1-U)*X/(14*M**3))
        cost=up(3*peak*(Y-1)*(1-X)/(13*L*M**3))
        base=1+J*A+B-cost
        slope=(2-Cmax-q*(U if q>0 else X)**2/M**3
               -3*peak*U/(13*L*M**3)-(B+Cmax)*U/(1-U))
        z=1
        for i in range(1, 9):
            z=z*(i-G)/(i+1)
            base+=z*X**i
            slope+=z*(i+2)*X**i
        base,slope=down(base),down(slope)
        extra=min(slope,F(0))**2/4-base
        if extra<0:
            stats['direct' if j==0 else 'lag sign']+=1
            return True
        if not A:
            return False
        v=(F(isqrt(((slope*slope-4*base)*S*S)//1)+1,S)-slope)/2
        D=down((1-U*(1+v))/(1+U**2*extra/A))
        if D<=0:
            return False
        f=lift(D,y,Ylog,G,L,r)
        Lnew=down((f*y/14-1)/U)
        if Lnew<=L:
            return False
        L=Lnew
    return False


def check(row):
    a,b,l,r,c,M,*values=row
    assert 0<=a<b<=1000 and 0<=l and (r>l or not r)
    assert 0<c and 0<M<10000 and values[0]==min(values)==values[-1]==0
    a,G=F(a,1000),F(b,1000)
    c,M=F(c,10000),F(M,10000)
    l,r=F(l),F(r)
    stats['rows']+=1
    area=F(0)
    for i,(p,f) in enumerate(zip(values,values[1:])):
        if not p+f:
            continue
        assert l>0 and b<=250
        stats['segments']+=1
        t0=1+F(i,100)
        slope=F(f-p,100)
        q=(t0+F(1,100))*max(0,slope)/14
        assert q < M*(2-4/(1+t0**3+t0**6+t0**9)+3*(1-G)*M/2)
        stack=[(F(0),M,t0,t0+F(1,100),0)]
        while stack:
            X,U,t,u,depth=stack.pop()
            lo,hi=sorted(F(p,10000)+slope*(v-t0) for v in (t,u))
            q=slope*(u if slope>=0 else t)/14
            if passed(X,U,t,u,lo,hi,q,a,G,l,r,c,M):
                area+=(U-X)*(u-t)
                continue
            if depth>=18:
                raise ArithmeticError((row[:6],i,float(X),float(U),float(t),float(u)))
            if U-X>=5*M*(u-t):
                z=(X+U)/2
                stack.extend(((X,z,t,u,depth+1),(z,U,t,u,depth+1)))
            else:
                z=(t+u)/2
                stack.extend(((X,U,t,z,depth+1),(X,U,z,u,depth+1)))
    assert area==M*sum(bool(p+f) for p,f in zip(values,values[1:]))/100


if __name__=='__main__':
    data=Path(sys.argv[1] if len(sys.argv)>1 else 'high_rows.txt')
    for line in data.read_text().splitlines():
        check(list(map(int,line.split())))
    assert stats['rows']>0
    print('D <= x correction accepted')
    for name in sorted(stats):
        print(name,stats[name])

