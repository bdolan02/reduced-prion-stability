"""Separate checks of the PAST constants and matching profiles."""
from ast import Assign,literal_eval,parse
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path

if not __debug__:
    raise RuntimeError('run with assertions enabled')


def exp_bounds(x):
    # Bernoulli bounds with directed rounding by repeated squaring.
    m = 32
    n = 2**m
    S = 10**32
    assert 0 < x < n
    a = (S*(1+x/n))//1
    b = -((-S/(1-x/n))//1)
    for j in range(m):
        a = a*a//S
        b = (b*b+S-1)//S
    return F(a,S), F(b,S)


theta = F(33,40)
A = F(1,18)
X0 = F(2,5)
E0 = 1-F(1,20)
L = F(5,2)
assert 1/L==X0
rho = 1/((1-A)*E0)
k = 1/((1-theta)*(1-A))
assert rho == F(360,323) and k==F(720,119)
chord = X0*(exp_bounds(rho)[1]-1)
assert chord<F(819280,10**6)<theta
print("chord upper",chord)
r = (1-theta)*(1+4)
assert r==F(7,8)
t = 1+r*19
assert t==F(141,8)
assert exp_bounds(F(2))[1] < t < exp_bounds(F(23,8))[0]
gap = 16*19-(k*F(23,8))**2
assert gap>0 and 160+4<200
print("square margin at 19",gap)

# Compactify lambda by lambda/(1+lambda) and compare rectangles by area.
# No subdivision at parameter endpoints or selection of test points.
source = Path(__file__).resolve().parent.parent / 'strip'
rows, = (literal_eval(node.value) for node in parse((source/'low_fourteenth.py').read_text()).body
         if isinstance(node,Assign) and getattr(node.targets[0],'id',None)=='ROWS')
high = [tuple(map(int,s.split())) for s in (source/'high_rows.txt').read_text().splitlines()]


def rect(a,b,l,h,c):
    assert 0<=a<b<=1000 and 0<=l and (not h or l<h) and c>0
    return (F(a,1000),F(b,1000),F(l,1+l),F(h,1+h) if h else F(1),c)


def area(R):
    a,b,c,d,*_ = R
    return max(0,b-a)*max(0,d-c)


def intersect(R,T):
    a,b,c,d,_ = R
    i,j,k,l,_ = T
    return max(a,i),min(b,j),max(c,k),min(d,l)


def tiling(R):
    assert sum(map(area,R))==1
    assert not any(area(intersect(z,w)) for z,w in combinations(R,2))


lowrects = []
for a,b,l,h,p in rows:
    assert min(p)>0 and (h is None or h>0)
    lowrects.append(rect(a,b,l,h,p[-1]))
highrects = []
for a,b,l,h,c,m,*psi in high:
    assert 35000<=c<=100000 and 0<m<10000
    assert 1<=len(psi)<=401 and psi[0]==psi[-1]==min(psi)==0
    highrects.append(rect(a,b,l,h,c))
tiling(lowrects)
tiling(highrects)
pairs = []
extra = 0
for (i,R),(j,T) in product(enumerate(lowrects),enumerate(highrects)):
    U = intersect(R,T)
    if area(U):
        assert R[-1]==T[-1]
        pairs.append((i,j,U))
    elif U[0]<=U[1] and U[2]<=U[3] and R[-1]!=T[-1]:
        extra += 1
assert sum(area(U) for i,j,U in pairs)==1
assert {i for i,j,U in pairs}==set(range(len(lowrects)))
assert {j for i,j,U in pairs}==set(range(len(highrects)))
print("low",len(lowrects),"high",len(highrects),"positive-area matching pairs",len(pairs))
print("matching normalized area",sum(area(U) for i,j,U in pairs))
print("other pairs with unequal constants touching on boundary only",extra)

# Additional comparison proposed by the high-side author.
assert exp_bounds(F(4))[1] < (1+L)/A == 63
assert 1+63*(1-theta)<63
s,r,u = F(61,10),F(101,100),F(1,500)
assert k<s and 1+2*F(1,4000)<r
assert r*s/4000 < u
loss = 2*s/1000+s**2*r**2/(2000*(1-u))
assert loss < F(32,1000) < 1-E0
print("D >= 1 comparison loss below",loss)
