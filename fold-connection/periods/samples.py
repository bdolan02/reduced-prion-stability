"""Enclose least periods at selected parameters from the certified surface models.

All calculations selecting brackets and testing their endpoints use exact fractions.
The sampled loops illustrate the separate continuous proof.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import floor,ceil
import csv,sys
if not __debug__:raise RuntimeError('enable assertions')
root=Path(__file__).resolve().parents[2]
d=root/'fold-connection'
def seed(name):return list(map(Q,(root/name).read_text().split()))
def pol(a,t):
    result=0
    for c in reversed(a):result=result*t+c
    return result
def values():
    res=[]
    for stem,e in [('curve',Q('8e-11')),('descending',Q('4e-10'))]:
        for row in (d/(stem+'.txt')).read_text().splitlines():
            a,b,*z=map(int,row.split())
            assert len(z)==28
            res.append((Q(a,10000),Q(b,10000),[list(Q(k,10**17) for k in z[j:j+7]) for j in [0,14,21]],e))
    assert len(res)==85
    return res
segments=values()
def fold(r):
    for a,b,ps,e in segments:
        if a<=r<=b:
            u=(2*r-a-b)/(b-a)
            return [pol(p,u) for p in ps]+[e]
    raise ValueError(r)
class Tile:
    def __init__(self,line):
        f,a,b,c,t,e,*v=map(int,line.split())
        assert len(v)==135
        self.a,self.b=Q(a,10000),Q(b,10000)
        self.c,self.t,self.e=Q(c,10**8),Q(t,10**8),Q(e,10**8)
        self.p=v[45:90],v[90:]
    def section(self,r):
        u=(2*r-self.a-self.b)/(self.b-self.a)
        assert -1<=u<=1
        z=self.c+self.t*u
        def reduce(data):
            c=[0]*9
            k=0
            for deg in range(9):
                for j in range(deg+1):
                    c[j]+=data[k]*u**(deg-j)
                    k+=1
            return [x/10**17 for x in c]
        return (z,self.e,reduce(self.p[0]),reduce(self.p[1]))
tiles=[Tile(v) for v in (d/'surface/tiles.txt').read_text().splitlines()]
assert len(tiles)==693
def roots(r,s,ds):
    # Assemble the slab at r and specialize the models to this rational r.
    slab=[t for t in tiles if t.a<=r<t.b]
    assert slab and len(set((t.a,t.b) for t in slab))==1
    data=[t.section(r) for t in slab]
    assert all(z1+e1==z2-e2 for (z1,e1,*_),(z2,e2,*_) in zip(data,data[1:]))
    def level(x):
        for z,e,_,p in data:
            if abs(x-z)<=e:
                return pol(p,(x-z)/e)-s
        raise ValueError(x)
    # The next two routines are the only acceptance tests for an interior sample.
    def signed(x,direction):
        for z,e,l,p in data:
            if abs(x-z)<=e:
                return direction*(pol(p,(x-z)/e)-s)>ds+rho
        return False
    def period(left,right):
        enclosures=[]
        length=0
        for z,e,l,p in data:
            lo,hi=max(z-e,left),min(z+e,right)
            if hi<lo:continue
            length+=hi-lo
            lo,hi=(lo-z)/e,(hi-z)/e
            assert -1<=lo<=hi<=1
            mid=pol(l,(lo+hi)/2)
            err=rho+(hi-lo)/2*sum(j*abs(t) for j,t in enumerate(l))
            enclosures.append((mid-err,mid+err))
        assert length==right-left>0
        return 128*min(x for x,y in enclosures),128*max(y for x,y in enclosures)
    grid=10**11
    x0=round(fold(r)[0]*grid)
    x1=ceil(grid*(data[0][0]-data[0][1]))
    x2=floor(grid*(data[-1][0]+data[-1][1]))
    boxes=[]
    for a,b,direction in [(x1,x0,1),(x0,x2,-1)]:
        # The search uses the predictor. Each final sign test includes
        # the entire certified error and the uncertainty in the level.
        while b-a>1:
            mid=(a+b)//2
            if direction*level(Q(mid,grid))>0:b=mid
            else:a=mid
        center=Q(a,grid)
        dx=Q(1,10**11)
        for i in range(27):
            if signed(center-dx,-direction) and signed(center+dx,direction):break
            dx*=2
        else:raise ValueError(('failed to bracket',r,center,dx))
        boxes.append((center-dx,center+dx,period(center-dx,center+dx)))
    assert boxes[0][1]<boxes[1][0] and boxes[0][2][0]>boxes[1][2][1]
    return boxes[0][2],boxes[1][2]
def extra_fold(s,up):
    a,b=(Q(8),Q(9)) if up==1 else (Q(11),Q(12))
    for j in range(40):
        m=(a+b)/2
        if up*(fold(m)[2]-s)>0:b=m
        else:a=m
    m=(a+b)/2
    dt=Q(1,10**8)
    for sign in (-1,1):
        _,_,v,e=fold(m+sign*dt)
        assert (v-s)*up*sign>e
    _,l,_,e=fold(m)
    return m,dt,l,e+dt*Q(46,100)
lower=seed('periodic-fold/seeds/fold.txt')
upper=seed('fold-threshold/incidence/fold.txt')
right=seed('fold-connection/right.txt')
other=seed('fold-connection/other.txt')
old=Q('1e-22')
rho=Q('1e-8')
out=csv.writer(sys.stdout,lineterminator='\n')
out.writerow(['level','index','gamma_lo_1e15','gamma_hi_1e15','attracting_lo_1e7','attracting_hi_1e7','saddle_lo_1e7','saddle_hi_1e7','fold'])
def add(label,i,r,dr,T,U,isfold):
    assert T[1]>=T[0]>0 and U[1]>=U[0]>0
    g=(floor((r-dr)*10**15/6400),ceil((r+dr)*10**15/6400))
    ta=(floor(T[0]*10**7),ceil(T[1]*10**7))
    tb=(floor(U[0]*10**7),ceil(U[1]*10**7))
    assert (ta==tb if isfold else ta[0]>tb[1])
    out.writerow([label,i,*g,*ta,*tb,int(isfold)])
for name,s,ds,left,last in [
    ('zero',Q(0),Q(0),(lower[3],old,lower[2],old),(right[4],old,right[2],old)),
    ('1/160',Q(4),Q(0),extra_fold(4,1),extra_fold(4,-1)),
    ('old',upper[3],old,(other[4],old,other[2],old),(Q(10),Q(0),upper[2],old))]:
    N=100
    grid=[]
    for j in range(1,N):
        t=Q(j*j,j*j+(N-j)**2)
        r=round((left[0]+(last[0]-left[0])*t)*10**11)
        grid.append(Q(r,10**11))
    if name!='old':grid.append(Q(10))
    assert left[0]+left[1]<min(grid)<max(grid)<last[0]-last[1]
    assert len(set(grid))==len(grid)
    for i,(r,dr,l,dl) in [(0,left),(len(grid)+1,last)]:
        T=(128*(l-dl),128*(l+dl))
        if i==0:add(name,0,r,dr,T,T,True)
        else:
            for j,q in enumerate(sorted(grid),1):add(name,j,q,0,*roots(q,s,ds),False)
            add(name,i,r,dr,T,T,True)
