"""Enclose the shortest and longest periods on the certified component.

Use after the disk checks. Inputs are the same bivariate polynomial models.
All decisions use integer or rational arithmetic.
"""
from collections import Counter
from fractions import Fraction as Q
from math import comb
from pathlib import Path
from hashlib import sha256
import re

if not __debug__:
    raise SystemExit('enable assertions')

HERE=Path(__file__).resolve().parent
DATA=HERE.parent/'surface'/'tiles.txt'
TERMS=[(d-j,j) for d in range(9) for j in range(d+1)]
SCALE=10**17
ERR=10**9
# Units of a millionth of original time.
A,B,C,D=1484088885,1484088895,1918743825,1918743835
# Horizontal locations of every minimizer or maximizer, in units of 10^-6.
GMIN=(1007,1008)
GMAX=(2047,2048)


def half(axis,side):
    # Children are t -> (t+side)/2 in one axis. Multiply through by 2^8.
    plan=[]
    for i,term in enumerate(TERMS):
        n=term[axis]
        for k in range(n+1):
            new=list(term)
            new[axis]=k
            j=TERMS.index(tuple(new))
            plan.append((i,j,2**(8-n)*comb(n,k)*side**(n-k)))
    return plan


PLAN={(axis,side):half(axis,side) for axis in (0,1) for side in (-1,1)}


def restrict(a,plan):
    b=[0]*45
    for i,j,c in plan:
        b[j]+=c*a[i]
    return b


def spread(x):
    return sum(map(abs,x[1:]))


def location(lo,hi,window):
    # lo,hi in r units, window in gamma*10^6.
    return 6400*window[0]<10**6*lo and 10**6*hi<6400*window[1]


def bound(lo,hi,L,S,scale,e):
    # Each pair (n,d), d>0, bounds L on S=0 using d*L - n*S.
    # The second choice cancels the linear v term of the polynomial.
    choices=[(0,1)]
    if S[2]:
        choices.append((L[2] if S[2]>0 else -L[2],abs(S[2])))
    for n,d in choices:
        z=[d*x-n*y for x,y in zip(L,S)]
        radius=spread(z)+(d+abs(n))*e
        low=128000000*(z[0]-radius)
        high=128000000*(z[0]+radius)
        denom=d*scale
        if low<=A*denom or high>=D*denom:
            continue
        if low<=B*denom and not location(lo,hi,GMIN):
            continue
        if high>=C*denom and not location(lo,hi,GMAX):
            continue
        return 'adjusted' if n else 'direct'
    return ''


def cover(lo,hi,L,S,scale,e,depth,counts):
    counts['depth']=max(counts['depth'],depth)
    if abs(S[0])>spread(S)+e:
        counts['empty']+=1
        return
    result=bound(lo,hi,L,S,scale,e)
    if result:
        counts[result]+=1
        return
    assert depth<48, (lo,hi,'unresolved')
    counts['split']+=1
    axis=depth%2
    for side in (-1,1):
        plan=PLAN[axis,side]
        a,b=lo,hi
        if axis==0:
            if side==-1:b=(lo+hi)/2
            else:a=(lo+hi)/2
        cover(a,b,restrict(L,plan),restrict(S,plan),scale*256,e*256,depth+1,counts)


def witness(row,r,v0,v1,direction):
    lo,hi,L,S=row
    u=(2*r-lo-hi)/(hi-lo)
    assert -1<=u<=1 and -1<=v0<v1<=1
    def val(p,v):
        return sum(t*u**i*v**j for t,(i,j) in zip(p,TERMS))/SCALE
    def out(q):return (q*10**9).__floor__()
    assert direction*val(S,v0)<-Q(ERR,SCALE)
    assert direction*val(S,v1)> Q(ERR,SCALE)
    mid=val(L,(v0+v1)/2)
    lip=sum(abs(t)*j for t,(i,j) in zip(L,TERMS))
    delta=(ERR+(v1-v0)*lip/2)/SCALE
    x,y=128*(mid-delta),128*(mid+delta)
    if direction<0:
        assert Q(A,10**6)<x<y<Q(B,10**6)
    else:
        assert Q(C,10**6)<x<y<Q(D,10**6)
    print('Witness r',r,'period in units of 10^-9',out(x),out(y)+1)


def attachment(index,direction,window,seed,raw):
    # direction is the sign of S_H on the relevant outer tile.
    flag,a,b,c,d,e,*p=raw
    assert e>0 and flag==(2 if direction<0 else 1)
    def coordinate(r):
        return (20000*r-a-b)/(b-a)
    lo,hi=(coordinate(Q(6400*g,10**6)) for g in window)
    assert -1<lo<hi<1
    def val(poly,u,v):
        return sum(z*u**i*v**j for z,(i,j) in zip(poly,TERMS))/SCALE
    def lipschitz(poly,axis):
        return Q(sum(abs(z)*ij[axis] for z,ij in zip(poly,TERMS)),SCALE)
    # At every r in the window S=0 is achieved strictly inside this tile.
    height=p[90:]
    for side in (-1,1):
        t=val(height,(lo+hi)/2,side)
        err=Q(ERR,SCALE)+(hi-lo)*lipschitz(height,0)/2
        assert side*direction*t>err
    H,y,L,r=map(Q,seed.split())
    radius=Q(1,10**22)
    u=coordinate(r)
    du=Q(20000,b-a)*radius
    v=(10**8*H-c-d*u)/e
    dv=(10**8*radius+abs(d)*du)/e
    assert lo<u-du<=u+du<hi and abs(v)+dv<1
    errors=[]
    for j,target in enumerate((y,L,Q(0))):
        poly=p[45*j:45*(j+1)]
        err=abs(val(poly,u,v)-target)
        err+=du*lipschitz(poly,0)+dv*lipschitz(poly,1)
        if j<2:err+=radius
        errors.append(err)
    assert max(errors)<Q(ERR,SCALE)
    print('Tile',index,'PASS face signs and stationary box, normalized distance at most',
          (max(errors)*10**20).__ceil__(),'/ 10^12')


def main():
    data=DATA.read_bytes()
    print('Surface input',sha256(data).hexdigest())
    rows=[]
    raw=[]
    for line in data.decode('ascii').splitlines():
        assert re.fullmatch(r'-?[0-9]+( -?[0-9]+){140}',line)
        raw.append(list(map(int,line.split())))
        flags,a,b,c,d,e,*p=raw[-1]
        assert len(p)==135 and a<b and e>0
        rows.append((Q(a,10000),Q(b,10000),p[45:90],p[90:]))
    assert len(rows)==693 and len(TERMS)==45
    witness(rows[83],Q('6.44786'),Q('.31971606'),Q('.31971625'),-1)
    witness(rows[672],Q('13.10296'),Q('.19567449'),Q('.19567458'),1)
    seeds=(HERE/'seeds.txt').read_text().splitlines()
    assert len(seeds)==2
    assert all(re.fullmatch(r'-?[0-9]+\.[0-9]+( -?[0-9]+\.[0-9]+){3}',s) for s in seeds)
    attachment(84,-1,GMIN,seeds[0],raw[83])
    attachment(673,1,GMAX,seeds[1],raw[672])
    counts=Counter()
    for lo,hi,L,S in rows:
        cover(lo,hi,L,S,SCALE,ERR,0,counts)
    print('Closed tiles',len(rows))
    for name in ('split','empty','direct','adjusted','depth'):
        print(name,counts[name])
    assert len(rows)+counts['split']==sum(counts[x] for x in ('empty','direct','adjusted'))
    print('PASS periods in units of 10^-6 and locations in units of 10^-6')
    print('Minimum strictly between',A,B,'gamma strictly between',*GMIN)
    print('Maximum strictly between',C,D,'gamma strictly between',*GMAX)


if __name__=='__main__':
    main()
