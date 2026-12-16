"""All-gap phase averages and the cost of a uniform guarantee.
Use only rational endpoints. Reuses the cell enclosures of phase_length.py.
"""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
from bisect import bisect_right
from runpy import run_path

data=run_path(str(Path(__file__).parent/'phase_length.py'))
bound=data['bound']
levels=[F(s) for s in ('1.02','1.13','1.31','1.41')]
left=[1335,1215,1165,1065]
right=[2850,2790,2725,1495]
weight=data['units']
K=32
G=4096
digits=10**30
ticks=10**10

def penalty(P,lam):
    # Enumerate all row pairs, conservatively keeping equality on both sides.
    assert lam[0]<lam[1]<2<lam[0]**2
    z=levels+[levels[0]*lam[1]]
    values=[]
    for k in (1,2):
        for i in range(4):
            for j in range(4):
                if z[i]*lam[0]**k>2*z[j+1] or z[i+1]*lam[1]**k<2*z[j]:continue
                a=k*P[0]+left[j]-right[i]
                b=k*P[1]+right[j]-left[i]
                values.append((a,b))
                print('penalty rows',i+1,j+1,'index change',k,bound(a),bound(b,True))
    a=min(x for x,y in values);b=max(y for x,y in values)
    assert a>=P[0]-1510>77 and b<=2*P[1]+280<3455
    assert 64<a<128 and 53*64<b<54*64
    print('penalty bounds',bound(a),bound(b,True),'sample limits 2 53')

def powers(lam,upper):
    # Uniform grid of residues 0,1/G,...,1. Positive powers with directed
    # rounding throughout. No logarithms or floating exponents.
    assert G>1 and G&(G-1)==0
    v=-(-lam*digits//1) if upper else lam*digits//1
    for _ in range(G.bit_length()-1):
        z=isqrt(v*digits)
        if upper and z*z<v*digits:z+=1
        v=z
    a=digits
    out=[]
    for j in range(G+1):
        out.append(F(a,digits))
        a=-(-a*v//digits) if upper else a*v//digits
    assert all(a<b for a,b in zip(out,out[1:]))
    return out

def sweep(P,lam,cells,upper,amps):
    # Track the switch of the active cutoff as amplitude Lambda^alpha
    # increases. Equality leaves the previous, smaller time active.
    ends=right if upper else left
    period=P[0] if upper else P[1]
    cuts=[];val=[]
    for j in reversed(range(-10,K)):
        # j=i-floor(Xi) can be negative. Use the outer powers for each
        # signed j separately, independent of the residue amplitude.
        power=(min if upper else max)(lam[0]**j,lam[1]**j)
        for z,t in zip(levels,ends):
            cuts.append(z/power)
            val.append(F(j+1)+F(t)/period)
    assert all(x<y for x,y in zip(cuts,cuts[1:]))
    assert all(x>y for x,y in zip(val,val[1:]))
    assert 192<cuts[-4] and val[-1]>-10
    val.insert(0,F(K+1))
    # For a cell, compute the last cutoff satisfied at amplitude 1.
    # As amplitude increases, only earlier cutoffs can become active.
    def stamp(rank,phase):
        y=min(F(K),val[rank]-phase)
        return -(-ticks*y//1) if upper else ticks*y//1
    sums=[0]*(G+1)
    for l,r,lo,hi,w in cells:
        delta=lo if upper else hi
        f=l if upper else r
        rank=bisect_right(cuts,delta)
        value=stamp(rank,f)
        sums[0]+=w*value
        while rank:
            # First strict violation of the current rank.
            pos=bisect_right(amps,delta/cuts[rank-1])
            if pos>G:break
            assert pos>0
            rank-=1
            curr=stamp(rank,f)
            assert curr>=value
            sums[pos]+=w*(curr-value)
            value=curr
    for j in range(1,G+1):sums[j]+=sums[j-1]
    return [F(x,weight*ticks) for x in sums]

def universal():
    P,lam,E,val,g=data['load']()
    penalty(P,lam)
    data['tails'](P,lam,E,g)
    cells=[]
    data['histograms'](P,lam,E,val,g,cells)
    assert sum(w for l,r,lo,hi,w in cells)==weight
    assert all((r-l)*weight==w for l,r,lo,hi,w in cells)
    assert lam[1]**12<1000 and F(192)<levels[0]*lam[0]**10
    A=powers(lam[0],False);B=powers(lam[1],True)
    assert A[0]==B[0]==1 and A[-1]<=lam[0]<lam[1]<=B[-1]
    assert all(0<=b-a<F('1e-15') for a,b in zip(A,B))
    low=sweep(P,lam,cells,False,A)
    high=sweep(P,lam,cells,True,B)
    # For Xi = integer + alpha, x_(integer+K) <= Lambda^(2-K).
    first=lam[0]**(2-K)
    tail=data['cmax']*first*lam[0]/(lam[0]-1)
    assert first<=data['xmax'] and tail<F('1e-8')
    print('residue bins',G,'cap',K,'mean tail upper',bound(tail,True))
    lo=[];hi=[]
    for i in range(G):
        assert low[i]<=low[i+1] and high[i]<=high[i+1]
        assert low[i]<=high[i] and low[i+1]<=high[i+1]
        lo.append(low[i]-F(i+1,G))
        hi.append(high[i+1]-F(i,G)+tail)
    a=min(lo);b=max(hi)
    print('worst lower upper bins',lo.index(a),hi.index(b))
    print('all-gap mean offset lower -'+bound(-a,True),'upper -'+bound(-b))
    print('width',bound(b-a,True))
    assert F('-6.363')<a<b<F('-5.417')
    print('PASS all-gap mean and delay')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('do not disable assertions')
    universal()
