"""Certified phase-length bounds at integer multiples of the saddle period.
Read the companion proof LENGTH.md. Pure rational arithmetic, Python 3.
"""
from fractions import Fraction as F
from pathlib import Path
from bisect import bisect_left
from csv import writer
from argparse import ArgumentParser
from io import StringIO
import re

home=Path(__file__).resolve().parent
main=home.parent
N=512
coarse,fine=16,512
units=N*fine
q=lambda s: F(s)
a0,a1,a2,a3=map(q,('1.02','1.13','1.31','1.41'))
hmin,hmax=F('.590'),F('.602')
xmax=F('.2')
cmin,cmax=F('.007'),F('.0107')

def bound(x,high=False,p=12):
    assert x>=0
    n=10**p
    v=-(-x*n//1) if high else x*n//1
    return f'{v//n}.{v%n:0{p}d}'
def extract(data,pat):
    z=re.findall(pat+r'\[(-?[0-9.]+), (-?[0-9.]+)\]',data)
    return [tuple(map(F,pair)) for pair in z]
def meet(*ranges):
    a,b=max(v[0] for v in ranges),min(v[1] for v in ranges)
    assert a<=b,(a,b)
    return a,b
def step(u,g,h):
    l,r=g
    return u[0]+min(h*l,h*r),u[1]+max(h*l,h*r)
def ab(u):
    a,b=u
    return max(0,a,-b),max(abs(a),abs(b))
def times(u,v):
    w=[a*b for a in u for b in v]
    return min(w),max(w)
def load():
    ref=(main/'results/phase.out').read_text()
    text=(home/'fractions.out').read_text()
    assert text.startswith(ref)
    P,=extract((main/'results/seed.out').read_text(),'period ')
    lam,=extract(ref,r'Lambda ')
    assert 1587<P[0]<P[1]<1588 and F('1.70396')<lam[0]<lam[1]<F('1.70397')
    roots=extract(ref,r'root panel \d+ time ')
    assert len(roots)==2
    E=[((v[0]-F(k,10**6))/P[1],(v[1]+F(k,10**6))/P[0])
       for v,k in zip(roots,(3015,178))]
    val,grad=[],[]
    for i,row in enumerate(text[len(ref):].splitlines()):
        assert row.startswith(f'arc {i} ')
        u,g=extract(row,'')
        assert u[0]<=u[1] and g[0]<=g[1]
        val.append(u);grad.append(g)
    assert len(val)==len(grad)==N
    return P,lam,E,val,grad

def amin(r,lam):
    # r >= phase in original time. Return a lower bound for a(f).
    if r>=1335:return a0
    if r>=1215:return a1
    if r>=1165:return a2
    if r>=1065:return a3
    return a0*lam[0]
def bmax(l,P,lam):
    # l <= phase in original time. Return an upper bound for b(f).
    if l>=1495:return a3
    if P[0]+l>=2850:return a0*lam[1]
    if P[0]+l>=2790:return a1*lam[1]
    if P[0]+l>=2725:return a2*lam[1]
    return a3*lam[1]
def tails(P,lam,E,grad):
    # Every candidate is within this distance when x <= xmax.
    R=F('.00126')
    assert a3*lam[1]*xmax/383 < R
    assert E[0][0]>R and E[0][1]+2*R<E[1][0] and E[1][1]+R<1
    c=d=F(0)
    for k,((u,v),i,j) in enumerate(zip(E,(209,479),(211,480))):
        assert F(i,N)<u-R<v+R<F(j+1,N)
        l,r=(u-R)*P[0],(v+R)*P[1]
        assert (r<1065 if k==0 else 1335<l<r<1495)
        lo,hi=ab((min(g[0] for g in grad[i:j+1]),max(g[1] for g in grad[i:j+1])))
        assert lo>0
        a,b=amin(r,lam),bmax(l,P,lam)
        assert a==(a0*lam[0] if k==0 else a0)
        assert b==(a3*lam[1] if k==0 else a0*lam[1])
        small,big=2*hmin*a/hi,2*hmax*b/lo
        assert 0<small<big and big*xmax<2*R
        c+=small;d+=big
        print('region',k+1,'slope',bound(lo),bound(hi,True),'mass factors',bound(small),bound(big,True))
    assert cmin<c<d<cmax
    l,h=cmin/(cmax*lam[1]),cmax/(cmin*lam[0])
    assert F('.383')<l<h<F('.898')
    print('tail factor',bound(c),bound(d,True),'adopted',cmin,cmax,'turn ratio',bound(l),bound(h,True))

def nodes(E,val,grad):
    # Bound the signed detector u at each endpoint. Never identify endpoints
    # zero and one. Both signs are covered by each interval.
    H=F(1,N)
    z=[val[0]]+[meet(val[i-1],val[i]) for i in range(1,N)]+[val[-1]]
    for (u,v),i in zip(E,(210,480)):
        l,r=H*i,H*(i+1)
        assert l<u<v<r
        for j,f in ((i,l),(i+1,r)):
            z[j]=meet(z[j],times(grad[i],(f-v,f-u)))
    for i in range(N):z[i+1]=meet(z[i+1],step(z[i],grad[i],H))
    for i in reversed(range(N)):z[i]=meet(z[i],step(z[i+1],grad[i],-H))
    return z

def histograms(P,lam,E,val,grad,cells=None):
    z=nodes(E,val,grad)
    yes,no=[],[]
    assert fine%coarse==0
    count=0
    for i in range(N):
        parts=fine if i in [209,210,211,479,480] else coarse
        a=F(i,N); b=F(i+1,N)
        for j in range(parts):
            l=a+F(j,N*parts);r=a+F(j+1,N*parts)
            u=meet(val[i],step(z[i],times(grad[i],(l-a,r-a)),1),
                   step(z[i+1],times(grad[i],(l-b,r-b)),1))
            h,g=ab(u)
            dist=[ab((l-v-k,r-t-k)) for t,v in E for k in (-1,0,1)]
            d0,d1=min(x[0] for x in dist),min(x[1] for x in dist)
            low,high=meet((h/hmax,g/hmin),(383*d0,4359*d1),(0,192))
            if cells is not None:cells.append((l,r,low,high,fine//parts))
            left=low/bmax(l*P[0],P,lam)
            right=high/amin(r*P[1],lam)
            assert 0<=left<=right
            # Entry in yes strictly below x certifies late. Entry in no at
            # least x certifies finished. Multiplicity encodes exact length.
            no.extend([left]*(fine//parts))
            yes.extend([right]*(fine//parts))
            count+=1
    assert len(yes)==len(no)==units
    yes.sort();no.sort()
    print('cells',count,'length units',units,'smallest/largest certified limits',
          bound(no[0]),bound(yes[-1],True))
    return yes,no

def fractions(x,y,yes,no):
    # 0 < x <= exact m/(1000 d Lambda^(n-1)) <= y.
    assert 0<x<=y
    lo=F(bisect_left(yes,x),units)
    hi=F(bisect_left(no,y),units)
    lo=max(lo,cmin*min(x,xmax))
    if y<=xmax:hi=min(hi,cmax*y)
    assert 0<lo<=hi<=1
    return lo,hi

def tables(P,lam,yes,no):
    mass,mean,when=StringIO(),StringIO(),StringIO()
    rows,means,turns=[writer(stream,lineterminator='\n') for stream in (mass,mean,when)]
    rows.writerow(['exponent','m','turns','time_lo','time_hi','late_fraction_lo','late_fraction_hi'])
    means.writerow(['exponent','m','mean_turns_lo','mean_turns_hi','mean_time_lo','mean_time_hi'])
    turns.writerow(['exponent','m','target_fraction_decided','earliest_possible_turn','sufficient_turn'])
    for p in [2,10,100,1000,10000,1000000]:
        # For all gaps use the (floor(units/p)+1)-st threshold, even when
        # 1/p is exactly a grid length. The tail improves small targets.
        k=units//p
        l,r=no[k],yes[k]
        if F(1,p)<cmin*xmax:
            l=max(l,1/(p*cmax))
            r=min(r,1/(p*cmin))
        assert 0<l<=r
        print('target late 1 /',p,'if x <=',bound(l),'too early if x >',bound(r,True))
    for e in range(6,10):
        for m in (1,2):
            M=F(m*10**(e-3))
            sumlo=sumhi=F(0)
            ls=[];hs=[]
            for n in range(1,65):
                x=M/lam[1]**(n-1)
                y=M/lam[0]**(n-1)
                l,h=fractions(x,y,yes,no)
                ls.append(l);hs.append(h)
                rows.writerow([e,m,n,bound(n*P[0],p=6),bound(n*P[1],True,6),bound(l,p=20),bound(h,True,20)])
                sumlo+=l;sumhi+=h
            assert y<xmax
            # Bound n >= 65 using a convergent geometric series.
            avglo=sumlo+cmin*x/(lam[1]-1)
            avghi=1+sumhi+cmax*y/(lam[0]-1)
            assert 0<avglo<avghi
            means.writerow([e,m,bound(avglo,p=6),bound(avghi,True,6),
                            bound(P[0]*avglo,p=3),bound(P[1]*avghi,True,3)])
            for p in (2,10,100,1000,10000,1000000):
                # The late fraction is nonincreasing in the time horizon.
                first=1+max([0]+[i+1 for i,z in enumerate(ls) if z>F(1,p)])
                enough=min(i+1 for i,z in enumerate(hs) if z<=F(1,p))
                assert 1<=first<=enough<=64
                turns.writerow([e,m,bound(1-F(1,p),p=6),first,enough])
    return {'late_fraction':mass.getvalue(),'mean_duration':mean.getvalue(),'coverage_turns':when.getvalue()}

def main_check():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--generate',type=Path,help='write new tables to an empty directory')
    a=parser.parse_args()
    if not __debug__:raise RuntimeError('do not disable assertions')
    P,lam,E,val,grad=load()
    tails(P,lam,E,grad)
    y,n=histograms(P,lam,E,val,grad)
    for stem,t in tables(P,lam,y,n).items():
        if a.generate:
            with (a.generate/(stem+'.csv')).open('xb') as f:f.write(t.encode('ascii'))
        elif t.encode('ascii')!=(main/'tables'/(stem+'.csv')).read_bytes():raise ValueError(stem)
        print('PASS',stem,len(t.splitlines())-1)
if __name__=='__main__':main_check()
