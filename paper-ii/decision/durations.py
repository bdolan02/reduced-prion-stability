"""Integrate the one-revolution rule over all phase cells. See LENGTH.md."""
from fractions import Fraction as F
from pathlib import Path
from argparse import ArgumentParser
from runpy import run_path
from csv import writer,DictReader
from io import StringIO
from bisect import bisect_right

here=Path(__file__).resolve().parent
data=run_path(str(here/'phase_length.py'))
bound=data['bound']
units=data['units']
scale=10**9
cap=64
levels=[F(x) for x in ('1.02','1.13','1.31','1.41')]
limits=[[1335,1215,1165,1065],[2850,2790,2725,1495]]
def cutoffs(P,lam):
    # The lower time bound uses the maximum possible multiplier and vice versa.
    tables=[]
    for side in (0,1):
        mult=lam[1-side]
        t=P[1-side]
        assert limits[side][0]-t<limits[side][-1]
        thresholds=[];offsets=[]
        for i in reversed(range(cap)):
            power=mult**i
            for z,c in zip(levels,limits[side]):
                thresholds.append(z/power)
                offsets.append(i+1+F(c)/t)
        assert all(a<b for a,b in zip(thresholds,thresholds[1:]))
        assert all(a>b for a,b in zip(offsets,offsets[1:]))
        tables.append((thresholds,offsets))
    return tables

def clock(Q,phase,table,upper):
    # Last cutoff <= Q, including equality with the new row.
    z,t=table
    j=bisect_right(z,Q)-1
    v=F(cap) if j<0 else min(F(cap),t[j]-phase)
    assert 0<v<=cap
    return -(-v*scale//1) if upper else v*scale//1

def quantile(schedule,denom):
    # First value at which at least 1 - 1/denom of the total weight is attained.
    needed=units-units//denom
    total=0
    for y,w in schedule:
        total+=w
        if total>=needed:return F(y,scale)
    raise ArithmeticError('missing weight')

def compute():
    P,lam,E,val,g=data['load']()
    data['tails'](P,lam,E,g)
    cells=[]
    data['histograms'](P,lam,E,val,g,cells)
    assert sum(w for l,r,low,high,w in cells)==units
    assert all((r-l)*units==w for l,r,low,high,w in cells)
    assert cells[0][0]==0 and cells[-1][1]==1
    assert all(a[1]==b[0] for a,b in zip(cells,cells[1:]))
    t=cutoffs(P,lam)
    file=StringIO()
    rows=writer(file,lineterminator='\n')
    rows.writerow(['exponent','m','statistic','turns_lo','turns_hi','time_lo','time_hi'])
    old=DictReader((here.parent/'tables/mean_duration.csv').read_text().splitlines())
    simple={(int(r['exponent']),int(r['m'])):r for r in old}
    for e in range(6,10):
        for m in (1,2):
            inv=F(m*10**(e-3))
            lb,ub=[],[]
            for l,r,dmin,dmax,w in cells:
                a=clock(dmax/inv,r,t[0],False)
                b=clock(dmin/inv,l,t[1],True)
                assert a<=b
                lb.append((a,w));ub.append((b,w))
            lb.sort();ub.sort()
            def emit(name,a,b):
                assert 0<a<=b<cap
                rows.writerow([e,m,name,bound(a,p=7),bound(b,True,7),
                               bound(a*P[0],p=3),bound(b*P[1],True,3)])
            v=F(sum(y*w for y,w in lb),scale*units)
            u=F(sum(y*w for y,w in ub),scale*units)
            first=inv/lam[0]**(cap-1)
            assert first<=data['xmax']
            more=data['cmax']*first*lam[0]/(lam[0]-1)
            assert more<F('1e-9')
            hi=u+more
            assert F(simple[e,m]['mean_turns_lo'])<v<hi<F(simple[e,m]['mean_turns_hi'])
            print('mean',e,m,bound(v,p=7),bound(hi,True,7),'width',bound(hi-v,True,7))
            emit('mean',v,hi)
            for n in [2,10,100,1000,10000]:
                q1,q2=quantile(lb,n),quantile(ub,n)
                emit('coverage_'+bound(1-F(1,n),p=4),q1,q2)
    return file.getvalue().encode('ascii')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('do not disable assertions')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--generate',type=Path)
    a=parser.parse_args()
    out=compute()
    if a.generate:
        with a.generate.open('xb') as f:f.write(out)
    elif (here.parent/'tables/phase_duration.csv').read_bytes()!=out:raise ArithmeticError('CSV mismatch')
    print('PASS phase_duration',len(out.splitlines())-1)
