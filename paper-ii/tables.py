"""Postprocess interval records into CSV files. The reference data are included.
The decisions below use Fraction. Diagnostics check consistency only.
"""
from __future__ import annotations
from fractions import Fraction as F
from math import ceil
from pathlib import Path
import re, csv, io, argparse, sys
root=Path(__file__).resolve().parent
results=root/'results'
def raw(name):
    return (results/(name+'.out')).read_text()
def select(body,tag):
    found=[line for line in body.splitlines() if line.startswith(tag)]
    if len(found)!=1:raise ValueError(f'{len(found)} copies of {tag}')
    return found[0]
def pairs(s):
    v=[(F(a),F(b)) for a,b in re.findall(r'\[(-?[0-9.]+), (-?[0-9.]+)\]',s)]
    assert all(a<=b for a,b in v)
    return v
def text(x,n=21,upper=False):
    m=10**n
    i=ceil(m*x) if upper else (m*x).__floor__()
    return ('-' if i<0 else '')+f'{abs(i)//m}.{abs(i)%m:0{n}d}'
def fields(p,n=21):
    return [text(p[0],n),text(p[1],n,True)]
def bounds(name):
    return [name+'_lo',name+'_hi']
def rows(name):
    return list(csv.DictReader((root/name).read_text().splitlines()))
def emit(tag,data,record):
    tmp=io.StringIO()
    w=csv.writer(tmp,lineterminator='\n')
    assert len({len(r) for r in data})==1
    w.writerows(data)
    b=tmp.getvalue().encode()
    p=root/'tables'/f'{tag}.csv'
    if record:
        p.parent.mkdir(exist_ok=True)
        with p.open('xb') as f:f.write(b)
    else:
        assert p.read_bytes()==b, tag
    print('SAVED' if record else 'MATCH',tag,len(data)-1,'rows')
P=pairs(select(raw('seed'),'period '))[0]
z=[pairs(line)[0] for line in raw('phase').splitlines() if line.startswith('root panel ')]
assert len(z)==2
def check_sweep(n,body,theta,fraction,t):
    leaves=0;marked=0;parts=0;clips=0;previous=F(0);cover=False
    track=set()
    high=F(body.splitlines()[0].split()[4])
    low=F(body.splitlines()[0].split()[1])
    initial,grid=(128,256) if n==6 else (64,242)
    assert low<t[0]<t[1]<high
    for s in body.splitlines():
        if s.startswith('split '):
            u=s.split()
            assert (int(u[1]),int(u[3])) not in track
            track.add((int(u[1]),int(u[3])))
        if not s.startswith('PASS cell '): continue
        u=s.split()
        j,m=int(u[2]),int(u[4])
        assert 0<=j<m and m>=initial and m&(m-1)==0
        assert previous==F(j,m)
        previous=F(j+1,m)
        v,y=j,m
        while y>initial:
            v//=2;y//=2
            assert (v,y) in track
        cen,b0,b1=pairs(s)
        assert b0[1]<=F('.00099950033308') and b1[1]<F('.00995033085316808')
        cnt=int(u[-3]);cl=int(u[-1])
        assert 0<=cl<=cnt
        for p in P:
            assert cen[0]<=p*F(2*j+1,2*m)<=cen[1]
            coarse=ceil(grid*((high-14)/p-F(1,2*m)))
            fine=ceil(32*grid*(high/p+F(1,2*m)-F(coarse,grid)))
            assert cnt==coarse+fine
        if ' local ' in s:
            assert max(theta[1]-P[0]*j/m,P[1]*(j+1)/m-theta[0])<F('.32')
            marked+=1
            if F(j,m)<=fraction[0]<=fraction[1]<=previous:cover=True
        parts+=cnt;clips+=cl;leaves+=1
    final=select(body,'PASS whole cycle ')
    assert previous==1 and cover and leaves==initial+len(track)
    assert [leaves,marked]==[int(final.split()[i]) for i in (4,6)]
    print('PASS cap',n,leaves,'leaves',marked,'local',parts,'panels',clips,'clips')
    return [initial,len(track),leaves,marked,parts,clips]
def cutoffs():
    core=(root/'core.hpp').read_text().split('const char* a[4][2][2]=')[1].split('};')[0]
    args=list(map(F,re.findall(r'"(\.[0-9]+)"',core)))
    assert len(args)==16
    assert 'dq=dec(".00000005")' in (root/'core.hpp').read_text()
    return {(6+j//4,1+(j//2)%2,2*(j%2)-1):v for j,v in enumerate(args)}
def main():
    if not __debug__:raise RuntimeError('assertions required')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--record',action='store_true',help='create missing tables only')
    p.add_argument('--timing-only',action='store_true',help='check time sweeps only')
    p.add_argument('--to',type=int,default=9,choices=range(6,10))
    a=p.parse_args()
    assert not (a.record and (a.to!=9 or a.timing_only))
    critical=cutoffs()
    numerical={(int(r['n']),int(r['band']),int(r['q-sign'])):F(r['q-estimate']) for r in rows('review/numerical/more-interior/transitions.csv')}
    for r in rows('review/numerical/interior/transitions.csv'):
        numerical[6,int(r['band']),int(r['sign of u'])]=F(r['critical u estimate'])
    assert len(numerical)==16
    best={int(r['n']):r for r in rows('review/numerical/early-gaps/summary.csv')}
    times=[['n','full_gap','higher_Q_at_minimum']+bounds('minimum_phase')+bounds('minimum_fraction')+bounds('minimum_time')+bounds('second_band_lower_edge')+bounds('supremum_time')]
    covers=[['n','initial_cells','splits','leaves','local_cells','elapsed_panels','clipped_panels']]
    windows=[['n','N','step_le_56','step_le_600','step_1024','step_le_1280']]
    bands=[['n','band','scale']+bounds('response_zero')+bounds('basin_left')+bounds('basin_right')+bounds('hidden_left')+bounds('hidden_right')+bounds('same_cycle_width')+bounds('hidden_width')]
    total=[['n','gap']+bounds('same_cycle_fraction')+bounds('hidden_fraction')+bounds('hidden_share_of_same_cycle')]
    for n in range(6,a.to+1):
        suffix='' if n==6 else str(n)
        d=F(1,10**n)
        theta,fraction,t,curv=pairs(select(raw('earliest'+suffix),'PASS critical phase '))
        assert curv[0]>0
        if n>=7:
            for bracket,key in ((theta,'phase'),(fraction,'phase_fraction'),(t,'time'),(curv,'Tpp')):
                assert bracket[0]<F(best[n][key])<bracket[1]
        covers.append([n]+check_sweep(n,raw('horizon'+suffix),theta,fraction,t))
        extremum=pairs(select(raw('latest'),f'edge {n} -1 '))[0]
        last=pairs(select(raw('latest'),f'PASS first {n} -1 '))[0]
        other=pairs(select(raw('latest'),f'PASS first {n} 1 '))[0]
        assert t[1]<other[0]<=other[1]<last[0]
        times.append([n,'1e-'+str(n),'minus' if n==9 else 'plus']+fields(theta,19)+fields(fraction,19)+fields(t)+fields(extremum,19)+fields(last,11))
        w=select(raw('windows'),f'{n} ').split()
        v=list(map(int,w[1:6]))
        assert F(810)*d*d*F('1.692')**(v[0]-1)<F('.00425')<=F(810)*d*d*F('1.692')**v[0]
        windows.append([n,*v])
        if a.timing_only:continue
        mlo=mhi=ilo=ihi=0
        for i,k in enumerate((3008,178),1):
            sgn=('+','-') if i==1 else ('-','+')
            left,right=[pairs(select(raw('edges'),f'band {i} n {n} sign {s} '))[0] for s in sgn]
            u=z[i-1]
            assert left[1]<u[0]<=u[1]<right[0]
            assert max(u[1]-left[0],right[1]-u[0])<d*k
            if i==2:assert left[0]<extremum[0]<=extremum[1]<left[1]
            if i==1:assert (theta[1]<left[0])==(n!=9)
            if i==2:assert theta[1]<left[0]
            label=str(n)+str(i)
            data=raw('extension'+label) if n>6 else raw('outer')+'\n'+raw('core')+'\n'+raw('tangent')
            if n>6:
                assert select(raw('prefix'+label),'PASS prefix ')==f'PASS prefix {n} {i}'
                assert select(data,'PASS continuous phase test ')==f'PASS continuous phase test {n} {i}'
            else:
                for x in ('PASS core ','PASS annuli ','PASS both lag derivatives '):select(data,x+str(i))
            for j in range(11):
                entry=select(data,f'band {i} exponent {j} ')
                assert min(v[0] for v in pairs(entry))>F('.00995033085316809')
            ends=[]
            for side in (-1,1):
                ft,charge=pairs(select(data,f'band {i} side {side} lag derivative '))
                assert ft[0]>charge[1]
                lo,hi=pairs(select(data,f'lag bracket {i} {side} '))
                assert lo[1]<F('.40495360')<F('.40495361')<hi[0]
                val=critical[n,i,side];h=F('.00000005')
                assert F('.00038')<val-h<side*numerical[n,i,side]<val+h<F('.0005')
                ends.append([u[0]+d*k*(side*val-h),u[1]+d*k*(side*val+h)])
            a1,a2=ends
            assert left[1]<a1[0]<a1[1]<u[0]<=u[1]<a2[0]<a2[1]<right[0]
            w1=right[0]-left[1],right[1]-left[0]
            w2=a2[0]-a1[1],a2[1]-a1[0]
            assert 0<w2[0]<w2[1]<w1[0]/2000
            mlo+=w1[0];mhi+=w1[1];ilo+=w2[0];ihi+=w2[1]
            bands.append([n,i,k]+fields(u,33)+fields(left,15)+fields(right,15)+fields(a1,25)+fields(a2,25)+fields(w1,15)+fields(w2,25))
        if not a.timing_only:
            tails=(ilo/P[1],ihi/P[0])
            total.append([n,'1e-'+str(n)]+fields((mlo/P[1],mhi/P[0]),24)+fields(tails,24)+fields((ilo/mhi,ihi/mlo),16))
            print('PASS visibility',n,'fraction hidden',*fields(tails,20))
    if a.timing_only or a.to<9:return
    for name,data in [('times',times),('coverage',covers),('deadlines',windows),('intervals',bands),('fractions',total)]:emit(name,data,a.record)
    print('PASS all phase and timing tables')
if __name__=='__main__':main()
