"""Check the optional estimate.py reader. No numerical proof depends on it."""
from pathlib import Path
from fractions import Fraction as Q
from runpy import run_path
import argparse
if not __debug__:raise RuntimeError('enable assertions')
d=run_path(str(Path(__file__).resolve().parent/'estimate.py'))
call=d['launch'];circle=d['circle']
def read(s):return d['read'](s)
def parse(s):return d['parse'](s)
def pair(row,s):return d['pair'](row,s)
for token in ['1','1.01','-1','1/0','1e-999','root3','a','edge0','0.9.1']:
    try:parse(token)
    except argparse.ArgumentTypeError:pass
    else:raise AssertionError(token)
total=0
for (tag,e,j,m),r in d['examples'].items():
    if m!=1:continue
    key=parse(tag);gap=Q(10)**-e
    label,f,limits=call(key,gap,j)
    assert r['label']==label and len(limits)==2
    cert=pair(r,'D0')
    _,raw=d['point'](f,gap,j)
    assert max(cert[0],raw[0])<=min(cert[1],raw[1])
    for mode,(a,b) in enumerate(limits,1):
        u=d['examples'][tag,e,j,mode]
        assert a<b and label==u['label']
        lo,hi=pair(u,'time')
        assert lo<=a<b<=hi and b-a<d['P'][0]
        if tag=='0/128' and e==6:assert a<=(9216 if mode==1 else 10880)<=b
        total+=1
assert total==2080
print('PASS inputs and labels, all',total,'example intervals')
count=0
for row in read('late_fraction'):
    e,m,n=map(int,[row['exponent'],row['m'],row['turns']])
    (l,h),avg=circle(Q(10)**-e,m,n)
    a,b=pair(row,'late_fraction')
    assert a<=l<=h<=b
    assert avg==pair(d['averages'][e,m],'turns')
    count+=1
assert count==512
print('PASS all',count,'phase lengths and 8 mean intervals')
for gap in [Q('1e-6'),Q('3e-7'),Q('6e-13'),Q('1e-28'),Q('1e-36')]:
    for j in (1,-1):
        for k in (1,2):
            label,f,w=call('edge'+str(k),gap,j)
            assert label=='S' and w is None and 0<f[0]<f[1]<1
            label,_,w=call('root'+str(k),gap,j)
            assert label=='A' and all(0<a<b for a,b in w)
        for t in (Q(0),Q(1,3),Q(1,2),Q(4,5),Q('0.999999999999')):
            label,f,w=call(t,gap,j)
            assert label==('e' if (t<Q('.411') or t>Q('.938'))==(j==1) else 'A')
            assert all(0<a<b for a,b in w)
    for m in (1,2):
        v=Q(m,1000)/gap
        ll=d['xi'](v,False);rr=d['xi'](v,True)
        assert 0<=rr-ll<=Q(2,4096)
        # Independent directed log series after power-of-two reduction.
        def small(x):
            q=(x-1)/(x+1)
            u=sum(2*q**(2*i+1)/(2*i+1) for i in range(24))
            return u,u+2*q**49/(49*(1-q*q))
        low,high=small(Q(2));n=0
        while v>=2:v/=2;n+=1
        a,b=small(v)
        lo=(a+n*low)/small(d['lam'][1])[1]
        hi=(b+n*high)/small(d['lam'][0])[0]
        assert ll<=lo<=hi<=rr
        (z,w),(u,t)=circle(gap,m,128)
        assert 0<z<=w<=1 and 0<u<t and t-u<1
for j in (1,-1):
    e=d['edges'](Q('1e-6'),j)
    for lo,hi in e:
        pos,f,t=call((lo+hi)/2,Q('1e-6'),j)
        assert pos=='?' and all(a>0 and b is None for a,b in t)
print('PASS exact zeros, signed edges, unresolved intervals, non-grid phases, gap limits and logarithm bounds')
