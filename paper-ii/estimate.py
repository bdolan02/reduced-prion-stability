"""Read the Paper II timing bounds for one start and for the circle.
Phase is a fraction of the period, an exact response zero, or a signed edge.
This is a reader of interval certificates. It is not an observer of real data.
"""
from argparse import ArgumentParser,ArgumentTypeError
from pathlib import Path
from contextlib import redirect_stdout
from fractions import Fraction as F
from bisect import bisect_right
from hashlib import sha256
from functools import lru_cache
from io import StringIO
import re,csv,runpy

root=Path(__file__).resolve().parent
def verify_inputs():
    for name in ('example-pins','length-pins'):
        for line in (root/'decision'/(name+'.sha256')).read_text().splitlines():
            h,rel=line.split('  ')
            p=Path(rel)
            if p.is_absolute() or '..' in p.parts:raise ValueError(rel)
            if sha256((root/p).read_bytes()).hexdigest()!=h:raise ValueError('changed '+rel)
verify_inputs()
mean=runpy.run_path(str(root/'decision/mean.py'))
data=mean['data']
P,lam,E,values,grad=data['load']()
nodes=data['nodes'](E,values,grad)
roots=data['extract']((root/'results/phase.out').read_text(),r'root panel \d+ time ')
levels=mean['levels']
label={'e':'equilibrium','A':'attracting cycle','S':'separating cycle','?':'unresolved near a signed edge'}
def read(stem):
    with (root/'tables'/(stem+'.csv')).open() as f:return list(csv.DictReader(f))
examples={(r['start'],int(r['exponent']),int(r['sign']),int(r['m'])):r for r in read('decision_examples')}
bands={(int(r['n']),int(r['band'])):r for r in read('intervals')}
averages={(int(r['exponent']),int(r['m'])):r for r in read('phase_duration') if r['statistic']=='mean'}
keys={F(1,10**i):i for i in range(6,10)}
def pair(row,name):return tuple(F(row[name+'_'+s]) for s in ('lo','hi'))
def norm(t):return t[0]/P[1],t[1]/P[0]
def edges(d,j):
    ans=[]
    for k,(t,slope) in enumerate(zip(roots,[(-3015,-3001),(F('177.59'),F('177.62'))]),1):
        shifts=[d*j*p for p in slope]
        u=(t[0]+min(shifts),t[1]+max(shifts))
        if d in keys:
            side='basin_left' if max(shifts)<0 else 'basin_right'
            u=data['meet'](u,pair(bands[keys[d],k],side))
        ans.append(norm(u))
    return ans

def point(f,d,j):
    # The entire phase enclosure must fit within one panel. Exact rational
    # phases at a node use the right panel. Special inputs use internal zeros.
    meet,ab,prod=data['meet'],data['ab'],data['times']
    n=data['N'];i=f[0]*n//1
    l=F(i,n);r=F(i+1,n)
    assert 0<=l<=f[0]<=f[1]<=r<=1 and i<n
    def extend(h,z):
        a,b=prod(grad[i],(f[0]-h,f[1]-h))
        return z[0]+a,z[1]+b
    u=meet(values[i],extend(l,nodes[i]),extend(r,nodes[i+1]))
    e=edges(d,j)
    for a,b in e:
        if l<=a<=b<=r:
            u=meet(u,prod(grad[i],(f[0]-b,f[1]-a)))
    dist=[ab((f[0]-b-k,f[1]-a-k)) for a,b in e for k in (-1,0,1)]
    a,b=ab(u)
    low,high=meet((a/F('.602'),b/F('.590')),(383*min(x[0] for x in dist),4359*min(x[1] for x in dist)),(0,192))
    sign=1 if f[1]<e[0][0] or f[0]>e[1][1] else -1 if e[0][1]<f[0] and f[1]<e[1][0] else 0
    if u[0]>0 or u[1]<0:
        sg=1 if u[0]>0 else -1
        assert not sign or sg==sign
        sign=sg
    return ('e' if sign*j>0 else 'A' if sign*j<0 else '?'),(low*d,high*d)

def endpoint(D,f,m,hi):
    if not D:return None
    z=D*1000/m
    L=lam[0] if hi else lam[1]
    k=0
    while z<levels[0]:
        z*=L;k+=1
        if k>1024:raise ValueError('needs a smaller phase enclosure')
    row=bisect_right(levels,z)-1
    c=mean['right' if hi else 'left'][row]
    return (k+1-f)*P[int(hi)]+c

def launch(token,d,j):
    if token in ['edge1','edge2']:
        return 'S',edges(d,j)[int(token[-1])-1],None
    if token in ['root1','root2']:
        f=norm(roots[int(token[-1])-1])
        key=token
    else:
        f=(token,token)
        k=128*token
        key=str(int(k))+'/128' if k.denominator==1 else ''
    outcome,(l,r)=point(f,d,j)
    if key in ('root1','root2'):
        # At an exact response zero the displacement of the signed edge
        # is known in units of d, even if printed phase intervals overlap.
        t=0 if key=='root1' else 1
        a,b=data['ab'](grad[(210,480)[t]])
        v,w=((F(3001),F(3015)),(F('177.59'),F('177.62')))[t]
        assert a>0 and outcome in ('A','?')
        l,r=data['meet']((l,r),(v*d*d*a/(P[1]*F('.602')),w*d*d*b/(P[0]*F('.590'))))
        outcome='A'
    if key and d in keys:
        row=examples[key,keys[d],j,1]
        assert row['label']==outcome
        l,r=data['meet']((l,r),pair(row,'D0'))
    limits=[]
    for m in (1,2):
        a=endpoint(r,f[1],m,False)
        b=endpoint(l,f[0],m,True)
        if key and d in keys:
            lo,hi=pair(examples[key,keys[d],j,m],'time')
            a,b=data['meet']((lo,hi),(a,b))
        assert a is not None and (b is None or a<b)
        limits.append((a,b))
    return outcome,f,limits

@lru_cache(None)
def base():
    with redirect_stdout(StringIO()):
        data['tails'](P,lam,E,grad)
        return data['histograms'](P,lam,E,values,grad)
@lru_cache(None)
def grid(hi):return mean['powers'](lam[int(hi)],hi)
def xi(v,hi):
    # xi=log_Lambda(v). To upper-bound it use lower powers.
    mult=lam[1-int(hi)]
    power=F(1);k=0
    while power*mult<=v:power*=mult;k+=1
    h=bisect_right(grid(not hi),v/power)-1
    return k+F(h+int(hi),mean['G'])
def circle(d,m,n):
    v=F(m,1000)/d
    x,y=v/lam[1]**(n-1),v/lam[0]**(n-1)
    lo,hi=data['fractions'](x,y,*base())
    avg=xi(v,False)-F('6.363'),xi(v,True)-F('5.417')
    if d in keys:avg=data['meet'](avg,pair(averages[keys[d],m],'turns'))
    return (lo,hi),avg
def dec(s):
    # Bound input work before constructing a Fraction from decimal exponents.
    if len(s)<=80 and re.fullmatch(r'(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d{1,2})?|\d+/[1-9]\d*',s):
        return F(s)
    raise ArgumentTypeError('Use a positive fraction or a decimal, such as 1/3 or 1e-7.')
def parse(s):
    if s in ['root1','root2','edge1','edge2']:return s
    x=dec(s)
    if not 0<=x<1:raise ArgumentTypeError('Phase must be in [0,1).')
    return x
def fmt(x,upper,p=3):
    if x is None:return 'upper bound unresolved'
    return data['bound'](x,upper,p)
def show(v,p):return '['+fmt(v[0],False,p)+', '+fmt(v[1],True,p)+']'
def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('--phase',type=parse,default=F(0),help='fraction in [0,1), root1, root2, edge1 or edge2')
    p.add_argument('--gap',type=dec,default=F(1,10**6),help='full relative V gap d between 1e-36 and 1e-6')
    p.add_argument('--turns',type=int,default=20,help='integer period count 1 through 128')
    a=p.parse_args()
    d=a.gap
    if not __debug__:raise RuntimeError('do not disable assertions')
    if not F('1e-36')<=d<=F('1e-6'):p.error('choose a gap in [1e-36,1e-6] for the reader')
    if not 1<=a.turns<=128:p.error('choose an integer number of periods from 1 through 128')
    print('Fixed Paper II ODE. Full gap',d,'requested phase',a.phase)
    print('Log Q error at most log(1.01)/2. Continuous or step 64, any offset.')
    print('Centered uses the true readings. Guarantee covers every allowed record.')
    if a.phase in ('edge1','edge2'):print('A signed edge uses a DIFFERENT phase for each sign.')
    for j in (1,-1):
        result,f,t=launch(a.phase,d,j)
        print('\n'+('Higher' if j==1 else 'Lower')+' V, phase fraction',show(f,14),label[result])
        if t is None:print('  Both decision times are infinite.')
        else:
            for m,(l,h) in enumerate(t,1):
                print('  '+('Centered' if m==1 else 'Guarantee')+' in model units',show((l,h),6))
    if a.phase==0 and d==F('1e-6'):
        print('\nAt this start on the grid from zero the exact deciding times are 9216 and 10880.')
    print('\nWhole circle, separately for either sign')
    for m in (1,2):
        late,avg=circle(d,m,a.turns)
        print('  '+('Centered' if m==1 else 'Guarantee')+' mean in turns',show(avg,7))
        print('  Fraction still waiting after',a.turns,'turns',show(late,16))
    print('\nUse decision/UNIVERSAL.md and decision/LENGTH.md for assumptions.')
    print('Uncertainty in the input enclosures can widen the printed interval beyond one turn.')
if __name__=='__main__':main()
