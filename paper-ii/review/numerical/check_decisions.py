"""Independent, standard-library audit of reported Paper II decision constants.
Usage: python3 -I -B check_decisions.py <paper-ii>
Reads only stored input/transcript bounds and the printed coordinates. Does not solve ODEs.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from hashlib import sha256
import re,sys

assert __debug__
src=Path(sys.argv[1])

def load(name):
    data=(src/name).read_bytes()
    print("input",name,sha256(data).hexdigest())
    return data.decode('utf-8')

def ints(s):
    return [(F(a),F(b)) for a,b in re.findall(r'\[([-\d.]+), ([-\d.]+)\]',s)]

def fs(s):
    return tuple(map(F,s.split()))

def show(x,places=12,up=False):
    m=10**places
    a=-((-m*x)//1) if up else m*x//1
    return ('-' if a<0 else '')+str(abs(a)//m)+'.'+str(abs(a)%m).zfill(places)

def supab(box):
    return max(abs(t) for t in box)

P0,P1=ints(load('results/seed.out').split('period ')[1].splitlines()[0])[0]
normal=load('results/phase.out')
g0,g1=ints(normal.split('Lambda ')[1].splitlines()[0])[0]
assert F('1.70396')<g0<g1<F('1.704') and F('1587.24')<P0<P1<F('1587.245')
q=abs(ints(normal.split('\nnormal ')[1].splitlines()[0])[2][0])
s=F(1,400)
pc=F('1.673')
assert int(1000*q/(1-F('.403')*q))==1672
assert 1-F('.403')*F('1.009')>F('.590') and 1-F('.403')*F('.989')<F('.602')
chart=next(l for l in load('results/charts.out').splitlines() if l.startswith('  Pu '))
(A,B,C,D)=ints(chart)
growth_lo,growth_hi=fs('1.692 1.716')
assert A[0]-s*supab(B)>growth_lo and A[1]+s*supab(B)<growth_hi
assert supab(C)+s*supab(D)<s*growth_lo
assert F('1.70')*supab(C)+supab(D)<F('.054')
gtable=load('decision/growth.out').splitlines()
assert all(supab(ints(l)[2])<bound for l,bound in zip(gtable[3:],fs('1.452 3.552 4.501')))
low,high=ints(gtable[1])[2]
tv=supab(ints(gtable[2])[2])
assert F('-1.237')<low<=high<F('-1.235') and tv<F('.516')
assert 128*(F('1.235')-F('.516')*s)>220*(growth_hi-1)
assert 128*(F('1.237')+F('.516')*s)<230*(growth_lo-1)
A1=F('1.452')+F('3.552')*s
B1=F('3.552')+F('4.501')*s
scale=F('1.70396')*(1-s*pc)
assert (F('1.70')*A1+B1)/scale<F('3.57')
assert (A1+s*B1)/(2*scale)<F('.434')
ds=F('.0036')/(growth_lo-1)
cs=F('.000501')/(1-F('.054'))
cumsum=F('3.57')*cs+F('.434')*ds
assert cumsum<F('.00416')
a,b=fs('.991 1.009')
assert (1-F('.00416'))/(1+s*pc)>a
assert 1/(1-F('.00416'))/(1-s*pc)<b
t=128*(F('.000103')+(F('1.33')+F('.61')*s)*ds+(F('1.33')*F('1.70')+F('.61'))*cs)
assert t<F('1.2')
print('PASS graph and cone, accumulated relative and clock errors below',show(cumsum,up=True),show(t,up=True))
rows=fs('1.02 1.13 1.31 1.41 1.752')
L=(1335,1215,1165,1065)
U=(2850,2790,2725,1495)
assert [y-x for x,y in zip(L,U)]==[1515,1575,1560,430] and 1575<P0
assert rows[0]*g1<rows[-1]
X0=F('.000192')
assert 2*b*F('.00102')*growth_hi<F('.0036')
for m in [1,2]:
    k=m+4
    assert g1**(k-2)*X0*1000/m<rows[0]
    assert b*rows[-1]*m/(1000*growth_lo**(k-1))<F('.00026')
    assert F('.224')*m<F('.5')
    assert (230*b*rows[-1]/1000-F('.224'))*m<F('.5')
# From the exact true mark at local time zero, bound each successive true
# coordinate and its clock error with the displayed worst-case gradients.
last=fs('.000342 .000502 0')
u0,v0,drift=last
stages=[fs(s) for s in ['.000493 .000029 .098','.000769 .000004 .184',
    '.001315 .000004 .315','.002255 .000006 .539','.003869 .000010 .923','.006639 .000017 1.583']]
for i,(u,v,tau) in enumerate(stages,1):
    di=F('.00026')*growth_hi**i
    ci=F('.000501')*F('.054')**i
    drift+=128*(F('1.33')*u0+F('.61')*v0)
    u0=di+F('1.70')*ci
    v0=s*di+ci
    assert u0<u and v0<v and drift<tau
    if i<=5:assert u<F('.0045') and v<F('.00051')
print('PASS trigger, overshoot, six stage boxes')
# The order of comparison in lower.cpp and upper.cpp is 1/m_code=m_paper/2.
lh=sum(F((-1)**(i+1),i*100**i) for i in range(1,9))
rh=lh+F(1,9*100**9)
assert F('.009950330853167')<lh<rh<F('.009950330853169')<2*F('.004976')<F('.010')
panels={}
for line in load('decision/shadow.out').splitlines():
    if not line.startswith('panel '):continue
    k=int(line.split()[1])
    box=ints(line)
    assert len(box)==3
    panels[k]=box
assert sorted(panels)==list(range(-1592,1600,2))
assert P1+128*F('.000103')+F('.5')<1592 and 128*F('12.46')+F('.5')<1600
# Enumerate affine maxima. The numerator from varying v is symmetric.
def prefix(B,start,end,cap):
    verts={(0,0),(X0,0)} if start<0 else {(0,0),(X0,0),(B,220*(B-X0)),(B,230*B)}
    top=F()
    for k in range(start,end+1,2):
        yu,yv,yt=panels[k]
        vsup=supab(yv)*s if start>=0 else 0
        for x,z in verts:
            av=x*yu[0]
            bv=x*yu[1]
            cv=(z-F('.224'))*yt[0]
            dv=(z-F('.224'))*yt[1]
            top=max(top,max(bv+max(cv,dv),-av-min(cv,dv))+vsup*x)
    assert top<cap<lh/2
    print('PASS common prefix offsets',start,'through',end,'max/m below',show(top,up=True))
prefix(X0,-1592,-2,F('.004948'))
prefix(b*rows[0]/1000,0,1598,F('.004962'))
for r,cap in enumerate(fs('.004900 .004922 .004860 .004781')):
    prefix(b*rows[r+1]/1000,0,L[r]+5,cap)
# Rebuild the inequalities for every offset from the final stage-2 bounds.
limits={}
uniform=load('decision/uniform.out')
for line in uniform.splitlines():
    if line.startswith('limit '):
        _,m,t,*rest=line.split()
        limits[int(m),int(t)]=tuple(supab(q) for q in ints(line))
assert len(limits)==8
centers=list(range(-31,32,2))
assert len(centers)==32 and centers[0]-1==-32 and centers[-1]+1==32
assert all(y-x==2 for x,y in zip(centers,centers[1:]))
for m,times,required in [(1,[9152,9088,9024,7808],fs('.000989 .001109 .001296 .001387')),
                          (2,[10752,10688,10624,9344],fs('.001000 .001115 .001292 .001360'))]:
    k=m+4
    for r,tfinal in enumerate(times):
        dx,dv,_=limits[m,tfinal]
        # Include the < 1e-9 chart centering errors and stage-2 true radii.
        assert dx+F('.000769')+F('1e-9')<F('.001281')<F('.0015')
        assert dv+F('.000004')+F('1e-9')<F('.000019')<F('.00025')
        threshold=(dx+F('1.70')*dv)*growth_hi**(k-3)/(m*(1-F('1.70')*s))
        available=a*rows[r]/1000
        assert threshold<required[r]<available
        clocks=[512+64*i for i in range(12)]+[704,1088,896,512,1216,384,1344,256,1408,1472,3008,4608,6208,7808]
        if m==2:clocks.append(9344)
        clocks.append(tfinal)
        assert min(clocks)-32-F('1.2')>0 and all(t%64==0 and t<=tfinal for t in clocks)
        room=U[r]-tfinal-32-F('1.2')+(k-1)*P0
        assert room>0
        print('PASS upper',m,r+1,'sign slack above',show(available-threshold),'time slack above',show(room))
# Exact marked prefixes. Compare the decimal witnesses to the manuscript.
raw=load('decision/lower.cpp')
cand={(int(sgn),2//int(factor)):tuple(map(F,(x,h,y))) for sgn,factor,x,h,y in
      re.findall(r'witness\(o,d,(-?1),([12]),lens\("([^"]+)","([^"]+)","([^"]+)"\)\)',raw)}
assert len(cand)==4
paper_witnesses = {
    (1, 1): ('-0.970203041641441', '-4.301038153719908', '-8.944645639841634'),
    (-1, 1): ('-1.029702277377266', '-4.307860220786528', '-8.944793281887258'),
    (1, 2): ('-1.030007762825166', '-4.302049344828909', '-8.938946618597878'),
    (-1, 2): ('-0.970064097879098', '-4.306854978137419', '-8.950488263427913'),
}
assert cand == {k: tuple(map(F, v)) for k,v in paper_witnesses.items()}
lower=load('decision/lower.out')
upper=load('decision/upper.out')
ns=0
for j,m in sorted(cand):
    ix=144 if m==1 else 170
    tag=f'{j} factor 1/{2//m}'
    lower1=next(l for l in lower.splitlines() if l.startswith('alternative '+tag))
    lower2=next(l for l in lower.splitlines() if l.startswith('PASS lower '+tag))
    upper1=next(l for l in upper.splitlines() if l.startswith('PASS upper '+tag))
    assert ints(lower1)[1][0]>0 and ints(lower2)[0][0]>F('.00000456' if m==1 else '.0000908')
    assert f'through {64*(ix-1)} samples {ix} ' in lower2
    assert f'at {64*ix} ' in upper1 and f'kept {1 if m==1 else 16} empty 0' in upper1
    (smin,smax),(ulo,uhi),(vlo,vhi)=ints(upper1)
    assert smin>F('1e-5' if m==1 else '3.5e-7')
    assert uhi+F('1e-9')<F('.001') and vhi+F('1e-9')<F('.0005')
    assert F('.403')*uhi+vhi<F('.0008')
    ns+=ix
assert ns==628
clocks=[int(l.split()[1]) for l in upper.splitlines() if l.startswith('clock ')]
assert clocks==[896,2880,4480,6080,7680,9216,10880]
assert all(c%64==0 for c in clocks) and (clocks[-1]-clocks[-2])//64==26
assert upper.index('PASS upper -1 factor 1/2')<upper.index('clock 10880')
record=load('decision/record.out')
obs={(int(l.split()[0]),int(l.split()[1])):ints(l)[0] for l in record.splitlines()}
def discrepancy(j,k,t):
    X=obs[j,t];Y=obs[k,t]
    return max(0,X[0]-Y[1],Y[0]-X[1]),max(X[1]-Y[0],Y[1]-X[0])
assert all(discrepancy(j,0,t)[1]+F('.009950330853169')<F('.0105')
           for j in (-1,1) for t in range(192,1473,64))
assert max(discrepancy(1,-1,i*64)[1] for i in range(119))<F('.008530')<lh
assert discrepancy(1,-1,119*64)[0]>F('.010153')>rh
assert discrepancy(1,-1,124*64)[1]<F('.008856')<lh
print('PASS exact marked decisions, 628 witness comparisons in transcript and early saddle constraints, sampled gap')
# If the m=1 trigger is z, m=2 triggers k indices later at z*(Lambda**k)/2.
# For each candidate k use broad envelopes of z, both endpoints included.
assert 1<g0<g1<2<g0**2
pairs=[]
for k,r,t in product([1,2],range(4),range(4)):
    first_lo=rows[r]; first_hi=min(rows[r+1],rows[0]*g1)
    next_lo=rows[t]; next_hi=min(rows[t+1],rows[0]*g1)
    if max(first_lo,next_lo*2/g1**k)<=min(first_hi,next_hi*2/g0**k):
        pairs.append((k,r+1,t+1))
        assert (k-1)*P0+L[t]-U[r]>=-1510
        assert (k-2)*P0+U[t]-L[r]<=280
assert len(pairs)==8
assert 64<P0-1510 and 2*P1+280<64*54
print('PASS possible index shift, m=1 row, m=2 row',pairs)
print('PASS strict difference bounds P-1510 and 2P+280, possible extra step counts in 2..53')
# The late-region tests are conservative comparisons over two rows of turn numbers.
# Let u=i+1-n, z=sn*Lambda**u. Test the endpoint transitions in theta
# against both threshold tables. For u>=1 all lower bounds exceed nP. For
# u<=-2 all upper bounds precede nP.
assert min(L)>0 and max(U)<2*P0
assert L[-1]>L[0]-P0 and U[-1]>U[0]-P0
for p in (P0,P1):
    for g in (g0,g1):
        # For 0<=theta<P and i=n-1: lower test L>theta. At i=n-2:
        # upper test U<=P+theta. The sole possible earlier upper win at
        # i=n-1 is the last row, with U=1495.
        assert 0<U[2]-p<U[1]-p<U[0]-p<U[3]<p
        assert min(U[:3])>p and U[3]<p and max(L)<p
        pts=sorted({0,*L,U[3],U[2]-p,U[1]-p,U[0]-p,p})
        for theta in [*pts[:-1],*((a+b)/2 for a,b in zip(pts,pts[1:]))]:
            cutoff_a=next((rows[r] for r in range(4) if L[r]<=theta),rows[0]*g)
            cutoff_c=rows[3] if U[3]<=theta else next(rows[r]*g for r in range(4) if U[r]<=p+theta)
            assert cutoff_a==(rows[0]*g if theta<1065 else F('1.41') if theta<1165 else
                F('1.31') if theta<1215 else F('1.13') if theta<1335 else F('1.02'))
            assert cutoff_c==(F('1.41')*g if theta<2725-p else F('1.31')*g if theta<2790-p else
                F('1.13')*g if theta<2850-p else F('1.02')*g if theta<1495 else F('1.41'))
print('PASS late-test endpoint comparisons')
# Twelve-reading argument. All exp bounds below are rational Taylor sums
# with the upper tail estimated by a geometric series.
def expbounds(x):
    if x<0:
        lo,hi=expbounds(-x)
        return 1/hi,1/lo
    assert x<20
    total=term=F(1)
    for i in range(1,100):
        term*=x/i
        total+=term
    upper=total+term*x/100/(1-x/101)
    z=10**20
    return F((total*z)//1,z),F(-((-upper*z)//1),z)
assert F(8900,128000000)<F('.000070') and F('.403')*F('.000070')<F('.000029')
stage0=tuple(map(supab,ints(next(l for l in uniform.splitlines() if l.startswith('true at 896')))))
assert all(a<b for a,b in zip(stage0,fs('.003073 .000335 .001644')))
assert F('.003073')+F('.078')==F('.081073')<F('.10')
assert F('.000335')+F('.109')==F('.109335')<F('.18')
assert max(discrepancy(j,0,t)[1]+F('.009950330853169')
           for j in (-1,1) for t in range(192,1473,64))<F('.0105')
assert 256*expbounds(F('-11.94'))[1]<F('.0017')
a=expbounds(F('.0986'))[0]
change=(expbounds(F('.010')/640)[1]-1)*(a+1)/(a-1)
assert 1-change>expbounds(F('-.21')/640)[1]
assert 1+change<expbounds(F('.21')/640)[0]
vmin=2-F('.938')*expbounds(F(576,16384))[1]
vmax=2-F('1.02')*expbounds(F(-576,16384))[0]
assert vmin/F('1.0017')-1>F('.008')+F('.42')/64
assert vmax-1<F('.030')-F('.42')/64
assert F('.98')/F('1.0017')-1>F('-.062')
assert -22-F('.21')-64*F('.062')>-27
assert -12+F('.21')+64*F('.062')<F('-7.8')
assert expbounds(F('-7.8'))[1]<F('.0007')
assert 256*expbounds(F('-14.29'))[1]<F('.00025')
assert expbounds(F('-12.71')/640)[0]>F('.975')
assert expbounds(F('11.2')/640)[1]<F('1.025')
assert 2*F('1.025')-F('.98')/F('1.00025')<F('1.12')
assert 128*F('1.062')<136
p0,p1=[1/(1-t) for t in expbounds(F('-.3'))]
q0,q1=p0-1,p1-1
k0,k1=F('1.5')*p0-5,F('1.5')*p1-5
l0,l1=5-F('1.5')*q1,5-F('1.5')*q0
assert min(l0,k0)>0 and max(k1,l1)<F('.8')
assert p1+q1<F('6.72')
assert k0*p0>l1*q1
assert (l1*p1+k1*q1+(k1*p1-l0*q0))/F('1.5')<F('4.01')
A,R,Y,a,c=fs('.24 .12 .012 .046 .107')
e=F('.010')
E=F('.00025')*(R+136*Y)+F('.0007')*A/128
J=R/128+F('.0007')*A
C=F('.8')*(E+F('.75')*J)+F('.025')*(a+F('.8')*(R+E)+Y)
T=[a+F('1.5')*(R+E),c+F('1.5')*J,
   e+F('.8')*F('1.025')*((R+E)/128+F('1.12')*(A+Y)/640),
   F('4.01')*e+C,2*(F('6.72')*e+C)/F('1.5')]
assert all(x<y for x,y in zip(T,(A,R,Y,a,c)))
assert a+(R+E)/4<F('.076110') and c+J/4<F('.107277') and Y<F('.014516')
print('PASS twelve-reading inequality chain, marked entry and 42 full-tolerance saddle tests')
# Worked examples from stored initial distance enclosures and raw periods.
import csv
roots=[ints(l)[:2] for l in normal.splitlines() if l.startswith('root panel ')]
assert len(roots)==2
for root,frac in zip(roots,fs('.411054363 .937599397')):
    assert all(abs(x-frac)<F('5e-10') for x in root[1])
assert (F('1.452')*F('1.70')**2+2*F('3.552')*F('1.70')+F('4.501'))/(2*(g0-F('.054')**2))<7
ex=load('tables/decision_examples.csv')
example_bounds={(1,1):(44855,45286),(1,2):(46442,46873),(2,1):(45606,46037),(2,2):(47344,48920)}
seen=set()
for row in csv.DictReader(ex.splitlines()):
    tag=row['start']
    exponent,j,m,i=[int(row[k]) for k in ('exponent','sign','m','index')]
    r=int(row['row_lo'])-1
    assert int(row['row_hi'])==r+1
    x,y=F(row['D0_lo']),F(row['D0_hi'])
    assert 0<x<=y<192*F(1,10**exponent)
    z0,z1=1000*x*g0**i/m,1000*y*g1**i/m
    assert z1/g1<rows[0] and rows[r]<=z0<=z1<rows[r+1]
    if tag.startswith('root'):
        n=int(tag[-1])
        theta0,theta1=roots[n-1][0]
        assert row['label']=='A'
    else:
        f=F(tag)
        theta0,theta1=f*P0,f*P1
    low=(i+1)*P0-theta1+L[r]
    high=(i+1)*P1-theta0+U[r]
    assert F(row['time_lo'])<=low<high<=F(row['time_hi'])
    if exponent==6 and tag.startswith('root'):
        left,right=example_bounds[n,m]
        assert left<low<high<right and i==25+n+m
        if n==1:
            assert r==3 and F('9.6333e-10')<x<=y<F('9.6335e-10')
    if (tag,exponent,j,m)==('0/128',6,1,2):
        assert r==1 and i==5 and 10738<low<high<12314
        assert F('.0001764115')<x<=y<F('.0001764125')
        assert F('1.267065')<z0<=z1<F('1.267075')
    seen.add((tag,exponent,j,m))
assert seen==set(product([f'{i}/128' for i in range(128)]+['root1','root2'],range(6,10),[-1,1],[1,2]))
print('PASS all 2080 example row and clock bounds from supplied D0 values')
quiet=load('results/quiet.out').splitlines()
assert F('4.83')+F('3.18')*F('1.23')*(1+1/F('.36'))<20
for start,limit in ((0,379),(9,41)):
    mark,time,tail=ints(quiet[start+6])
    assert 20*mark[1]+F('3.18')*time[1]<limit
    vmax,ratio=ints(quiet[start+7])
    assert vmax[1]<limit and ratio[1]<F('1.001')
    assert expbounds(F(limit,10**6))[1]<F('1.001')
print('PASS both response-zero all-time tail comparisons from stored entry and prefix enclosures')
# Optional last crossing. When m=1 the fifth true stage is i+1.
assert F('1.716')*F('.001767768')<F('.0036') and 2*F('.001767768')<F('.0036')
assert F('1.70')*F('.000501')<F('.0012')
assert F('.000342')<F('.0012') and F('.000502')<F('.00051')
ref0=fs('.003073 .000335 .001644')
trial=sum(a*b for a,b in zip(ref0,fs('18.8351 79.7513 2.516')))
bracket=128*F('.00065')
assert trial+bracket+stages[0][2]<4
maxdiff=F()
for (u,v,tau),(_,_,tnext) in zip(stages,stages[1:]):
    diff=F('158.211')*u+F('65.886')*v+tau+bracket+tnext
    maxdiff=max(diff,maxdiff)
    assert diff<4
for u,v,_ in stages:
    H=F('-4.304472026')
    Y=F('-8.944704379')
    du=u+F('1e-9')
    dy=v+F('1e-9')+F('.403')*du
    assert F('-4.32')<H-du<H+du<F('-4.29')
    assert F('-8.95')<Y-dy<Y+dy<F('-8.94')
e=expbounds(F('-.6'))[1]
assert F('4.4')+e/128+32768*expbounds(F('-8.8'))[1]<10
assert e<1 and 1+F('4.4')/128<F('1.04')
assert 128*(expbounds(F('8.5')/640)[1]-1)<2
assert 10*F(4,128)<F('.4') and F('1.04')*F(4,128)<F('.08') and 2*F(4,128)<F('.14')
print('PASS optional sixth stage, uniqueness domain and crossing-time deviation below',show(maxdiff,up=True))
