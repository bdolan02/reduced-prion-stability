"""Independent integer layer summation from the raw flow enclosures.
Run with python3 -I -B check_phase.py <phase-study>. No ODE replay.
"""
from bisect import bisect_left
from fractions import Fraction as F
from hashlib import sha256
from math import isqrt
from pathlib import Path
import re,sys
assert __debug__
def get(name):
    data=(Path(sys.argv[1])/name).read_bytes()
    print("input",name,sha256(data).hexdigest())
    return data.decode().splitlines()
def ints(s):
    return [(F(a),F(b)) for a,b in re.findall(r'\[([-\d.]+), ([-\d.]+)\]',s)]
def pr(x,y):
    p=10**10
    def decimal(i):
        return ('-' if i<0 else '')+str(abs(i)//p)+'.'+str(abs(i)%p).zfill(10)
    return '['+decimal(x*p//1)+', '+decimal(-(-y*p//1))+']'
def displace(deriv,d0,d1):
    assert d0<=d1
    v=[x*d for x in deriv for d in (d0,d1)]
    return min(v),max(v)
p0,p1=ints(next(l for l in get('results/seed.out') if l.startswith('period ')))[0]
arc=get('decision/fractions.out')
g0,g1=ints(next(l for l in arc if l.startswith('Lambda ')))[0]
ref={int(l.split()[2]):ints(l)[1] for l in arc if l.startswith('root panel ')}
arc={int(l.split()[1]):ints(l) for l in arc if l.startswith('arc ')}
assert list(arc)==list(range(512)) and list(ref)==[210,480]
bends=get('results/bends.out')
idx=bends.index('PASS both finite tangencies')
ratios=[ints(l)[1] for l in bends[:idx] if l.startswith('signed speed ')]
assert len(ratios)==2
S=10**18
N=2**18
def down(z):return z//1
def up(z):return -down(-z)
def outward(l,h): return down(l*S),up(h*S)
def intersect(*boxes):
    a=max(x[0] for x in boxes)
    b=min(x[1] for x in boxes)
    assert a<=b
    return a,b
def taylor(node,der,l,h,den):
    dl,dh=displace(der,l,h)
    return node[0]+dl//den,node[1]-((-dh)//den)
def amax(x):
    return max(map(abs,x))
def amin(x):
    return max(0,x[0],-x[1])
# Outer localization and on each arc the inner/outer radii coefficients.
qx=F('1.02')
qa=F('1.41')
r=F('.00126')
assert qa*g1/5/383<r
inner=outer=F()
edge={}
for u,(k,a,b,lo,hi,dr) in enumerate([(210,209,211,'293.81387','313.54957',3015),
                                     (480,479,480,'2486.96132','2571.67456',178)]):
    assert amax(ratios[u])<dr
    e=F(dr,10**6)/p0
    l,h=ref[k][0]-e,ref[k][1]+e
    assert F(k,512)<l<h<F(k+1,512)
    edge[k]=outward(l,h)
    assert F(a,512)<l-r<h+r<F(b+1,512)
    assert ((h+r)*p1<1065 if k==210 else 1335<(l-r)*p0<(h+r)*p1<1495)
    for i in range(a,b+1):
        box=arc[i][1]
        assert F(lo)<amin(box)<=amax(box)<F(hi) and (box[1]<0 if k==210 else box[0]>0)
    f=F('.590')*(qx*g0 if k==210 else qx)/F(hi)
    c=F('.602')*(qa*g1 if k==210 else qx*g1)/F(lo)
    assert 0<f<c<5*r
    inner+=2*f
    outer+=2*c
assert F('.007')<inner<outer<F('.0107')
print('PASS two-sided late coefficients',pr(inner,outer))
t0=2000/g1**19
t1=2000/g0**19
assert t1<F('.2')
ll=100*F('.007')*t0
uu=100*F('.0107')*t1
assert F('.0560')<ll<uu<F('.0857')
print('PASS late after 20 turns, full guarantee, d=1e-6, percent',pr(ll,uu))
# Propagate panel node values, avoiding the resetting seam from panel 511 to 0.
A=[outward(*arc[i][0]) for i in range(512)]
B=[outward(*arc[i][1]) for i in range(512)]
nodes=[A[0]]+[intersect(A[i-1],A[i]) for i in range(1,512)]+[A[-1]]
def edgebox(k,x0,x1):
    l,h=edge[k]
    return taylor((0,0),B[k],S*x0-N*h,S*x1-N*l,N*S)
for k in edge:
    for a in (k,k+1):
        nodes[a]=intersect(nodes[a],edgebox(k,512*a,512*a))
for i in range(512):
    nodes[i+1]=intersect(nodes[i+1],taylor(nodes[i],B[i],1,1,512))
for i in reversed(range(512)):
    nodes[i]=intersect(nodes[i],taylor(nodes[i+1],B[i],-1,-1,512))
cells=[]
for k in range(512):
    step=1 if k in (209,210,211,479,480) else 16
    for i in range(0,512,step):
        j=i+step
        x=512*k+i
        y=x+step
        w=intersect(A[k],taylor(nodes[k],B[k],i,j,N),
                         taylor(nodes[k+1],B[k],i-512,j-512,N))
        if k in edge:w=intersect(w,edgebox(k,x,y))
        l=amin(w)*1000//602
        h=-(-amax(w)*1000//590)
        assert 0<=l<=h
        cells.append((x,y,l,h))
assert len(cells)==18784 and sum(y-x for x,y,_,_ in cells)==N
print('PASS signed response cells',len(cells),'weights',N)
# Accumulate by threshold layer. For each (j,q), all cells at or above the
# cutoff contribute the same decrease except at the time cap. At the cap,
# use a weight-by-decrease prefix sum. Directed integer inequalities suffice.
steps=11
G=2**steps
assert g1**12<1000 and 192<qx*g0**10
K=26
T=10**10
D=N*T
small=F('.0107')*g0**(2-K)*g0/(g0-1)
assert g0**(2-K)<F('.2')
assert F('.0107')*g0**(2-32)*g0/(g0-1)<F('1e-8')
assert F('.0107')*2*10**6/g0**63*g0/(g0-1)<F('1e-9')
examples=[]
for e in range(6,10):
    for m in (1,2):
        v=m*10**(e-3)
        J=max(j for j in range(90) if g1**j<=v)
        assert g1**J<=v<g0**(J+1)
        examples.append((e,m,J,down(S*v/g1**J),up(S*v/g0**J)))
def sumgrid(lower):
    def roundout(x): return down(x) if lower else up(x)
    v=roundout(S*(g0 if lower else g1))
    for _ in range(steps):v=isqrt(S*v) if lower else 1+isqrt(S*v-1)
    grid=[S]
    for _ in range(G):grid.append(grid[-1]*v//S if lower else -(-grid[-1]*v//S))
    assert (grid[-1]<=S*g0 if lower else grid[-1]>=S*g1)
    grid.extend(x[3 if lower else 4] for x in examples)
    cellsort=sorted((h if lower else l,y-x,(y if lower else x)*T) for x,y,l,h in cells)
    delta=[c[0] for c in cellsort]
    weights=[0]
    for z,w,f in cellsort:weights.append(weights[-1]+w)
    sums=[K*D*N]*len(grid)
    prev=(K+1)*D
    last=F()
    for j in reversed(range(-10,K)):
        power=(max if lower else min)(g0**j,g1**j)
        rows=(1335,1215,1165,1065) if lower else (2850,2790,2725,1495)
        for q,o in zip((102,113,131,141),rows):
            cut=F(q,100)/power
            assert cut>last
            last=cut
            base=(j+1)*D+roundout(o*D/(p1 if lower else p0))
            # At the top, base may exceed prev when both times are truncated.
            base=min(base,(K+1)*D)
            assert base<=prev
            if base==prev:continue
            if prev>K*D:
                pref=[0]
                for z,w,f in cellsort:
                    diff=min(K*D,prev-f)-min(K*D,base-f)
                    pref.append(pref[-1]+w*diff)
            a,b=cut.numerator,cut.denominator
            for t,g in enumerate(grid):
                first=bisect_left(delta,(a*g+b-1)//b)
                sums[t]-=((pref[-1]-pref[first]) if prev>K*D else (N-weights[first])*(prev-base))
            prev=base
    assert all(sums[j]<=sums[j+1] for j in range(G))
    return [F(v,D*N) for v in sums]
lower=sumgrid(True)
upper=sumgrid(False)
L=min(lower[i]-F(i+1,G) for i in range(G))
H=max(upper[i+1]-F(i,G) for i in range(G))+small
print('all residues, grid',G,'cap',K,'offset interval',pr(L,H))
assert F('-6.363')<L<H<F('-5.417')
limits=['6.6739 7.4452','7.9510 8.7784','10.9648 11.8034','12.2200 13.0951',
        '15.2418 16.1112','16.6013 17.3750','19.6236 20.3971','20.9245 21.7355']
for i,(e,m,J,*_) in enumerate(examples):
    l=J+lower[G+1+i]
    h=J+upper[G+1+i]+small
    print('fixed d=1e-'+str(e),'m='+str(m),'mean',pr(l,h))
    a,b=map(F,limits[i].split())
    assert a<l<h<b
print('PASS all-gap mean offset and all eight rounded fixed-gap intervals')
# Independently check the distance conversion constants on the finer cover.
# The seam is included through translates of each root interval. For cells
# assigned unequivocally to one root in the same turn integrate the entire
# intervening derivative hull as a second test.
edges=[(k,t,l+t*S,h+t*S) for k,(l,h) in edge.items() for t in (-1,0,1)]
slopes={}
for k0 in edge:
    for k in range(512):
        scope=B[min(k,k0):max(k,k0)+1]
        box=min(a for a,_ in scope),max(b for _,b in scope)
        slopes[k0,k]=amin(box),amax(box)
for i,j,l,h in cells:
    assert h<192*S
    ds=[(amin((i*S-N*b,j*S-N*a)),amax((i*S-N*b,j*S-N*a))) for k,t,a,b in edges]
    d0,d1=min(d[0] for d in ds),min(d[1] for d in ds)
    below,above=l*N>383*d1,h*N<4359*d0
    if not (below and above):
        m=next(m for m,d in enumerate(ds) if d[1]==d1)
        assert all(d[0]>d1 for y,d in enumerate(ds) if y!=m)
        k,t,*_=edges[m]
        assert t==0
        a,b=slopes[k,i//512]
        below=below or a*1000>383*602*S
        above=above or b*1000<4359*590*S
    assert below and above,(i,j,l,h,d0,d1,below,above)
print('PASS all distance constants 383, 4359 and 192 using signed-root derivative hulls')
# For each late test sort cells by the sufficient threshold x_n.
import csv
def lower_a(time):
    return (102*g0 if time<1065 else 141 if time<1165 else 131 if time<1215 else 113 if time<1335 else 102)
def upper_c(time):
    return (141*g1 if time<2725-p0 else 131*g1 if time<2790-p0 else 113*g1 if time<2850-p0 else 102*g1 if time<1495 else 141)
def distribution(bound):
    weighted=[]
    for i,j,l,h in cells:
        value=F(100*h,S)/lower_a(j*p1/N) if bound=='low' else F(100*l,S)/upper_c(i*p0/N)
        weighted.append((value,j-i))
    keys,totals=[],[0]
    for value,weight in sorted(weighted):
        keys.append(value)
        totals.append(totals[-1]+weight)
    return lambda s:F(totals[bisect_left(keys,s)],N)
def check():
    lo=distribution('low')
    hi=distribution('high')
    count=0
    rows=csv.DictReader(get('tables/late_fraction.csv'))
    for row in rows:
        m,e,n=map(int,(row['m'],row['exponent'],row['turns']))
        x0=m*10**(e-3)/g1**(n-1)
        x1=m*10**(e-3)/g0**(n-1)
        l,h=lo(x0),hi(x1)
        if x1<=F('.2'):
            l,h=max(l,F('.007')*x0),min(h,F('.0107')*x1)
        assert F(row['late_fraction_lo'])<=l<=h<=F(row['late_fraction_hi']),(m,e,n,pr(l,h))
        if (e,m)==(6,2) and n in (8,10,15,20,25,30):
            print('Figure 4B',n,pr(l,h))
        count+=1
    assert count==512
    print('PASS 512 displayed late-fraction bounds from the alternate cover')
check()
