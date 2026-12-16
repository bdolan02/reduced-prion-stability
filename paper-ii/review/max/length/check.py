# Independent phase length audit from the supplied derivative and detector enclosures.
# Run from the phase directory using python3 -I -B review/max/length/check.py.
from fractions import Fraction as Q
from pathlib import Path
from itertools import accumulate
from bisect import bisect_right
import re,csv
def read(path):
    return Path(path).read_text()
def extract(row):
    x=[(Q(a),Q(b)) for a,b in re.findall(r'\[(-?\d+\.\d+), (-?\d+\.\d+)\]',row)]
    assert all(a<=b for a,b in x)
    return x
def single(rows,prefix):
    r,=[l for l in rows.splitlines() if l.startswith(prefix)]
    return extract(r)
phase=read('results/phase.out')
P=single(read('results/seed.out'),'period ')[0]
lambdaL,lambdaU=single(phase,'Lambda ')[0]
full=read('decision/fractions.out')
assert full.startswith(phase)
panels=full[len(phase):].splitlines()
N=len(panels)
assert N==512
A,B,G,H=[],[],[],[]
for k,row in enumerate(panels):
    assert row.split()[:2]==['arc',str(k)]
    (a,b),(g,h)=extract(row)
    A.append(a);B.append(b);G.append(g);H.append(h)
s1,s2=Q('.590'),Q('.602')
assert s1*(1+Q('.403')*Q('1.70'))<1<s2*(1+Q('.403')*Q('1.646'))
alpha,beta,gamma,delta=map(Q,['1.02','1.13','1.31','1.41'])
# Vary the time cut independently by considering all feasible trigger indices.
assert lambdaU*alpha<Q('1.752') and lambdaL*alpha>delta and 2*P[0]>2850 and P[0]>1495
r0=Q('.00126'); cap=Q('.2'); c=Q('.007'); C=Q('.0107')
assert 383*r0>delta*lambdaU*cap
R=[]
aNodes=[max(A[max(0,i-1):min(i+1,N)]) for i in range(N+1)]
bNodes=[min(B[max(0,i-1):min(i+1,N)]) for i in range(N+1)]
factors=[]
for n,(panel,shift) in enumerate([(210,Q('.003015')),(480,Q('.000178'))]):
    lo,hi=single(phase,f'root panel {panel} time ')[0]
    l,h=(lo-shift)/P[1],(hi+shift)/P[0]
    R.append((l,h))
    assert Q(panel,N)<l<h<Q(panel+1,N)
    for i in (panel,panel+1):
        possible=[z*(Q(i,N)-t) for z in (G[panel],H[panel]) for t in (l,h)]
        aNodes[i]=max(aNodes[i],min(possible))
        bNodes[i]=min(bNodes[i],max(possible))
    selected=[j for j in range(N) if Q(j,N)<h+r0 and Q(j+1,N)>l-r0]
    assert selected==([209,210,211] if n==0 else [479,480])
    assert all(H[j]<0 for j in selected) or all(G[j]>0 for j in selected)
    rates=[abs(y) for j in selected for y in (G[j],H[j])]
    if n==0:
        assert (h+r0)*P[1]<1065 and (h+r0)*P[1]+P[1]<2725
        a,b=alpha*lambdaL,delta*lambdaU
    else:
        assert 1335<(l-r0)*P[0]<(h+r0)*P[1]<1495 and (l-r0)*P[0]+P[0]>2850
        a,b=alpha,alpha*lambdaU
    small=s1*a/max(rates)
    large=s2*b/min(rates)
    assert small<large and large*cap<r0
    factors.append((2*small,2*large))
assert r0<R[0][0] and R[0][1]+2*r0<R[1][0] and R[1][1]+r0<1
lower,upper=map(sum,zip(*factors))
assert c<lower<upper<C
assert Q('.383')<c/(C*lambdaU)<C/(c*lambdaL)<Q('.898')
print('PASS tail, factors after summing both sides of both edges',float(lower),float(upper))
# A direct cone from EVERY node to every other node, using integrated lower and upper slopes.
L=list(accumulate((g/N for g in G),initial=Q(0)))
U=list(accumulate((h/N for h in H),initial=Q(0)))
AL=[x-y for x,y in zip(aNodes,L)]; AU=[x-y for x,y in zip(aNodes,U)]
BL=[x-y for x,y in zip(bNodes,L)]; BU=[x-y for x,y in zip(bNodes,U)]
a=[max(L[i]+max(AL[:i+1]),U[i]+max(AU[i:])) for i in range(N+1)]
b=[min(U[i]+min(BU[:i+1]),L[i]+min(BL[i:])) for i in range(N+1)]
assert all(x<=y for x,y in zip(a,b))
assert b[0]<a[N] or b[N]<a[0]
print('PASS',len(a),'independent nodes with distinct seam values')

# Accumulate each cell's contribution directly onto the 512 test abscissae.
# Bisect the ABSCISSAE. Do not sort, duplicate or bisect a multiset of cells.
cases=[(e,m,n) for e in range(6,10) for m in (1,2) for n in range(1,65)]
def queries(lam):
    return sorted((Q(m*10**(e-3))/lam**(n-1),(e,m,n)) for e,m,n in cases)
ql=queries(lambdaU); qh=queries(lambdaL)
xl=[z[0] for z in ql]; xh=[z[0] for z in qh]
cl=[0]*(len(cases)+1); ch=[0]*(len(cases)+1)
units=N*N
nCells=0; cursor=0; cells=[]
edges=[alpha,beta,gamma,delta]
ends=[beta,gamma,delta,alpha*lambdaL]
Lcut=[1335,1215,1165,1065]; Ucut=[2850,2790,2725,1495]
unwrapped=[(r+k,t+k) for r,t in R for k in [-1,0,1]]
for i in range(N):
    width=1 if i in (209,210,211,479,480) else 32
    for left in range(i*N,(i+1)*N,width):
        assert cursor==left
        cursor+=width
        nCells+=1
        lo=Q(left,units);hi=Q(cursor,units)
        l0=lo-Q(i,N);h0=hi-Q(i,N)
        l1=lo-Q(i+1,N);h1=hi-Q(i+1,N)
        assert l1<=h1<=0<=l0<h0
        vmin=max(A[i],a[i]+min(G[i]*l0,G[i]*h0),a[i+1]+min(H[i]*l1,H[i]*h1))
        vmax=min(B[i],b[i]+max(H[i]*l0,H[i]*h0),b[i+1]+max(G[i]*l1,G[i]*h1))
        assert vmin<=vmax
        far=min(max(hi-r,t-lo) for r,t in unwrapped)
        near=min(max(0,lo-t,r-hi) for r,t in unwrapped)
        dlo=max(383*near,max(0,vmin,-vmax)/s2)
        dhi=min(4359*far,max(-vmin,vmax)/s1,Q(192))
        assert 0<=dlo<=dhi
        cells.append((lo,hi,dlo,dhi,width))
        # For i=n-1, increase the late cut one row at a time.
        ta=alpha
        for top,crit in zip(ends,Lcut):
            if hi*P[1]<crit:ta=top
        # Check all early rows at i=n-2 then i=n-1.
        tb=alpha*lambdaU**2
        for k in (1,0):
            for bottom,crit in reversed(list(zip(edges,Ucut))):
                if P[0]*(lo+k)>=crit:tb=bottom*lambdaU**k
        assert ta<=tb
        cl[bisect_right(xl,dhi/ta)]+=width
        ch[bisect_right(xh,dlo/tb)]+=width
assert cursor==units and nCells==10672
def count(ordered,delta):
    vals={}
    for (x,key),total in zip(ordered,accumulate(delta)):
        vals[key]=Q(total,units)
    return vals
lower=count(ql,cl);upper=count(qh,ch)
for x,key in ql:lower[key]=max(lower[key],c*min(x,cap))
for y,key in qh:
    if y<=cap:upper[key]=min(upper[key],C*y)
assert all(0<lower[k]<=upper[k]<=1 for k in cases)
def data(name):
    return list(csv.reader(read('tables/'+name+'.csv').splitlines()))[1:]
def lowerDecimal(v,digits):
    return Q(int(v*10**digits),10**digits)
def upperDecimal(v,digits):
    return -Q((-v*10**digits)//1,10**digits)
seen=set()
for row in data('late_fraction'):
    key=tuple(map(int,row[:3]))
    assert key not in seen
    seen.add(key)
    n=key[2]
    want=(lowerDecimal(P[0]*n,6),upperDecimal(P[1]*n,6),
          lowerDecimal(lower[key],20),upperDecimal(upper[key],20))
    assert tuple(map(Q,row[3:]))==want,(row,want)
assert seen==set(cases)
print('PASS',nCells,'cells covering',cursor,'units. Every fraction and sampling time agrees for',len(cases),'rows')

def series(e,m):
    return [(e,m,n) for n in range(1,65)]
means=set()
for row in data('mean_duration'):
    e,m=map(int,row[:2])
    assert (e,m) not in means
    means.add((e,m))
    keys=series(e,m)
    M=m*10**(e-3)
    assert M/lambdaL**63<cap
    # Sum the geometric tail directly from n=65, with ratio 1/lambda.
    l=sum(lower[k] for k in keys)+M*c/(lambdaU**64*(1-1/lambdaU))
    u=sum(upper[k] for k in keys)+1+M*C/(lambdaL**64*(1-1/lambdaL))
    want=(lowerDecimal(l,6),upperDecimal(u,6),lowerDecimal(l*P[0],3),upperDecimal(u*P[1],3))
    assert tuple(map(Q,row[2:]))==want
    if (e,m)==(6,1):
        print('d=1e-6 centered, turn 6 then turn 7',
              *(str((float(lower[k]),float(upper[k]))) for k in keys[5:7]))
        print('d=1e-6 centered, mean enclosure before decimal rounding',float(l),float(u))
assert means=={k[:2] for k in cases}
targets=[Q(1,p) for p in (2,10,100,1000,10000,1000000)]
tested=set()
for row in data('coverage_turns'):
    e,m=map(int,row[:2]);target=1-Q(row[2])
    key=(e,m,target)
    assert key not in tested
    tested.add(key)
    first,last=map(int,row[3:])
    seq=series(e,m)
    assert 1<=first<=last<=64
    assert first==1 or lower[seq[first-2]]>target
    assert all(lower[k]<=target for k in seq[first-1:])
    assert upper[seq[last-1]]<=target and all(upper[k]>target for k in seq[:last-1])
assert tested=={(e,m,t) for e,m in means for t in targets}
print('PASS all',len(means),'mean bounds and',len(tested),'turn brackets')

# Direct clipped durations. Find each first trigger by increasing the index and
# evaluating the threshold, without sorting the time cutoffs.
def direct(meanKey,lowerSide):
    e,m=meanKey
    inv=m*10**(e-3)
    coeff=lambdaU if lowerSide else lambdaL
    clock=P[1] if lowerSide else P[0]
    offsets=Lcut if lowerSide else Ucut
    steps=[(coeff**i)/inv for i in range(64)]
    assert all(offsets[i]>offsets[i+1] for i in range(3))
    assert offsets[0]<clock+offsets[-1]
    hist={}
    for l,r,dmin,dmax,w in cells:
        z,angle=(dmax,r) if lowerSide else (dmin,l)
        cut=alpha/z if z>0 else None
        t=Q(64)
        if cut is not None:
            for i,M in enumerate(steps):
                if cut<=M:
                    height=z*M
                    assert alpha<=height<Q('1.752')
                    row=sum(h<=height for h in edges)-1
                    t=min(t,i+1-angle+offsets[row]/clock)
                    break
        y=(lowerDecimal if lowerSide else upperDecimal)(t,9)
        hist[y]=hist.get(y,0)+w
    assert sum(hist.values())==units
    mean=sum(t*w for t,w in hist.items())/units
    if not lowerSide:
        extra=sum(C*inv/lambdaL**(63+i) for i in range(2))/(1-lambdaL**(-2))
        assert extra<Q('1e-9')
        mean+=extra
    answer={'mean':mean}
    # Descend from the largest duration. First value for which the strict
    # tail is <= allowed mass but including this atom would exceed it.
    W=0
    for time in sorted(hist,reverse=True):
        for k in [2,10,100,1000,10000]:
            if W*k<=units<(W+hist[time])*k:
                assert time<64
                answer['coverage_0.'+str(10000-10000//k)]=time
        W+=hist[time]
    assert W==units and len(answer)==6
    return answer
dTable={}
for key in sorted(means):
    l=direct(key,True);u=direct(key,False)
    for stat in l:
        a,b=l[stat],u[stat]
        assert 0<a<=b<64
        dTable[key+(stat,)]=(lowerDecimal(a,7),upperDecimal(b,7),lowerDecimal(a*P[0],3),upperDecimal(b*P[1],3))
print('d=1e-6 centered direct mean',*(float(t) for t in dTable[6,1,'mean']))
print('d=1e-6 centered direct median',*(float(t) for t in dTable[6,1,'coverage_0.5000']))
for row in data('phase_duration'):
    key=int(row[0]),int(row[1]),row[2]
    assert dTable.pop(key)==tuple(map(Q,row[3:])),row
assert not dTable
print('PASS direct clipping and reverse quantiles for all 48 statistics')
