# From the paper-ii directory run python3 -I -B review/max/examples/check.py
from fractions import Fraction as F
from pathlib import Path
import re,csv,collections
Q=F
def vec(line):return tuple(map(F,line.split()))
def iv(line):return [tuple(map(F,x)) for x in re.findall(r'\[([-.\d]+), ([-.\d]+)\]',line)]
def unique(lines,key):
    l,=[row for row in lines if row.startswith(key)]
    return l
def contains(a,b):return a[0]<=b[0]<=b[1]<=a[1]
def bound(p,q):return p[0]*q[0],p[1]*q[1]
def scale(a,k):return tuple(x*k for x in a)
def sub(a,b):return a[0]-b[1],a[1]-b[0]
def shift(a,k):return (a[0]+k,a[1]+k)
def width(a):return a[1]-a[0]
def show(a):return tuple(float(v) for v in a)
def read(f):return Path(f).read_text().splitlines()
a=read('results/phase.out')
b=read('results/bends.out')
c=read('results/quiet.out')
P=iv(read('results/seed.out')[2])[0]
lam=iv(unique(a,'Lambda '))[0]
q=tuple(-t for t in reversed(iv(unique(a,'normal '))[2]))
curv=iv(unique(b,'PASS graph curvature'))[0]
shear=F('.403')
B=F('1.70')
s=F('.054')
assert F('.003956')*B+F('.04671')<s
coef=(F('1.452')*B**2+2*F('3.552')*B+F('4.501'))/(2*(lam[0]-s*s))
assert coef<7
print('graph remainder coefficient below',float(coef)+1e-10)
theta=[iv(x)[0] for x in a if x.startswith('root panel ')]
v128=[iv(x)[3] for x in a if x.startswith('root panel ')]
assert len(theta)==2
reduced={}
cut=vec('1.02 1.13 1.31 1.41 1.752')
L=(1335,1215,1165,1065)
U=(2850,2790,2725,1495)
def index(z):
    i=0
    while z[1]<cut[0]:
        z=bound(z,lam)
        i+=1
    assert i<110 and cut[0]<=z[0]<=z[1]<cut[-1]
    rows=[n for n in range(4) if cut[n]<=z[0] and z[1]<cut[n+1]]
    assert len(rows)==1,(i,show(z))
    return i,rows[0],z
def clock(i,r,T):
    start=sub(scale(P,i+1),T)
    return (start[0]+L[r],start[1]+U[r])
patch=[iv(x) for x in b if x.startswith('Y ')][:2]
for k in range(2):
    y,b2,_=patch[k]
    assert b2[1]<0 and v128[k][1]*F('1e-6')<F('.000066')
    beta=(-b2[1],-b2[0])
    for n in range(6,10):
        eps=scale(v128[k],F(1,10**n))
        gap=scale(bound(beta,bound(eps,eps)),F(1,2))
        assert gap[1]/F('.590')<F('1e-9')
        assert max(abs(y[0]),abs(y[1]))+shear*F('1e-9')<F('1e-5')
        qeff=(q[0]-curv[1]*F('1e-5'),q[1]+curv[1]*F('1e-5'))
        d=(gap[0]/(1-shear*qeff[0]),gap[1]/(1-shear*qeff[1]))
        for m in [1,2]:
            i,r,z=index(scale(d,F(1000,m)))
            t=clock(i,r,theta[k])
            reduced[k,n,m]=(i,r,d,z,t)
            print('root',k+1,'n',n,'m',m,'i',i,'row',r+1,'z',show(z),'clock',show(t))
print('PASS alternate curvature estimate for 16 root choices and both signs')

# Check all rows, using exact fractions. Each D0 is reported outward.
data=Path('tables/decision_examples.csv')
from hashlib import sha256
assert sha256(data.read_bytes()).hexdigest()=='095d184bf1616fe6a0cba41ea1b42ded55897f31dbc3697bf0dae8407d9c70ae'
starts=['root1','root2']+[f'{k}/128' for k in range(128)]
expected={(t,n,j,m) for t in starts for n in range(6,10) for j in [-1,1] for m in [1,2]}
rows=collections.Counter()
labels=collections.Counter()
pairs={}
seen=set()
def pair(name):return F(row[name+'_lo']),F(row[name+'_hi'])
def overlap(a,b):return max(a[0],b[0])<=min(a[1],b[1])
for row in csv.DictReader(data.open()):
    t=row['start']
    n,j,m,i=[int(row[x]) for x in ('exponent','sign','m','index')]
    key=(t,n,j,m)
    assert key in expected and key not in seen
    seen.add(key)
    assert int(row['row_lo'])==int(row['row_hi'])
    r=int(row['row_lo'])-1
    assert 0<=r<4
    T,d,z,win=map(pair,('phase','D0','z','time'))
    assert 0<d[0]<=d[1]<F(192,10**n)
    assert 0<=width(T)<=F('1e-12') and 0<=width(win)<P[0]
    assert cut[r]<=z[0]<=z[1]<cut[r+1]
    gi,gr,gz=index(scale(d,F(1000,m)))
    assert (gi,gr)==(i,r) and overlap(gz,z)
    if t.startswith('root'):
        k=int(t[-1])-1
        bT=theta[k]
        ni,nr,nd,nz,nw=reduced[k,n,m]
        assert (i,r)==(ni,nr) and contains(nd,d) and contains(nz,z) and contains(win,nw)
        lab='A'
    else:
        k=int(t.split('/')[0])
        bT=scale(P,F(k,128))
        # The closest sampling grid points stay outside the larger finite
        # displacement enclosures, even at the largest studied gap.
        left=shift(theta[0],-F('.003015'))
        left_hi=shift(theta[0],F('.003015'))
        right=shift(theta[1],-F('.00017762'))
        right_hi=shift(theta[1],F('.00017762'))
        if bT[1]<left[0] or bT[0]>right_hi[1]:
            lab='e' if j==1 else 'A'
        else:
            assert bT[0]>left_hi[1] and bT[1]<right[0]
            lab='e' if j==-1 else 'A'
    assert row['label']==lab
    assert contains(T,bT) and contains(win,clock(i,r,bT))
    assert width(win)<=U[r]-L[r]+F('2e-6')
    assert pairs.setdefault((t,n,j),d)==d
    labels[lab]+=1
    rows[r+1]+=1
assert seen==expected and len(seen)==2080
print('PASS entire CSV count',len(seen),'rows',dict(rows),'labels',dict(labels))
assert len([x for x in c if x.startswith('PASS all-time')])==8
for n in range(6,10):
    for k in [1,2]:
        t=unique(c,'PASS all-time root %d n %d '%(k,n))
        z=iv(c[c.index(t)-1])[-1]
        assert 1<=z[0]<=z[1]<F('1.001')
print('PASS all eight recorded root-specific ratio bounds below 1.001')
# Enclosure interfaces for the initial hit and for the return used by the Hessian.
u,v=F('.0045'),F('.00051')
t=(F('1.23602242')*u+F('.51473436')*v+F('.0644')*u*u+F('.05091')*u*v+F('.05311')*v*v+F('.00003'))*128
assert 1576<P[0]-t<P[1]+t<1596
print('growth predictor interval with bracket',float(P[0]-t),float(P[1]+t))
assert max(theta[0][1],theta[1][1],P[1]*F(127,128))+F('.00030')*128<P[0]
H,Y,V,D=iv(unique(a,'Return offsets'))
assert H[1]<F('.000341') and V[1]<F('.000499') and Y[1]<F('.0008')
assert max(-D[0],D[1])<F('.000103')
assert F('.000499')+F('1e-9')<F('.0005')
assert F('.000499')*B<F('.0045')
deriv=read('decision/growth.out')
for line,limit in zip([x for x in deriv if x.startswith('second ')],vec('1.452 3.552 4.501')):
    left,right=iv(line)[-1]
    assert max(abs(left),abs(right))<limit
for n in [1,2]:
    for j in [+1,-1]:
        line,=[row for row in csv.DictReader(data.open()) if row['start']=='0/128' and row['exponent']=='6' and int(row['m'])==n and int(row['sign'])==j]
        assert F(line['time_lo'])<(9216 if n==1 else 10880)<=F(line['time_hi'])
print('PASS descending return interface, mark zero projection, mark-specific thresholds')
