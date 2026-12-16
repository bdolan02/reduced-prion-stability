"""Cross-checks for the fixed-schedule phase measure and the all-d mean.

Uses only rational arithmetic and the stated interval transcript. Run from here
with python3 -I -B bounds.py. No integration of the ODE or imports of study code.
"""
import re
from fractions import Fraction as Q
from pathlib import Path

if not __debug__:
    raise RuntimeError('Run with assertions enabled')
phase=Path(__file__).resolve().parents[3]
src=(phase/'decision/fractions.out').read_text().splitlines()
def pair(s):
    return [(Q(a),Q(b)) for a,b in re.findall(r'\[(-?[0-9.]+), (-?[0-9.]+)\]',s)]
def show(a,b,p=12):
    n=10**p
    def fmt(t):
        s=abs(t)
        return ('-' if t<0 else '')+str(s//n)+'.'+str(s%n).zfill(p)
    return '['+fmt(a*n//1)+', '+fmt(-(-b*n//1))+']'
def hullabs(rows):
    a,b=min(x for x,y in rows),max(y for x,y in rows)
    assert a>0 or b<0
    return min(abs(a),abs(b)),max(abs(a),abs(b))

N=512
w=Q(1,N)
arc=[pair(s) for s in src if s.startswith('arc ')]
assert len(arc)==N and all(len(x)==2 for x in arc)
assert [int(s.split()[1]) for s in src if s.startswith('arc ')]==list(range(N))
val=[x[0] for x in arc]
grad=[x[1] for x in arc]
assert all(a<=b for a,b in val+grad)
L,H=Q('1.70396'),Q('1.70397')
p,P=Q('1587.24475'),Q('1587.24476')
x,y=pair(next(s for s in src if s.startswith('Lambda ')))[0]
assert L<x<y<H
x,y=pair(next(s for s in (phase/'results/seed.out').read_text().splitlines() if s.startswith('period ')))[0]
assert p<x<y<P
tl,tu=Q('.590'),Q('.602')
roots=[pair(s)[0] for s in src if s.startswith('root panel ')]
assert len(roots)==2
# Use the phase theorem displacement in ORIGINAL time.
edges=[((a-Q(k,10**6))/P,(b+Q(k,10**6))/p) for (a,b),k in zip(roots,(3015,178))]
for (a,b),j in zip(edges,(210,480)):
    assert j*w<a<b<(j+1)*w
    print('Signed edge inside',j,show(a,b))

def inside(k,r,j,l):
    a,b=edges[k]
    assert j*w<a-r<b+r<(l+1)*w
def slope(j,l,c,d):
    a,b=hullabs(grad[j:l+1])
    assert Q(c)<a<=b<Q(d)
def exactTail():
    B=Q('.2')
    R=Q('.00126')
    a,b=edges[0]
    c,d=edges[1]
    assert Q('1.41')*H*B/383<R
    assert (b+R)*P<1065 and 1335<(c-R)*p<(d+R)*P<1495
    inside(0,R,209,211)
    inside(1,R,479,480)
    slope(209,211,'293.81','313.55')
    slope(479,480,'2486','2572')
    lower=2*tl*Q('1.02')*(L/Q('313.55')+Q(1,2572))
    upper=2*tu*H*(Q('1.41')/Q('293.81')+Q('1.02')/2486)
    assert tu*Q('1.41')*H*B/Q('293.81')<R
    assert tu*Q('1.02')*H*B/2486<R
    assert Q('.007')<lower<upper<Q('.0107')
    print('Loose slopes, mass / x',show(lower,upper))
    assert tu*Q('1.41')*H*B/Q('293.81')<Q('.001')
    assert tu*Q('1.02')*H*B/2486<Q('.000085')
    inside(0,Q('.001'),209,210)
    inside(1,Q('.000085'),480,480)
    slope(209,210,'294.529','313.55')
    slope(210,210,'294.529','312.821')
    slope(480,480,'2486.961','2571.675')
    lo=(tl*Q('1.02')*L/Q('312.821'),tl*Q('1.02')/Q('2571.675'))
    hi=(tu*Q('1.41')*H/Q('294.529'),tu*Q('1.02')*H/Q('2486.961'))
    inside(0,lo[0]*B,210,210)
    inside(1,lo[1]*B,480,480)
    for a,b in zip(lo,hi):
        assert 0<a<b and b*B<R
        print('Refined edge half-width factors',show(a,b))
    C,D=2*sum(lo),2*sum(hi)
    assert Q('.007024')<C<D<Q('.010663')
    print('Refined mass / x',show(C,D))
    l,u=Q('.007024')/Q('.010663')/H,Q('.010663')/Q('.007024')/L
    assert Q('.3865')<l<u<Q('.891')
    print('Successive-turn ratio',show(l,u))
exactTail()


# Independent universal bound on E(T/P) - log_Lambda(m/(1000d)).
# The fractional residue enters through the scalar amplitude Lambda^r.
# Build monotone envelopes of the normalized response between the 512 nodes.
def prefixes(column):
    out=[Q(0)]
    for g in grad:
        out.append(out[-1]+g[column]*w)
    return out
A,B=prefixes(0),prefixes(1)
def antiderivative_range(i,primitive,column,domain):
    g=grad[i][column]
    z=[primitive[i]+g*(t-i*w) for t in domain]
    return min(z),max(z)
idx=[210,480]
anchors=[]
for j,domain in zip(idx,edges):
    anchors.append((j,antiderivative_range(j,A,0,domain),antiderivative_range(j,B,1,domain)))
def envelope(src,op):
    z=[]
    for x in src:
        z.append(op(z[-1],x) if z else x)
    return z
# U-A is increasing, U-B decreasing. The seam has two distinct marks.
nodes=[val[0]]+[(max(c,e),min(d,f)) for (c,d),(e,f) in zip(val,val[1:])]+[val[-1]]
assert all(a<=b for a,b in nodes)
la=envelope([c-a for (c,d),a in zip(nodes,A)],max)
ua=envelope([d-a for (c,d),a in zip(nodes,A)][::-1],min)[::-1]
lb=envelope([c-b for (c,d),b in zip(nodes,B)][::-1],max)[::-1]
ub=envelope([d-b for (c,d),b in zip(nodes,B)],min)
def amplitude(i,domain):
    e,f=antiderivative_range(i,A,0,domain)
    g,h=antiderivative_range(i,B,1,domain)
    lo=max(val[i][0],e+la[i],g+lb[i+1])
    hi=min(val[i][1],h+ub[i],f+ua[i+1])
    for j,a,b in anchors:
        if i>j:
            lo=max(lo,e-a[1])
            hi=min(hi,h-b[0])
        elif i<j:
            lo=max(lo,g-b[1])
            hi=min(hi,f-a[0])
    assert lo<=hi
    a,b=hullabs([(lo,hi)])
    return a/tu,min(Q(192),b/tl)
split=4
panels=[amplitude(i,(i*w+w*u/split,i*w+w*(u+1)/split))
        for i in range(N) if i not in idx for u in range(split)]
assert len(panels)==510*split and all(0<a<=b<=192 for a,b in panels)
print('Amplitude range off two root panels',show(min(a for a,b in panels),max(b for a,b in panels)))
def lnsmall(z):
    assert 1<=z<=2
    v=(z-1)/(z+1)
    u=v
    val=Q(0)
    for k in range(14):
        val+=2*u/(2*k+1)
        u*=v*v
    return val,val+2*u/(29*(1-v*v))
def ln(z):
    assert z>0
    n=0
    while z<1:
        z*=2
        n-=1
    while z>2:
        z/=2
        n+=1
    a,b=lnsmall(z)
    c,d=lnsmall(Q(2))
    return a+min(n*c,n*d),b+max(n*c,n*d)
lg,LG=ln(L)[0],ln(H)[1]
def divlow(z):return min(z/lg,z/LG)
def divhigh(z):return max(z/lg,z/LG)

# Direct integral of -log|f-e| controls each singular panel of length w.
# For any e on the panel the log integral is worst at the midpoint.
def singular(i):
    a,b=hullabs([grad[i]])
    low=Q(1065)/P+divlow(ln(Q('1.02')*tl/(w*b))[0])
    high=Q(2850)/p+divhigh(ln(Q('1.02')*H*2*tu/(w*a))[1]+1)
    return low,high
sing=[singular(j) for j in idx]
sl,su=sum(a for a,b in sing),sum(b for a,b in sing)
print('Two singular contribution bounds on the average correction',show(w*sl,w*su))

# For each amplitude interval [1+k/G,1+(k+1)/G] count guaranteed
# and possible upward jumps over the integer powers and the four rows.
assert lg>0 and LG>lg and Q('1.41')<L*Q('1.02')<H*Q('1.02')<Q('1.752')
G=1024
M=-(-(H-1)*G//1)
rows=[Q('1.02'),Q('1.13'),Q('1.31'),Q('1.41')]
def levels(lower):
    t=[1335,1215,1165,1065] if lower else [2850,2790,2725,1495]
    den=P if lower else p
    jumps=[1+Q(t[3]-t[0])/den]+[Q(t[i-1]-t[i])/den for i in range(1,4)]
    assert min(jumps)>0 and sum(jumps)==1
    shift=[[0]*(M+1) for _ in rows]
    start=-10
    end=3
    assert 192*L**(start-1)<rows[0]
    assert min(a for a,b in panels)*L**(end+1)>rows[-1]*(1+Q(M,G))
    for j in range(start,end+1):
        power=max(L**j,H**j) if lower else min(L**j,H**j)
        for a,b in panels:
            r=(b if lower else a)*power
            for k,z in enumerate(rows):
                # First grid endpoint strictly larger than the threshold
                i=max(0,1+(r/z-1)*G//1)
                if i<=M:shift[k][i]+=1
    now=len(panels)*(start+t[3]/den)
    curve=[]
    for i in range(M+1):
        now+=sum(c*row[i] for c,row in zip(jumps,shift))
        curve.append(now/split)
    return curve
lo,hi=levels(True),levels(False)
res=[ln(1+Q(k,G)) for k in range(M+1)]
# Integrate (1-f) exactly. There are 510 ordinary panels and two singular.
lower=min(Q(1,2)+w*(lo[k]-510*res[k+1][1]/lg+sl) for k in range(M))
upper=max(Q(1,2)+w*(hi[k+1]-510*res[k][0]/LG+su) for k in range(M))
assert Q('-6.3841')<lower<upper<Q('-5.4045')
assert 0<upper-lower<Q('.98')
print('All-d bound on mean minus log_Lambda(m/(1000d))',show(lower,upper))
print('Total width',show(upper-lower,upper-lower))
