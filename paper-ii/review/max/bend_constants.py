"""Exact audit of decimal interval links and slope margins.

Run from this folder with python3 -I -B bend_constants.py.
No C++ solver or third party code is run.
"""
from pathlib import Path
from fractions import Fraction as F
from math import factorial
import re, csv

if not __debug__:raise SystemExit('Need assertions')
here=Path(__file__).resolve().parent
phase=here.parents[1]
import sys
public=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else here.parents[2]
def read(name):
    return (phase/'results'/(name+'.out')).read_text()
seed=read('seed')
phaseout=read('phase')
# The two narrower patches are used in Paper II. Later patches are wider.
bends=read('bends').split('PASS both finite tangencies')[0]
code=(phase/'bends.cpp').read_text()
shared=(phase/'claims.hpp').read_text()
s=(public/'periodic-fold/seeds/return.txt').read_text().split()
assert len(s)==4 and F(s[3])==10
l=F(s[2])
radius=F('1e-46')
U=F('1e-9')
T=F('1e-6')
m=F(1,128)
def line(text,prefix):
    a=[row for row in text.splitlines() if row.startswith(prefix)]
    assert len(a)==1,(prefix,a)
    return a[0]
def intervals(text):
    pairs=re.findall(r'\[(-?[0-9]+\.[0-9]+), (-?[0-9]+\.[0-9]+)\]',text)
    out=[tuple(map(F,ab)) for ab in pairs]
    assert out and all(a<=b for a,b in out)
    return out
def mag(v):return max(map(abs,v))
def signed(v,sign):return min(sign*x for x in v)>0
def margins():
    # SSP point seed and phase origin, using the printed interval.
    assert 'radius 10^-46' in seed
    period,=intervals(line(seed,"period "))
    assert period[0]<128*(l-radius)<128*(l+radius)<period[1]
    assert abs(F(s[0])+F('4.304472026'))+radius<U
    assert abs(F(s[1])+F('8.944704379')-F('.403')*(F(s[0])+F('4.304472026')))+2*radius<U
    assert line(bends,'normal ')==line(phaseout,'normal ')
    assert line(bends,'Lambda ')==line(phaseout,'Lambda ')
    nm=intervals(line(bends,'normal '))
    q=-nm[2][1],-nm[2][0]
    tau=nm[3]
    assert q[0]>F('.998') and q[1]<1 and mag(tau)<F('.928')
    # All launches and terminal projections use the graph on the initial box.
    H,Y,v,dt=intervals(line(phaseout,'Return offsets'))
    assert mag(H)+U<F('.001') and mag(v)+U<F('.0005')
    assert mag(Y)<F('.0008')<(F('.0005')-U)*(1+F('.403')*F('1.646'))
    assert mag(dt)<F('.0003')
    assert 8900*T/128<F('.000070')
    # Graph input point bounds and first-return bracket link.
    r=F('.00001')
    u0=U+q[1]*r+r*r/2
    v0=U+(1-F('.403')*q[0])*r+F('.403')*r*r/2
    assert u0<F('.000011') and v0<F('.000007')
    u,v=F('.000011'),F('.000007')
    dl=(abs(l-F('12.4003496502'))+radius+F('1.23602242')*u+F('.51473436')*v+
        F('.0644')*u*u+F('.05091')*u*v+F('.05311')*v*v)
    assert dl<F('.000018')
    assert dl+F('.000004')+mag(tau)*r<F('.0002')
    assert F('.0001')+F('.00002')<F('.0003')
    co,=intervals(line(bends,"section h''"))
    first,speed=intervals(line(bends,"first curvature"))
    final,=intervals(line(bends,'PASS graph curvature'))
    assert first[0]<=final[0]<=co[0]<=co[1]<=final[1]<=first[1]
    assert mag(first)<1 and mag(speed)<F('.060')
    # Guarded remainder constants in the shared headers.
    assert 2*F(1,2)**61/factorial(61)<F(1,2**256)
    assert 2*F(1,2)**22/factorial(22)<F(1,2**80)
    assert F(1,16)**21*F(16,15)<F(1,2**80)
    print("PASS seed radius and repeated printed normal, projected graph domain, signed slab links, Taylor constants")
    return period

def decimal(z,n):
    a=z*10**n
    assert a.denominator==1
    return ('-' if a<0 else '')+str(abs(a.numerator)//10**n)+'.'+str(abs(a.numerator)%10**n).zfill(n)
def display(v,n):return '['+', '.join(decimal(a,n) for a in v)+']'
def width(interval):return tuple(sorted(abs(x)*2 for x in interval))

def threshold(i,panel,side,period):
    root=line(phaseout,'root panel '+str(panel)+' ')
    R,Frac,derivative,V,*state=intervals(root)
    assert len(state)==3
    locations=re.findall(r'I a=dec\(k==1\?"([0-9.]+)":"([0-9.]+)"\)',shared)
    assert len(locations)==1 and 'return a+I(0,tiny(33).u);' in shared
    parts=re.findall(r'bend\(rootTime\(([12])\)/128,dec\("([0-9.]+)"\),([12])\)',code)
    assert len(parts)==4
    k,rad,which=parts[i-1]
    assert int(k)==int(which)==i
    center=F(locations[0][i-1])
    cap=F(rad)
    assert R==(center,center+F('1e-33'))
    assert period[1]*panel/512 < center-cap < R[1]+cap < period[0]*(panel+1)/512
    assert signed(derivative,side)
    assert R[0]/period[1]<=Frac[1] and Frac[0]<=R[1]/period[0]
    ln=line(bends,'Root '+str(i)+' ')
    alpha,beta,coef,dY=intervals(ln)
    assert alpha[0]<=0<=alpha[1] and beta[1]<0 and signed(coef,side)
    # Compute the signed coefficient from independently printed V/128, b and alpha'.
    coeffs=[-64*v*b/p for v in V for b in beta for p in derivative]
    assert max(coeffs)>=coef[0] and min(coeffs)<=coef[1]
    a=bends.split(ln)[1].strip().splitlines()
    duration,=intervals(a[0])
    dx,delta=intervals(a[1])
    offset,b2,angular=intervals(a[2])
    speed,ratio=intervals(a[3])
    assert duration[0]>0 and mag(delta)<F('.00002')
    assert mag(offset)<F('1e-5') and signed(angular,side)
    assert b2[0]<=beta[0]<=beta[1]<=b2[1]<0
    assert signed(speed,side) and signed(ratio,side)
    for vals in (speed,ratio):
        assert vals[0]<coef[0]<coef[1]<vals[1]
    assert mag(ratio)*T<cap
    assert mag(V)*T<F('.000066')
    print("PASS root",i,"literal bracket, panel containment, coefficient, derivatives, positive margins")
    print("  signed threshold ratio",display(ratio,10),"shift room",decimal(cap-mag(ratio)*T,16))
    print("  width divided by d",display(width(ratio),10))
    print("  width derivative",display(width(speed),10))
    print("  width at d=10^-6",display([x*T for x in width(ratio)],16))
    print("  width derivative at d=0",display(width(coef),12))
    return R,ratio,speed

if __name__=='__main__':
    period=margins()
    left,lr,ls=threshold(1,210,-1,period)
    right,rr,rs=threshold(2,480,1,period)
    assert left[1]+mag(lr)*T < right[0]-mag(rr)*T
    assert (205+512-481,480-216,216-205,481-480)==(236,264,11,1)
    assert 'PASS signs +236 -264 derivative -11 +1' in phaseout
    print("PASS disjoint windows and all 512 principal sign/monotonicity panel counts")


def edges(roots,ratios,speeds,period):
    # Compare each pair of rounded edge brackets with the uniform result.
    # The initial ratio tests use only printed brackets and derivative intervals.
    table=read('edges')
    # These proposed centers serve only to reconstruct the exact
    # rational endpoints used for display, never to supply a sign.
    with (phase/'inputs/edges.csv').open() as f:
        rows=list(csv.reader(f))[1:]
    centers={(int(z[0]),int(z[1])):(F(z[2]),F(z[3])) for z in rows}
    true_total=[F(0),F(0)]
    total=[F(0),F(0)]
    for i,sgn in ((1,-1),(2,1)):
        root=roots[i-1]
        rr=ratios[i-1]
        ss=speeds[i-1]
        prev=None
        for n in range(6,10):
            d=F(1,10**n)
            vals=[]; unrounded=[]
            for sign in (+1,-1):
                entry=line(table,'band '+str(i)+' n '+str(n)+' sign '+('+' if sign==1 else '-')+' ')
                shifted,m1,m2=intervals(entry)
                assert m1[0]>0 and m2[0]>0
                cs=[(s-r)/(sign*d) for s in shifted for r in root]
                assert rr[0]<min(cs)<max(cs)<rr[1]
                assert shifted[1]-shifted[0]<=F('.00016')*d+F('2e-15')
                vals.append(shifted)
                center=centers[i,n][(1-sign)//2]
                radius=F('.00008')*d
                proposed=(center-radius,center+radius)
                assert shifted[0]<=proposed[0]<proposed[1]<=shifted[1]
                unrounded.append(proposed)
            wid=sorted(sgn*(p-n) for p in vals[0] for n in vals[1])
            if n==6:
                true_w=sorted(sgn*(p-n) for p in unrounded[0] for n in unrounded[1])
                true_total[0]+=true_w[0]
                true_total[1]+=true_w[-1]
                total[0]+=wid[0]
                total[1]+=wid[-1]
                print("  root",i,"at d=10^-6 by observed edge brackets",display((wid[0],wid[-1]),15))
            if prev is not None:
                slopes=[(a-b)/(9*d) for a in prev for b in wid]
                L,U=width(ss)
                assert L<min(slopes)<max(slopes)<U
            prev=wid
    w,fraction=intervals(line(table,'d=1e-6 both bands'))
    # The final source uses exact PM endpoints. The individual displayed
    # endpoints used here are themselves rounded to 15 decimals.
    assert total[0]<=w[0]<=w[1]<=total[1]
    assert w[0]<=true_total[0]<true_total[1]<=w[1]
    assert true_total[0]-w[0]<F('1e-15') and w[1]-true_total[1]<F('1e-15')
    # The independently printed phase fraction is rounded out to 11 places.
    assert 0<=true_total[0]/period[1]/T-fraction[0]<F('1e-11')
    assert 0<=fraction[1]-true_total[1]/period[0]/T<F('1e-11')
    print("  exact sum interval from decimal proposals and radii",display(true_total,16))
    print("PASS displayed edge brackets consistent at four widths, 32 positive oriented margins, combined width and phase fraction")
if __name__=='__main__':
    edges([left,right],[lr,rr],[ls,rs],period)
