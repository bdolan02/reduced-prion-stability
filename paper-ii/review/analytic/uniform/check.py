"""Uniform seed bounds over all shifts |psi|<=32. Exact rational arithmetic.

Python 3 standard library. Execute python3 -I -B check.py in this directory.
The bounds in the first two lines of decision/uniform.out and the checked y>-17
in decision/uniform.cpp are hypotheses, not newly computed enclosures.
"""
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import re, sys


def require(flag, reason):
    if not flag:
        raise ArithmeticError(reason)


@lru_cache(None)
def exp_bounds(x):
    x=Q(x)
    require(abs(x)<24,'exp domain')
    if x<0:
        l,u=exp_bounds(-x)
        return 1/u,1/l
    t=s=Q(1)
    for j in range(1,65):
        t=t*x/j
        s+=t
    return s,s+t*x/65/(1-x/66)


def L(x):
    return exp_bounds(x)[0]


def U(x):
    return exp_bounds(x)[1]


def up(x,n=12):
    require(x>=0,'display')
    t=-(-x*10**n//1)
    return str(t//10**n)+'.'+str(t%10**n).zfill(n)


require(len(sys.argv)<=2,'usage check.py [transcript]')
root=Path(__file__).resolve().parents[3]
path=Path(sys.argv[1]) if len(sys.argv)>1 else root/'decision/uniform.out'
source=path.read_bytes()
print('Input SHA256',sha256(source).hexdigest())
lines=source.decode().splitlines()
pairs=[tuple(map(Q,p)) for line in lines[:2] for p in re.findall(
    r'\[(-?\d+\.\d+), (-?\d+\.\d+)\]',line)]
require(len(pairs)==6 and all(a<=b for a,b in pairs),'format')
require(lines[0].startswith('window true Y upper') and
        lines[1].startswith('inner Y upper'),'headings')
require(pairs[0][1]<Q('-12.75') and pairs[1][1]<Q('.014') and
        pairs[2][1]<Q('.008') and pairs[3][0]>Q('.030'),'outer rows')
require(pairs[4][1]<Q('-15.1') and -22<pairs[5][0]<=pairs[5][1]<-12,'inner rows')
h=64
N=16384
b=Q('.010')
require(512-32==480 and 640+32==672 and 1088-32==1056 and 1216+32==1248,
        'outer coverage')
require(704-32==672 and 1088+32==1120,'inner coverage')
chord=Q(h*h,8*640)
require(-Q('12.75')+b+chord==Q('-11.94'),'y cap')
require(256*U('-11.94')<Q('.0017'),'coarse D')
z=(h*(1-Q('.014'))-2*b)/640
require(L(z)>Q('1.1') and b*21==Q('.21'),'anchor Lipschitz')
vu=Q('1.0017')*(1+Q('.008')+Q('.42')/h)
vl=1+Q('.030')-Q('.42')/h
require(vu<Q('1.017') and vl==Q('1.0234375'),'speed witnesses')
require(2-(2-vu)*L(-Q(576,N))<Q('1.051'),'inner upper v')
require(2-(2-vl)*U(Q(576,N))>Q('.988'),'inner lower v')
require(Q('.988')/Q('1.0017')>Q('.986'),'inner velocity')
print('PASS sample geometry, mean error <.21, .988 < v < 1.051 on [640,1088]+psi')

# Inner proof needs only the shifted central window.
require(-Q('15.1')+b+chord==Q('-14.29'),'inner upper y')
require(256*U('-14.29')<Q('.00016'),'inner D')
require(-22-Q('.21')-Q('.051')*64>Q('-25.5') and
        -12+Q('.21')+Q('.051')*64<Q('-8.5'),'inner x')
require(U('-8.5')<Q('.00021'),'inner E')
require(Q('-25.5')+Q('8.49')*L(-Q(1,10))>-18,'inner lower y')
require(L(Q('-11.21')/640)>Q('.982') and U(Q('9.5')/640)<Q('1.018'),'inner W')
print('PASS inner coefficients .00016, .00021, .018')


def verify_box(name,m,p,D,E,werr,radii,limits):
    # Offsets from the shifted center are -m and p. The denominator a(t)
    # of the weighted identity is signed, its reciprocal magnitudes are A,B.
    D,E,werr=map(Q,(D,E,werr))
    X,B,Y,x0,b0=map(Q,radii)
    require(2*(1+werr)-Q('.978')<Q('1.10') and 2*(1-werr)>Q('1.062'),
            'acceleration coefficient')
    ap=1/(1-L(-Q(p,640)))
    AP=1/(1-U(-Q(p,640)))
    am=1/(U(Q(m,640))-1)
    AM=1/(L(Q(m,640))-1)
    kp,KP=Q(p,128)*ap-5,Q(p,128)*AP-5
    km,KM=5-Q(m,128)*AM,5-Q(m,128)*am
    require(kp>Q(1,4) and km>Q(1,4),'convex weights')
    moment=101 if m==192 else 174
    require(max(KP,KM)*128<moment,'first moment')
    def weight(rad):
        wlo=(km-Q(rad,128))/(KP+KM)
        whi=(KM+Q(rad,128))/(kp+km)
        require(0<wlo<=whi<1,'weight range')
        return max(1+2*(1-wlo)*AM,2*whi*AP-1)
    w0,w32=weight(0),weight(32)
    if m==192:
        require(p==192 and w0<Q('4.001') and w32<Q('4.954') and AP+AM<Q('6.717'),
                'inner center')
        # The exact identity kp+km=1.5 holds for the symmetric window.
        K=Q(3,2)
        s0,s32,tot=map(Q,('4.001','4.954','6.717'))
    else:
        require(m==384 and p==320 and w0<Q('2.22') and w32<Q('2.45') and
                AP+AM<Q('3.759') and kp+km>Q('2.704'),'outer center')
        K=Q('2.704')
        s0,s32,tot=map(Q,('2.22','2.45','3.759'))
    F=D*B/128+E*X/N+Q('1.062')*D*Y
    J=B/N+E*X/128
    M=B/128+F
    C=moment*F+Q(moment*m,256)*J+werr*(x0+moment*M+Y)
    right=[x0+m*M,b0+m*J,b+Q('.8')*(1+werr)*(M+Q('1.10')*(X+Y)/640),
           b*s0+C,2*(tot*b+C)/K]
    require(all(r<a for r,a in zip(right,(X,B,Y,x0,b0))),('supersolution',name))
    if name=='Proposed':
        quick=[x0+32*M,b0+32*J,Y]
        require(all(z<Q(a) for z,a in zip(quick,limits)), 'direct transfer')
        print('Direct proposed transfer x,H,y <=',*[up(z) for z in quick])
    final=[b*s32+C+32*F+4*J,right[4]+32*J,right[2]]
    require(all(r<Q(a) for r,a in zip(final,limits)),('fixed-time transfer',name))
    print(name,'C <=',up(C))
    print('  sup x,H,y and shifted x,H <=',*[up(x) for x in right])
    print('  unshifted x,H,y <=',*[up(x) for x in final])
    return final


verify_box('Proposed',192,192,'.00025','.0007','.025',
           ('.24','.12','.012','.046','.107'),('.078','.109','.015'))
verify_box('Inner',192,192,'.00016','.00021','.018',
           ('.2','.098','.011','.044','.095'),('.053','.094','.011'))

# Optional full window proof.
require(2-(2-vl)*U(Q(704,N))>Q('.98'),'outer lower v to late witness')
require(Q('.98')/Q('1.0017')>Q('.978'),'outer lower velocity')
require(-12+Q('.21')+Q('.022')*256<-6,'early x')
require(Q('1.017')*(1+U(-6))<2,'earlier v boundary')
require(2-(2-vu)*L(-Q(704,N))<Q('1.058'),'outer upper v')
require(-12+Q('.21')+Q('.058')*192<0,'late x')
require(Q('.98')*2<2,'later v boundary')
require(U(Q('-9.1')/640)<Q('.986'),'true x lower')
require(Q('-26.1')-Q('.21')-64*Q('.058')>Q('-30.1'),'global lower x')
require(Q('-30.1')+Q('13.09')*L(-Q(1,10))>Q('-18.3'),'global lower y')
require(256*U('-15.1')<Q('.00008'),'true D at 672')
require(2-(2-Q('1.008')*Q('1.00008'))*L(-Q(576,N))<Q('1.043'),'true upper speed')
a=Q('.043')
ex,EX=exp_bounds(Q(1,10))
require(31<h*EX/(EX-1)-640<h*ex/(ex-1)-640<33,'half panel mean')
A=-12+a*64+Q(640*33,64)*(U(a/10)-1)
require(A+Q('.21')+Q('.058')*33<Q('-5.70'),'global upper x')
require(U('-5.70')<Q('.0034'),'global E')
require(L(Q('-18.16')/640)>Q('.97') and U(Q('12.6')/640)<Q('1.03'),'global W')
cap=Q('-12.74')+Q('.8')*Q('1.03')*Q('.088')
require(256*U(cap)<Q('.0009'),'global D')
print('PASS full coefficients .0009, .0034, .03')
result=verify_box('Full',384,320,'.0009','.0034','.03',
           ('.15','.037','.0106','.029','.033'),('.032','.033','.0105'))
require(all(x<b*Q(c) for x,c in zip(result,('3.11','3.26','1.05'))),'full factors')
print('PASS all shifts, including both endpoints')
