"""Independent rational tests of the proportional width in analysis/LINEAR.md."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError('run with assertions enabled')
lib=run_path(str(Path(__file__).resolve().with_name('shift_exact.py')))
Poly,expbounds=lib['Poly'],lib['expbounds']


def identities():
    u,v,Y,C,lam,M,t,T = map(Poly,'u v Y C lam M t T'.split())
    eta = (5+3*lam)*F(1,8)
    uncollected = u*(Y+lam*C)-eta*C*M*(u-v)
    proposed = u*Y+eta*M*C*v+(lam-eta*M)*C*u
    assert not (proposed-uncollected)
    # Credit t^2 T in L when v < u < 0. The residual is a square.
    assert not ((F(1,4)-t+t*t)*T-(t-F(1,2))*(t-F(1,2))*T)
    assert not (u*u+F(1,4)*C*C-C*u-(u-F(1,2)*C)*(u-F(1,2)*C))


def constants():
    a=F(1,14)
    m=1-a
    h=F('.0051')
    c=F(1,200)
    assert c/4==F('.00125') and 4*c==F('.02')
    assert expbounds(c*F('.75'))[1]<min(h/c,F('1.01'),1/F('.99'))
    assert F('.75')*h<F('.005')
    assert h*h*(F('1.03')+a)/4<F('.00001')
    assert F('1.03')/4<F('.26')
    # Both eta*M and eta*M-lambda are bilinear on the closed unit-by-M box.
    corners=[(F(5+3*l,8)*M,l) for l,M in product((0,1),(F('.99'),F('1.01')))]
    floor=min(v for v,l in corners)
    lo=min(v-l for v,l in corners)
    hi=max(v-l for v,l in corners)
    assert (floor,lo,hi)==(F('.61875'),F('-.01'),F('.63125'))
    opp=(m*(1+2*lo)/2,m*(floor+lo)/2)
    same=(m*(1-hi)/2,m*(floor-F('.26')*hi)/2)
    print('scalar floors for opposite logarithms',*opp)
    print('scalar floors for like logarithms',*same)
    assert opp[0]>F('.45') and opp[1]>F('.28')
    assert same[0]>F('.17') and same[1]>F('.21')
    assert F('.45')-F('.25')-F('.075')-F('.001')>=F('.12')
    assert F('.17')-F('.075')-F('.001')==F('.094')
    assert 1-a/2-F('.04')-F('.001')>F('.92')
    before=[(F('.92'),F('.12'),F('.28')),(F('.92'),F('.094'),F('.21'))]
    final=(F('.80'),F('.05'),F('.02'))
    for case,(Y0,T0) in enumerate(((2,10),(1,2))):
        small=(F(0),5*h*Y0+28*h*h*F('1.2'),5*h*T0+56*h*h)
        neg=(F(0),F('1.1')*h*3,F('1.1')*h*F('2.1')*3)
        large=(F('.12'),F(0),F('.001'))
        rem=[min(b-s,b-n,b-l) for b,s,n,l in zip(before[case],small,neg,large)]
        print('uniform G^2, U, V1 residual floors, sign branch',case,*rem)
        assert all(x>=z for x,z in zip(rem,final))


identities()
constants()
