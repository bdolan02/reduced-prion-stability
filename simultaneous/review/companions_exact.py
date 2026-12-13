"""Rational identities and coefficient checks for INTEGRATED, QUADRATIC and SIGN."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError('enable assertions')
lib = run_path(str(Path(__file__).resolve().with_name('shift_exact.py')))
Poly, expbounds = lib['Poly'],lib['expbounds']


def sign():
    lam,b,c,u,v,d,D,x,y,Q,I,sig=map(Poly,'lam b c u v d D x y Q I sig'.split())
    a,w,q=lam*b,u-v,c*Q
    C,G,K=D-1,y-1+lam*(D-1),F(1,2)*lam*D
    B=G+K*u
    R=1-a*(1+F(1,2)*u)
    r=D-x-b*B
    F0=D*(G-F(1,2)*a*B+R*d*q)
    du=x-D
    dr=D*d*q-(D*(1+lam-lam*x)-y*x)-(y+K)*du-D*b*q*lam*d*(1+F(1,2)*u)
    direct=-r*dr-F0*du-D*b*(q*d*(R*B+I)+lam*K*C*Q)
    T=u*(y-1)+lam*C*v
    proposal=D*(F(1,2)*lam*r*r+b*(G*G+K*T-F(1,2)*a*B*B-lam*K*C*(Q-w)-d*q*I))
    assert not (proposal-direct)
    Le=F(3,2)*lam*D-lam-1+a*(1+F(1,2)*u)*y+R*((d+D)*q-D*c*(1+b*q))
    de,De,qe=d*(1+sig),D+d*sig,q-c*(1+b*q)*sig
    Ge=G+lam*d*sig
    Be=Ge+F(1,2)*lam*De*u
    Fe=De*(Ge-F(1,2)*a*Be+R*de*qe)
    Re=R-F(1,2)*a*sig
    Bi=B+(y+K)*sig
    assert not (Fe.first('sig')-d*(Re*Bi).first('sig')-d*Le)
    print('SIGN identities for (2), (3), expanded monomials',len(proposal),len(Le))


def integrated():
    lam,b,sigma,s,w,d,D,D0,y,H,I,p,rho,j,k,eps=map(Poly,
        'lam b sigma s w d D D0 y H I p rho j k eps'.split())
    r=s-w
    gam=sigma*b
    h=gam*(r+H)
    Y=y-1+lam*(D-1)
    x,v=D*(1+j),D*j
    dv=b*(1+lam-lam*x-y*(1+j))-p*d*j-rho*d*h
    F0=b*D*Y+rho*D*d*h
    direct=v*dv+F0*j+k*b*(j*v+s*dv)
    direct+=k*b*b*lam*(D0-1)*(r+H)+k*b*rho*d*s*h+b*rho*I*h
    bL=b*(lam*D+y)+p*d
    proposal=-D*(bL-b*k)*j*j-k*b*s*bL*j
    proposal-=k*b*b*(s*(y-1)+lam*s*(D-D0)+lam*(D0-1)*w)
    proposal+=k*b*b*lam*(D0-1)*H+b*rho*I*h
    assert not (proposal-direct)
    Dt,dt,ht=D+eps*rho*d,d+eps*rho*d,h-eps*gam*(1+h)
    Fe=b*Dt*(y-1+lam*(Dt-1))+rho*Dt*dt*ht
    K=lam-1+2*lam*(D-1)-k*(1+p*s)
    K0=rho*d*(b*(y+K)+rho*(D+d)*h-gam*D*(1+h))
    assert not (Fe.first('eps')-k*b*rho*d*(1+p*s)-K0)
    print('INTEGRATED (3) and kernel identities, expanded monomials',len(proposal),len(K0))
    # Recheck the p=0 potential directly with D,d functions of w only.
    dv=b*(1+lam-lam*x-y*(1+j))-d*h
    c=lam-1+2*lam*(D-1)-k
    pocket=v*dv+k*b*(j*v+s*dv)+b*D*Y*j
    pocket+=b*d*h*(y-1-s+lam*(D-1)*s)+b*D*lam*d*h*s
    pocket+=d*h*(D+d)*H+D*d*h*(j-h)+k*b*b*lam*(D-1)*(r+H)-b*d*c*w*h
    L=lam*D+y
    result=-b*D*(L-k)*j*j-k*b*b*s*L*j-k*b*b*(s*(y-1)+lam*(D-1)*w)
    result+=b*b*k*lam*(D-1)*H+b*d*h*(y-1+c*r)+d*h*(D+d)*H-D*d*h*h
    assert not (pocket-result)
    print('QUADRATIC (2) identity, expanded monomials',len(result))


def constants():
    # The sharper comparisons in SIGN.
    a=F(1,14)
    assert expbounds(F('.03'))[0]>1/(1-a/3)
    assert expbounds(F('1.40'))[0]>4
    assert expbounds(1)[1]<F('1.73')/F('.58')
    assert F('.10')+F('.03')+1-F('.58')/F('1.15')<F('.63')
    assert expbounds('.08')[1]/16<F('.068')
    assert a+F('.63')<F('.702')
    assert F('.575')*F('.702')<F('.404')
    assert 2*F('.034')*F('.702')<F('.048')
    assert F('.725')/2-1+F('.2')*3<0
    assert F('.2')*F('.068')*F('13.5')<F('.184')
    assert F('.2')*F('.068')*7*4<F('.381')
    assert F(8,3)*F('.068')**2*F('9.2')<F('.114')
    assert 1-F('.072')-F('.184')==F('.744')
    assert 1-F('.404')-F('.048')-F('.381')-F('.114')==F('.053')
    # Shared interval endpoints and negative ratio constants.
    for lam in (F(1,2),F(1)):
        assert (1+F(3,4)/lam)*(1-1/expbounds(F(3,2)*lam)[0])>F('1.31')
    assert F('1.505')/(1-F(1,600))<F('1.51')
    assert expbounds('2.94')[0]>18
    assert expbounds('.42')[0]>F('1.51')
    assert (1-F('.42')/4)*(1-1/expbounds('3.58')[0])>F('.85')
    neg=F('1.51')*F('.77')**2/(4*F('.49')*12*F('.85'))
    assert neg<F('.045')
    assert F('1.51')*F('.77')*F('.01')*10/4<F('.03')
    # Positive ratio constants, including upper D and both p ranges.
    assert 1/(F(1,6)*F('.0051'))>7*F('2.94')**2
    assert F('1.51')*F('.005')*F('2.765')<F('.021')
    assert F('.0051')*F('3.7')*F('2.32')<F('.044')
    assert F('.0051')*F('1.36')*F('3.2')<F('.023')
    assert F('.0051')*F('2.72')**2<F('.038')
    assert F('.0051')*F(3,2)/8<F('.001')
    assert max(F(7,2)*36,14*7)*F('.0051')**2<F('.004')
    assert F('.044')+F('.001')*2+F('.004')==F('.05')
    print('coefficient checks hold, shared negative-ratio quadratic cost below',neg)


sign()
integrated()
constants()


def larger():
    lam,b,c,u,v,d,D,x,y,Q,I,sig=map(Poly,'lam b c u v d D x y Q I sig'.split())
    a,w,q=lam*b,u-v,c*Q
    kappa=lam-F(1,2)
    C,G,K=D-1,y-1+lam*(D-1),kappa*D
    B=G+K*u
    R=1-b*(lam+kappa*u)
    r=D-x-b*B
    F0=D*(G-F(1,2)*b*B+R*d*q)
    du=x-D
    dr=D*d*q-(D*(1+lam-lam*x)-y*x)-(y+K)*du-D*b*q*lam*d-D*b*q*d*kappa*u
    direct=-r*dr-F0*du-D*b*(q*d*(R*B+I)+lam*K*C*Q)
    T=u*(y-1)+lam*C*v
    proposed=D*(F(1,2)*r*r+b*(G*G+K*T-F(1,2)*b*B*B-lam*K*C*(Q-w)-d*q*I))
    assert not (proposed-direct)
    L0=-F(1,2)+(lam+F(1,2))*C
    L0+=b*((lam+kappa*u+lam-1)*y+(lam-1)*(lam*C-1)+(lam-1)*D*(lam+2*kappa*u))
    Le=L0+R*((d+D)*q-D*c*(1+b*q))
    de,De,qe=d*(1+sig),D+d*sig,q-c*(1+b*q)*sig
    Ge=G+lam*d*sig
    Be=Ge+kappa*De*u
    Fe=De*(Ge-F(1,2)*b*Be+R*de*qe)
    Re=R-b*kappa*sig
    Bi=B+(y+K)*sig
    assert not (Fe.first('sig')-d*(Re*Bi).first('sig')-d*Le)
    print('LARGER_RATIO (2) and kernel expanded monomials',len(proposed),len(Le))
    assert expbounds('.014')[1]<F('1.02')
    assert F(5,8)*F('1.202')*F('1.03')<F('.774')
    assert F('2.13')*F('.0102')**2*F('9.2')*2<F('.005')
    assert 2*F('1.03')/F('.62')<F('3.4')
    assert F('.0102')*20*F('3.4')*2/14<F('.100')
    assert F('.0102')*F('1.03')*F('7.12')*9/14<F('.049')
    assert 1-F('.774')-F('.013')-F('.005')-F('.100')==F('.108')


def extended():
    b,k,cap,t=F(1,6),F(1,16),F('1.033'),F('.0051')
    for lam in (F(1,2),F(1)):
        assert (1+F(3,4)/lam)*(1-1/expbounds(F('1.2')*lam)[0])>F('1.12')
    assert F('2.5')>F(5,6)*cap*expbounds(1)[1]
    assert 5*cap<F('5.17')
    assert k*k*(F('3.21')*(b+F('1.45'))+F('5.17'))<F('.041')
    assert k*k*F('1.17')*(14*b+F('5.17'))/4<F('.009')
    assert k*k*F(16,15)*(7*b+6*F('.49')+1)/4<F('.0055')
    assert 2*cap<F('2.075')
    assert cap*F('.005')*F('2.05')<F('.011')
    assert F('3.5')+F(5,6)/expbounds(1)[0]<F('3.81')
    assert t*F('3.81')*(F(4,3)*F('1.6')+F('.055'))<F('.043')
    assert t*F(5,6)*F('2.72')*F('2.92')<F('.034')
    mix=F('3.92')*F('1.17')/2
    assert F('2.92')+mix*F('1.25')<F('5.79')
    assert F('2.72')+mix*F('.8')<F('4.56')
    assert t*F('5.79')*F(5,6)<F('.025') and t*F('4.56')<F('.024')
    assert k/2-F('.030')==F('.00125')
    print('additional LARGER_RATIO and EXTENDED coefficient checks hold')


larger()
extended()
