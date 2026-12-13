"""Independent algebra and rational coefficient checks of the ALL.md proof."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError('run with assertions enabled')
lib = run_path(str(Path(__file__).resolve().with_name('shift_exact.py')))
Poly, expbounds = lib['Poly'], lib['expbounds']


def identity():
    b,c,lam,u,v,x,y,z,Q,d,beta,C,Cv,Cvv,rho,A,Av,D0,I,t = map(Poly,
        'b c lam u v x y z Q d beta C Cv Cvv rho A Av D0 I t'.split())
    m,a,q,D = 1-lam*b,lam*b,c*Q,1-beta+d
    star = beta+C
    delta = d-star
    G = y-1+lam*C
    B = G+A
    Au = F(1,2)*lam*D
    N = m*Cv-b*Av
    r = 1+C-x-b*B
    J = b*B+delta
    assert not(x-D+r+J)
    H = G-a*B+N*q
    # Use W_v = NB + m C_v/b (beta z-d_*) + m lambda^2/(2c) D0 C + I.
    # The next expressions are D u', D r'/b, b q W_v.
    du = x-D
    dr = (Cv-b*(lam*Cv+Av))*D*q-D*(1+lam-lam*x)+y*x-(y+Au)*du
    assert not (dr-(D*(H-lam*r)-Au*du))
    qW = b*q*(N*B+I)+q*m*Cv*(beta*z-star)+F(1,2)*b*Q*m*lam*lam*D0*C
    W_u = D*(G-F(1,2)*a*B+F(1,2)*lam*delta+N*q)
    assert not (W_u-D*H-Au*J)
    direct = -r*dr-W_u*du-D*qW
    drift = F(1,2)*lam*r*r+b*((1-F(1,2)*a)*G*G+m*G*A-F(1,2)*a*A*A)
    drift -= F(1,2)*b*m*lam*lam*D0*C*Q
    drift += delta*G+F(1,2)*lam*delta*delta+m*Cv*(d-beta*z)*q-b*Av*delta*q-b*q*I
    assert not (direct-D*drift)
    print('drift identity after multiplying by bD, monomials',len(direct))
    # Kernel by two independent first variations. No division by d, p or rho.
    dt = d*(1+rho*t)
    Dt = D+t*d*rho
    Ct = C+t*Cv
    Nt = m*(Cv+t*Cvv)-b*Av*(1+rho*t)
    qt = q-t*c*(1+b*q)
    Bt = B+t*(lam*Cv+Av)
    Ft = Dt*(y-1+lam*Ct-a*Bt+Nt*qt)+F(1,2)*lam*Dt*(b*Bt+dt-beta-Ct)
    Nu = N-t*F(1,2)*a*rho*d
    Bu = B+t*(y+Au)
    direct_K = (Ft-Nu*Bu).first('t')
    K = rho*d*(y-1+lam*(D-F(1,2)+F(1,2)*C))-N*y
    K += (rho*d*N+D*(m*Cvv-b*rho*Av))*q-D*N*c*(1+b*q)
    assert not (direct_K-K)
    print('residual by first variations, monomials',len(K))
    # Endpoint in the bound on the graph curvature.
    k=F('.03')
    test=(1-k*rho)*(1-k*rho)-(1-rho)*(1+k*rho)*(1+k*rho)
    assert not (test-rho*(1-4*k+2*k*rho+k*k*rho*rho))


def bounds():
    a=F(1,14)
    m=1-a
    c=F(1,200)
    h=F('.0051')
    Z=F('1.03')
    D=F('2.1')
    L0=F('.75')
    yes=lambda s:expbounds(F(s))[0]
    no=lambda s:expbounds(F(s))[1]
    # State bounds. At the endpoint a=1/14 use log(28)<7/2.
    assert yes('3.5')>28 and no(2)<28
    assert a*F('3.5')**2<1
    assert F('.25')*c<F('.003') and 4*c==F('.02')<Z-F('1.003')
    assert yes('1.62')>5 and no('.84')<F('1.8')/F('.77')
    assert a*F('1.62')+1-F('.77')*F('.84')/Z<F('.5')
    assert no(c*L0)<min(F('1.01'),1/F('.99'),h/c)
    assert yes('.03')>Z and no('.73')<D
    assert 1-2/D==F(1,21)
    assert F('.7')/21>h
    assert Z/F('.97')<F('1.07') and Z*F('2.07')<3
    assert yes('.04')*F('.97')>1 and no(1)<3<yes('1.1')
    # Scalar part. Force the estimates in units U,V and G^2 independently.
    assert F('.98')*m/2>F('.45')
    assert (a+F('.5'))*Z/8 < F('.075')
    assert a*Z/4 < F('.075') and a*Z*Z/2 < F('.04')
    assert h*L0<F('.005')
    assert h*h*(Z+a)/4 < F('.00001')
    assert F('.00001')*max(2,4*Z) < F('.001')
    assert a*h*h*Z*F('.07')**2/4 < F('.001')
    G2=1-a/2-F('.04')-F('.001')
    U=F('.45')-F('.25')-F('.075')-F('.001')
    assert G2>F('.92') and U>F('.12')
    print('lower coefficients before residual, G^2, U',G2,U)
    # Negative log ratio.
    assert m/F('2.07') > a*Z*F('.03')/2
    assert Z-1+F('.03')/2-F('.5')<0
    assert Z*(1+a*h*F('.03')/2)<F('1.1')
    assert 1+Z+F('.5')<3 and Z+Z/2+F('.5')<F('2.1')
    neg=F('1.1')*h*F('2.1')*3
    assert neg<F('.04')
    # Nonnegative log ratio, y<=3.
    assert F('.072')*(1+h*D)<F('.073')
    assert 2-F('1.485')/3==F('1.505')
    assert F('1.505')*3+F('.073')<5 and 6*F('2.25')<14
    assert 2/(1-1/yes(1))<F('3.2')
    assert 3+F('3.2')*2<10
    assert F('1.1')*Z<F('1.2')
    usmall=10*h+28*h*h*F('1.2')
    vsmall=50*h+56*h*h
    assert usmall<F('.053') and vsmall<F('.26')
    print('residual upper coefficients, u<v, u>v with y<=3',neg,usmall,vsmall)
    # Nonnegative log ratio, y>3.
    assert D*h*9<F('.097')
    assert Z*(F('.5')+D*h)/2<F('.27')
    assert F('.27')*L0*h*9<F('.01')
    first=F('2.25')*h*h*2*max(4*Z,2)
    assert first<F('.001')
    assert 216/yes(3)<11
    assert 2*(Z+F(1,3))<3
    second=F('2.25')*h*h*2*max(Z*11*3,2*3*9)
    assert second<F('.007')
    print('two parts of (11), upper coefficients',first,second)
    assert F('.097')+F('.010')+F('.001')+F('.007')<F('.12')
    assert F('.92')-F('.12')==F('.80')
    assert F('.12')-F('.053')>F('.06')
    assert F('.44')-F('.26')>F('.17')


identity()
bounds()
