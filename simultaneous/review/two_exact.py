"""Independent sparse polynomial and rational endpoint audit for TWO.md."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError('enable assertions')
Poly=run_path(str(Path(__file__).resolve().with_name('shift_exact.py')))['Poly']


def bounds(t):
    """Exp enclosure by Bernoulli powers and outward-rounded squaring."""
    n=2**40
    S=10**45
    t=F(t)
    assert 0<=t<n
    low = (S*(1+t/n))//1
    high = -((-S/(1-t/n))//1)
    for _ in range(40):
        low=low*low//S
        high=(high*high+S-1)//S
    return F(low,S),F(high,S)


def identity():
    # k is a free scalar in these identities.
    lam,k,b,c,x,y,z,d,beta,Q,C,Cv,Cvv,A,Av,D0,rho,I,t=map(Poly,
        'lam k b c x y z d beta Q C Cv Cvv A Av D0 rho I t'.split())
    m=1-b*lam
    w=b*(lam-k)
    n=1-2*w
    j=2*k-lam
    D=1-beta+d
    q=c*Q
    delta=d-beta-C
    G=y-1+lam*C
    B=G+A
    N=m*Cv-b*Av
    r=1+C-x-b*B
    J=b*B+delta
    H=G-b*lam*B+N*q
    # Directly differentiate r=1+C-x-bB with u'=P-1 and v'=bq.
    du=x-D                   # D u'
    dr=(Cv-b*(lam*Cv+Av))*D*q-D*(1+lam-lam*x)+y*x-(y+k*D)*du # D r'/b
    assert not(du+r+J)
    assert not(dr-D*(H-lam*r)+k*D*du)
    Wu=D*(G-w*B+k*delta+N*q)
    assert not(Wu-D*(H+k*J))
    # W_v = NB + m C_v (beta z-d_*)/b + n k lambda D0 C/c + I.
    Wv_vprime=b*q*(N*B+I)+m*Cv*(beta*z-beta-C)*q+n*k*lam*D0*C*b*Q
    direct=-r*dr-Wu*du-D*Wv_vprime
    result=(lam-k)*r*r+b*((1-w)*G*G+n*G*A-w*A*A-n*k*lam*D0*C*Q)
    result+=delta*G+k*delta*delta+b*j*delta*B+m*Cv*(d-beta*z)*q-b*Av*delta*q-b*q*I
    assert not (direct-D*result)
    print('exact identity for -D Eprime, free k, monomials',len(direct))
    # Independently perturb v at fixed u in DH+kDJ and perturb u at fixed v in NB.
    dt=d+t*rho*d
    Dt=1-beta+dt
    Ct=C+t*Cv
    Nt=m*(Cv+t*Cvv)-b*Av*(1+t*rho)
    qt=q-c*(1+b*q)*t
    Gt=y-1+lam*Ct
    Bt=Gt+A+t*Av
    Ft=Dt*(Gt-b*lam*Bt+Nt*qt)+k*Dt*(b*Bt+dt-beta-Ct)
    Nu=N-b*k*rho*d*t
    Bu=B+t*(y+k*D)
    kernel=(Ft-Nu*Bu).first('t')
    proposed=rho*d*(y-1+(lam-k)*C+k*(2*D-1)+b*j*B)
    proposed-=N*(y+j*D+D*c*(1+b*q))
    proposed+=(rho*d*N+D*(m*Cvv-b*rho*Av))*q
    assert not(kernel-proposed)
    print('kernel identity by first variations, free k, monomials',len(kernel))


def backward():
    a=F(1,10**10)
    c=F(1,200)
    h=F('.0051')
    Z=F('1.03')
    assert bounds(25)[0]>3/a and 25*a<F('1e-8') and 25**2*a<F('1e-6')
    assert 5*c < Z-F('1.003') and c*25*a<F('.003')
    assert bounds('1.61')[0]>5
    assert bounds('1.3')[1]<F('1.4')/F('.37')
    assert a*F('1.61')+1-F('.37')/Z*F('1.3')<F('.55')
    assert bounds('.03')[0]>Z and bounds('.73')[1]<F('2.1')
    assert bounds(c*F('.56'))[1]<min(h/c,F('1.01'),1/F('.99'))
    assert F('.7')/21>h*a*25**2
    assert 2*Z/F('.94')<F('2.2')
    assert F('.2')*F('2.2')**2<1
    assert F('2.2')*F('.2')<2
    assert Z*(1+F('1.1'))<3
    assert F('1.25')*(1-1/bounds(4)[0])/Z>F('1.15')
    assert F('.15')*(10-4)>F('.55')
    assert bounds('1.387')[0]>4
    assert F('1.387')*bounds(10*h)[1]<F('1.46')
    assert F('.23')*bounds('1.46')[1]<1
    assert F('.04')/F('1.1')>F('.03')
    assert bounds('.7')[0]>2 and 425*F('.03')>12+F('.7')
    dx=425*a*(3+bounds(12)[1])
    dl=425*a*h*(12+F('1.61'))
    assert dx<F('.007')<F('.02') and dl<F('4e-9')
    assert bounds(F('1.46')+dl)[1]<5
    assert F('.2')*bounds('2.4')[0]>F('2.1')
    assert F('.25')/Z>F('.04')
    assert Z/bounds('3.4')[0]<F('.04')
    print('past entry: initial log < 1.46, increase < 4e-9, x increase < .007')


identity()
backward()


def charges():
    a=F(1,10**10)
    m=1-a
    h=F('.0051')
    Z=F('1.03')
    D=F('2.1')
    R=F('2.2')
    theta=F('.65')
    k=2*theta
    j=2*(2*theta-1)
    w=(1-theta)*a
    n=1-2*w
    yes=lambda x:bounds(x)[0]
    no=lambda x:bounds(x)[1]
    # Leading scalar part, charges involving A and E.
    assert n*theta*F('.96')>F('.62') and n*theta*F('.98')>F('.63')
    assert 1-theta+(2*theta-1)**2/theta<F('.49')
    Aneg=F('.49')*theta**2*2*Z*F('.551')
    assert Aneg<F('.24') and theta*F('.55')<F('.36')
    assert theta*F('.06')<F('.04')
    assert no(F(3)/F('2.2'))<4 and no('1.08')<3
    assert F('.49')*a*theta**2*2*Z*F('2.2')<F('.001')
    assert F('.49')*a*k**2*Z**2*16<F('.001')
    Eloss=F('.46')**2*theta**2*2*Z*2
    assert Eloss<F('.37')
    print('charges on U, negative A bound and positive E bound',Aneg,Eloss)
    # A_v Delta q and net floors in (17).
    assert k*F('.56')*h<F('.01')
    assert yes('.07')*F('.94')>1
    assert a*theta*Z*(F('.1')*h)**2<F('.001')
    assert theta*h*h*(Z*F('1e-6')+a)*Z*16<F('.001')
    assert F('.36')+F('.01')<1
    assert F('.62')-max(F('.24')+F('.04'),F('.001')+F('.37'))-F('.001')>F('.24')
    assert 1-w-F('.25')-2*F('.001')>F('.74')
    # Negative s. p <= 9/50 uses 0.94^(9/50) by raising to power 50.
    intercept=-1+F('.021')+k*(2*Z-1)+F('.3')*a*F('.06')
    assert intercept<F('.4')
    p=F('.18')
    assert m**50*F('.94')**9>(F('.70')*(1+p*R))**50
    assert intercept-j*Z*F('.70')<0
    assert F('.4')/p<F('2.23')
    print('negative s, bracket before and after subtraction',intercept,intercept-j*Z*F('.70'))
    # Nonnegative s.
    assert F('.3')*a*(1+k*Z)<F('1e-8')
    assert -1+F('.021')+k*(2*D-1)<F('3.19')
    assert m/F('3.2')>a*theta*Z*F('.03')
    assert Z*F('1.401')<F('1.5')
    assert 4*(1+F('1e-8'))+F('3.19')<F('7.2')
    assert a*theta*(4+j*D+D*h)<F('.01')
    assert 3+theta*F('.55')<F('3.5')
    # Negative ratio.
    assert Z*a*theta*h*F('.03')<F('.01')
    first=(F('1.6')+F('2.23'))*h
    assert first*3<F('.06') and first*D*3<F('.124')
    assert 3*Z/2<F('1.6')
    assert 17**2/(1-1/yes(17))<290
    second=F('1.6')*h*h*4
    assert second*290<F('.05') and second*F('.03')*3<F('.001')
    print('u<v coefficients on U and V',first*3+second*290,first*D*3+second*F('.03')*3)
    # Positive ratio with y at most four.
    assert 2/(1-1/yes(1))<F('3.2')
    assert 3+3*F('3.2')<13
    assert yes('1.4')>4 and Z*F('1.4')<F('1.5')
    assert 2*4*F('3.5')==28
    U=8*h*2+F('2.23')*h/2+56*h*h*F('1.5')
    V=8*h*13+F('2.23')*h*3+56*h*h*3
    assert U<F('.09') and V<F('.58')
    print('u>v and y<=4 coefficients on U and V',U,V)
    # Positive ratio with y above four.
    assert F('4.2')*h*16<F('.35')
    assert F('2.23')*h*Z*4<F('.10')
    assert theta*Z*(1+j*D+D*h)*h*F('.56')*16/2<F('.04')
    assert 7*h*h*Z*16<F('.004') and 7*h*h*3<F('.001')
    assert 216/yes(3)<11
    assert 2*(Z+F('.25'))<3
    tail=7*h*h*max(Z*4*11,2*3*16)
    assert tail<F('.018')
    assert sum(map(F,('.35','.10','.04','.004','.018')))<F('.52')
    print('large y, last G^2 estimate',tail)
    assert F('.74')-F('.52')==F('.22')
    assert F('.24')-F('.11')==F('.13')
    assert F('.63')-F('.58')==F('.05')


charges()
