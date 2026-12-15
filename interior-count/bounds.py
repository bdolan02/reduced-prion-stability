"""Rational comparisons for the full interior analysis."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Enable assertions")


def lo(x):
    x=Q(x)
    assert 0<=x<=10
    term=s=Q(1)
    for j in range(1,49):
        term=term*x/j
        s+=term
    return s


def hi(x):
    x=Q(x)
    assert 0<=x<=10
    term=s=Q(1)
    for j in range(1,49):
        term=term*x/j
        s+=term
    return s+term*x/49/(1-x/50)


def gt(name,x,s):
    assert x>Q(s),name
    print('PASS',name,'>',s)


def lt(name,x,s):
    assert x<Q(s),name
    print('PASS',name,'<',s)


g,h=Q('.000825'),Q('.00214')
a,b=Q(1,16384),Q(1,8404992)
alpha,beta=Q(257,513),Q(256,513)
B=b/beta
A=a+B
xi,m=2*alpha,Q(1,128)
l,P,J,r,L,k=Q(5,8),Q(20,100),6,4,16,17
i,o=Q('.993'),Q('1.007')
R=l-alpha
T=A*(1-l)/R
m0,J0=124,Q('5.49')
assert g<Q(265,8*40000)<Q(67897,2048*40000)<Q(133,4*40000)
assert Q(133,4)<Q(2717,32)<Q(10907,128)<Q(2727,32)<40000*h
assert a==513*b and a+b==a*xi and A*(xi-1)/(xi-alpha)==B
assert 0<B<A and R>alpha*P and 0<P<1 and i>(1+P)/(4*l)
gt('secant lower',1-h*J/2,'.993')
lt('secant upper',(hi(h*J)-1)/(h*J),'1.007')
gt('log slope margin',lo(k*alpha*P)-R/(R-alpha*P),0)
gt('inward face',A*(1-l)-B*((R+alpha*P)*hi(J)-R),0)
c0=i/2-(A+T)/(2*r*g)
assert c0>0
gt('j face',(c0-h*k*k/64)*J**2,'16.181')
gt('q face',(1-h*k*k/(64*c0))*P**2/h,'18.298')
N=B*(hi(J)-1)/(J*g)
U=B*alpha*hi(J)/R
C1=max(o+(A+T)/g,r*N)
C2=max((A+T)/g,1/(4*l)+r*N)
C3=h*o*k/4+U*C2
C4=r*U
p1=i*(i-(1+P)/(4*l))-C1**2/(4*r)
p2=(g/4-B*alpha*hi(J)-alpha*(T+B))/(xi-alpha+alpha*P)-C4**2/(4*r)
gt('p1',p1,'.402')
gt('p2',p2,'.000108')
gt('four times determinant',4*p1*p2-(C3+C1*C4/(2*r))**2,'.000082')
w0=1-Q(m0-1,513)-b*m0
T0=A*(1-w0)/(w0-alpha)
assert l<w0<1 and B<T0 and 0<J0<J and 1+J0>(xi-alpha)/beta
gt('j margin',lo(J0)-m0*beta/(w0-alpha),0)
lt('entry',o*J0**2/2+(B*(hi(J0)-1)+r*T0**2/(2*(A-B)))/g,'15.373')
assert m0*lo('.75')>257
assert alpha<Q('.501') and l-Q('.501')*(1+P)>0
assert A<Q('.000062') and B<Q('.00000025') and A-B>Q('.000061')
assert B*(hi(J)-1-J)<Q('.0001') and o/2<Q('.504')
assert L==16
assert 0<Q('.75')-1+1/lo('.75')<1 and lo(2)>4
print('PASS maximum lower bound and trap substitution')

t=Q('14.1')
assert Q('8.525')+Q('5.57')<t
assert (hi(t*h)-1)/(t*h)<Q('1.02')
assert Q(1,4)-Q(1,96)>Q('1.02')*h*t*t/2
assert hi('5.5')<256 and lo('5.57')>257
assert 32768<365*lo('4.5') and 126*m-1+1/lo('4.5')<0
assert 1+256/lo('4.5')<lo(Q(11,8))
assert Q(273,32)+28<37 and 128*hi(37*h)<140
assert 128*hi(Q(1,4)+Q('84.5')*h)<204
d=Q(160)-Q('15.5')
z=Q(76,128)
gt('flight surplus',g*d*d*(Q(1,2)+g*d/6)-11*z-(1-z)*Q(11,8),0)
print('PASS height, speed, tube growth and two maximum domains')

assert Q('3.25')-Q('.01')>3
assert 128*(hi(h*Q('10.73'))-1)<3
assert 1+Q('6.64')*m<Q('1.053')
print('PASS maximum mark projection')
assert 1+Q('7.01')*m<Q('1.06')
assert Q('2.1')-Q('.01')>2 and 32768>Q('2.5')*hi('9.42')
assert Q('2.5')/(1+Q('2.5')*m)>2
assert Q('11.7')+Q('.02')-Q('.99')==Q('10.73')
assert 0<Q('1.06')<2 and 3<2*2
print('PASS all mark projections')


# Optional second derivation for the extra split in N.
def initial_exp(x):
    term=s=Q(1)
    for k in range(1,17):
        term=term*x/k
        s+=term
    return s


def energy_cell():
    def exp_bounds(t):
        z=t/16
        assert -1<=z<=0
        term=s=Q(1)
        for k in range(1,13):
            term=term*z/k
            s+=term
        w=s+term*z/13
        assert 0<w<=s
        return 32768*w**16,32768*s**16

    m=Q(1,128)
    ell=1-m*m
    x0,x1=-Q(145,8),-Q(35,2)
    first,width=Q(77,64),Q(77,1024)
    last=first+4*width
    T=Q(7,2)
    k0,k1=128*Q(3787,64)/40000,128*Q(2727,32)/40000
    assert last==Q(385,256) and k0==Q(3787,20000) and k1==Q(2727,10000)
    assert initial_exp(Q(5))>Q(1000,7) and -x1>15 and Q(1000,7)**3>10**6
    assert (1-Q(1,10**6))*(ell-m*last)-m*m*last*last>Q('.987')
    assert ell*Q('.993')+m*first>1 and 1+6*m<Q('1.05')
    assert last+Q('1.05')*T<6 and (ell-6*m)*Q('.993')**2>Q('.93')
    assert initial_exp(k0*T)>Q(25,13)
    assert T*Q(3,2)*(Q(1,2)-Q('.48')/6)+T*T*(Q(1,6)-Q('.48')/12)<Q('3.858')
    for i,(v,n) in enumerate([(3858,266),(3930,285),(4002,304),(4072,325)]):
        a=first+i*width
        b=a+width
        d,c=a-m,Q(v,1000)
        assert d<Q(3,2) and c>=Q('3.858')
        assert exp_bounds(x0+c)[0]>=m*(1+b*b)/Q('.987')
        p=[x0+c,k1*c,k1*(k1*c-d)/2]
        p.append(k1*(2*p[2]-1)/6)
        for j in range(4,7):
            p.append(k1*p[-1]/j)
        assert max(p[2:])<0
        values=[]
        for j in range(4):
            mid=T*(2*j+1)/8
            base=sum(u*mid**k for k,u in enumerate(p))
            step=T/8*sum(k*u*mid**(k-1) for k,u in enumerate(p) if k)
            for z in (base-step,base+step):
                values.append(exp_bounds(z)[1])
        limit=Q(n,1000)
        assert max(values)<Q('.14') and T/8*sum(values)<limit
        assert x1+b*T+Q(21,40)*T*T+limit<-5
        gain=m*((Q('.93')+a*a)*T+a*T*T+T**3/3)/(1+Q('.14')*m)-limit
        assert gain>Q(1,250)
        print('PASS energy slice',i+1,'integral below',limit,'gain above',gain)
    print('PASS strict energy gain above 1/250 on the full extra cell')


energy_cell()
