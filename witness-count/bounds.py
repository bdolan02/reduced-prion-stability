"""Rational comparisons for the witness, including both interval endpoints."""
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


g,h=Q('.00155'),Q('.00160')
a,b=Q(1,16384),Q(1,8404992)
alpha,beta=Q(257,513),Q(256,513)
B=b/beta
A=a+B
xi,m=2*alpha,Q(1,128)
l,P,J,r,L,k=Q(5,8),Q(19,100),6,4,Q(84,5),16
i,o=Q('.995'),Q('1.005')
R=l-alpha
T=A*(1-l)/R
m0,J0=140,Q('5.73')
assert g<Q(31999,512*40000)<Q(1,640)<Q(32001,512*40000)<Q('.001575')<h
assert Q(1,640)-Q(31999,512*40000)==Q(32001,512*40000)-Q(1,640)==Q(1,20480000)
assert Q(125,2)/40000==Q(1,640) and Q(6400,40000*512)==Q(1,3200)
assert a==513*b and a+b==a*xi and A*(xi-1)/(xi-alpha)==B
assert 0<B<A and R>alpha*P and 0<P<1 and i>(1+P)/(4*l)
gt('secant lower',1-h*J/2,'.995')
lt('secant upper',(hi(h*J)-1)/(h*J),'1.005')
gt('log slope margin',lo(k*alpha*P)-R/(R-alpha*P),0)
gt('inward face',A*(1-l)-B*((R+alpha*P)*hi(J)-R),0)
c0=i/2-(A+T)/(2*r*g)
assert c0>0
gt('j face',(c0-h*k*k/64)*J**2,'16.963')
gt('q face',(1-h*k*k/(64*c0))*P**2/h,'22.260')
N=B*(hi(J)-1)/(J*g)
U=B*alpha*hi(J)/R
C1=max(o+(A+T)/g,r*N)
C2=max((A+T)/g,1/(4*l)+r*N)
C3=h*o*k/4+U*C2
C4=r*U
p1=i*(i-(1+P)/(4*l))-C1**2/(4*r)
p2=(g/4-B*alpha*hi(J)-alpha*(T+B))/(xi-alpha+alpha*P)-C4**2/(4*r)
gt('p1',p1,'.431')
gt('p2',p2,'.000413')
gt('four times determinant',4*p1*p2-(C3+C1*C4/(2*r))**2,'.000666')
w0=1-Q(m0-1,513)-b*m0
T0=A*(1-w0)/(w0-alpha)
assert l<w0<1 and B<T0 and 0<J0<J and 1+J0>(xi-alpha)/beta
gt('j margin',lo(J0)-m0*beta/(w0-alpha),0)
lt('entry',o*J0**2/2+(B*(hi(J0)-1)+r*T0**2/(2*(A-B)))/g,'16.658')
assert m0*lo('.61')>257
assert alpha<Q('.501') and l-Q('.501')*(1+P)>0
assert A<Q('.000062') and B<Q('.00000025') and A-B>Q('.000061')
assert B*(hi(J)-1-J)<Q('.0001') and o/2<Q('.504')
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
d=Q(112)-Q('15.5')
z=Q(76,128)
gt('flight surplus',g*d*d*(Q(1,2)+g*d/6)-11*z-(1-z)*Q(11,8),0)
print('PASS height, speed, tube growth and two maximum domains')

assert 32768>3*hi('9.26') and 3/(1+3*m)>Q('2.49')
assert 1+Q('7.01')*m<Q('1.06')
assert 128*(hi(h*Q('10.72'))-1)<Q('2.4')<Q('2.49')
assert Q(5,128)<Q('.04')<Q('.09')<Q(31,32)
assert Q('.002')+Q('.095')*Q('.09')**2/(1-Q('.3')*Q('.09'))<Q(1,512)+Q('.04')/16
assert Q(1,512)+Q(31,32)/16==Q(1,16)
assert Q(1,512)+Q(39,32)/16==Q(5,64)
assert 1-2*Q('.3')==Q(2,5)
print('PASS section projection, both exit inclusions and width joins')
