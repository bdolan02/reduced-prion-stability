"""Exact identities and scalar inequalities for the maximum argument. No ODE sweeps."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError('assertions required')

# Sparse polynomials on t,h,K,G. Clear the positive denominators before comparison.
class P(dict):
    def __init__(self, p=0):
        if isinstance(p, dict):
            super().__init__((k,F(v)) for k,v in p.items() if v)
        else:
            super().__init__({(0,0,0,0):F(p)} if p else {})
    def __add__(self, y):
        out = dict(self)
        for i,v in P(y).items(): out[i] = out.get(i,0)+v
        return P(out)
    __radd__=__add__
    def __mul__(self,y):
        out={}
        for i,u in self.items():
            for j,v in P(y).items():
                a=tuple(x+y for x,y in zip(i,j))
                out[a]=out.get(a,0)+u*v
        return P(out)
    __rmul__=__mul__
    def __neg__(self): return self*(-1)
    def __sub__(self,y): return self+(-y)
    def __rsub__(self,y): return -self+y
    def partial(self,i):
        return P({a[:i]+(a[i]-1,)+a[i+1:]:a[i]*v for a,v in self.items() if a[i]})

t,h,K,G = [P({tuple(int(i==k) for i in range(4)):1}) for k in range(4)]
m=F(1,128)
l=1-m*m
E=1-t
D=1+m*K
X=h+m*t
p=1-m*m*E
hd=l*t-m*h
A=m*((p+m*h)*t*t+h*h)
B=t*(p+m*l*h)-m*m*h*h
V_no_x=-t-t*t*(m*m/2)
Vx=-1-E*V_no_x.partial(0)
assert Vx == -t*p
Wdot_times_D=D*h*hd+Vx*(X-K)
assert Wdot_times_D==K*B-A
assert p+m*h==1+m*X-m*m
At,Ah=m*(m*m*t*t+2*(p+m*h)*t),m*(m*t*t+2*h)
Bt,Bh=p+m*m*t+m*l*h,l*m*t-2*m*m*h
assert (At,Ah,Bt,Bh)==(A.partial(0),A.partial(1),B.partial(0),B.partial(1))
def at_mark_times_B(expr):
    # Compute B*expr(t,h,A/B,G) for an expression affine in K.
    assert not expr.partial(2).partial(2)
    return B*expr.partial(2)*(-K)+B*expr + A*expr.partial(2)
d=B+m*A
assert at_mark_times_B(Wdot_times_D)==P()
assert at_mark_times_B(D)==d
assert at_mark_times_B(E*(K-X))==E*(A-X*B)
N=at_mark_times_B(Wdot_times_D.partial(0))*E*(A-X*B)
N+=at_mark_times_B(Wdot_times_D.partial(1)*hd+Wdot_times_D.partial(2)*K*G)*d
assert N==A*B*d*G+(A*Bt-B*At)*E*(A-X*B)+(A*Bh-B*Ah)*hd*d
print("PASS energy derivative, four partial derivatives, stationary surface and cleared curvature identity")

def exp_bounds(x):
    x=F(x)
    if x<0:
        a,b=exp_bounds(-x)
        return 1/b,1/a
    assert x<=16
    acc=term=F(1)
    for i in range(1,65):
        term=term*x/i
        acc+=term
    return acc,acc+term*x/65/(1-x/66)
def lo(x):return exp_bounds(x)[0]
def hi(x):return exp_bounds(x)[1]

gamma0,gamma1=F('0.00213'),F(1,400)
gamma_pad=F('0.002501')
assert gamma0<F(171,80000)==F(171,2)/40000<F(100,40000)==gamma1<gamma_pad
assert hi(F(273,32))<5100<1/(m*m)
assert 1-76*m-m*m>F('.4') and F('.4')-128*m**3>F('.399')
assert lo('-4.5')>m*m/2
assert lo('2.4')>10
assert m*F('.9')*F('.4')/(F('.4')+77*m**3)>F('.0069')>32768*hi('-15.5')
assert 2*m>F('.015') and 32768*hi('-4.5')<365
sep=F('81.5')
gain=gamma0*sep**2*(F(1,2)+gamma0*sep/6)
cost=F(76,128)*11+F(52,128)*F(11,8)
assert gain>cost and F(1)+256*hi('-4.5')<lo(F(11,8))
print("PASS stationary rectangle, strict flight surplus",gain-cost)
log2lo=sum(F(2,j*3**j) for j in range(1,12,2))
assert 15*log2lo-(1+m)**2/2>F('9.889')>F(79,8)
assert m+m*m/2<(1+m)**2/2 and 1+m*m/2<F('1.001')
assert 1/(4*(1-F('.45')))<F('.46')
print("PASS minimum of y gives W_max > 9.889, y+W_max > -1.001, log remainder")

alpha=F(257,513)
beta=1-alpha
a=F(1,16384)
b=F(1,8404992)
A0,B0=a+b/beta,b/beta
Q,J=F('.21'),F(6)
assert alpha<F('.501') and F(5,8)-F('.501')*(1+Q)>0
assert A0<F('.000062') and B0<F('.00000025') and A0-B0>F('.000061')
assert B0*(hi(6)-7)<F('.0001')
assert (hi(gamma1*J)-1)/(gamma1*J)<F('1.008')==2*F('.504')
w=alpha*(1+m*X)
D0=alpha+beta*F(257,32768)*K
assert D0==alpha*D and D0-w==alpha*m*(K-X)
assert (w-alpha)*D0+alpha*(D0-w)==w*(D0-alpha)
U=F('.99')
R=U-F('.501')
T=F('.000062')*(1-U)/R+F('.00000025')
q,j=F('.05'),F(1)
r=R-F('.501')*q
upper=(U*q*q/(2*(1-q)*r)+T*j+F('.0001')+2*T*T/F('.000061'))/gamma0+F('.504')*j*j+j*q/(4*r)
assert upper<F('16.8')
print("PASS trap coordinates, secant, slow terms, logarithmic slope and a nonempty entry test")

assert 128*hi(F(1,4)+gamma_pad*F(169,2)) < 204
assert 128*(hi(37*gamma_pad)-1)/(37*gamma_pad)<135<140
assert lo(F(139,200))>2
assert 128*hi(F(1,4))*F(1,4)**13 / 6227020800 < F(2000000,2**72)
assert F(273,32)+28<37
print("PASS fixed flow 204, speed 140, 2 log 2 < 1.39, force tail including endpoint padding")
