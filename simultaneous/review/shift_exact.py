"""Independent polynomial identities and rational checks for the shifted energy."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("enable assertions")


class Poly(dict):
    """Sparse commutative polynomial over the rationals."""
    def __init__(self, x):
        if isinstance(x, str):
            super().__init__({(x,): F(1)})
        elif isinstance(x, dict):
            super().__init__({k:v for k,v in x.items() if v})
        else:
            super().__init__({():F(x)} if x else {})

    def __add__(self, rhs):
        out = dict(self)
        for k,v in Poly(rhs).items():
            out[k] = out.get(k,0)+v
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k:-v for k,v in self.items()})

    def __sub__(self, rhs):
        return self+(-Poly(rhs))

    def __rsub__(self, lhs):
        return Poly(lhs)+(-self)

    def __mul__(self, rhs):
        out = {}
        other = Poly(rhs)
        for k,v in self.items():
            for l,w in other.items():
                key = tuple(sorted(k+l))
                out[key] = out.get(key,0)+v*w
        return Poly(out)

    __rmul__ = __mul__

    def first(self, name):
        return Poly({tuple(z for z in k if z!=name):v for k,v in self.items()
                     if k.count(name)==1})


def identities():
    b,c,k,u,x,y,z,Q,d,beta,C,Cv,Cvv,rho,I,eps = map(Poly,
        "b c k u x y z Q d beta C Cv Cvv rho I eps".split())
    m,Y,D,q = 1-b, y-1, 1-beta+d, c*Q
    star = beta+C
    delta = d-star
    B = Y+k*u
    r = 1+b-x-b*y+C-b*k*u
    H = m*Y+C-b*k*u+Cv*q
    J = delta+b*B
    assert not (x-D+r+J)
    # Multiply the total derivative by D to clear denominators.
    direct = r*(D*(2-x-y-Cv*q)+k*(x-D))-(D*H+k*J)*(x-D)
    direct -= D*(b*q*Cv*B+q*Cv*(beta*z-star)+b*k*C*Q+b*q*I)
    proposed = (D-k)*r*r+k*J*J+b*D*(B*(m*Y+C-b*k*u)-k*C*Q)
    proposed += D*((m*Y+C-b*k*u)*delta+Cv*(d-beta*z)*q-b*q*I)
    assert not (direct-proposed)
    print('identity for -D Eprime, expanded monomials',len(direct))
    # Perturb v independently, keeping s and exp(s) fixed at symbols u,y.
    de = d+eps*rho*d
    Ce = C+eps*Cv
    qe = q-eps*c*(1+b*q)
    Fe = (1-beta+de)*(m*Y+Ce-b*k*u+(Cv+eps*Cvv)*qe)
    Fe += k*(de-beta-Ce+b*B)
    K = rho*d*(m*Y+C-b*k*u+k)+(D-2*k-y)*Cv
    K += (rho*d*Cv+D*Cvv)*q-D*Cv*c*(1+b*q)
    assert not (Fe.first('eps')-Cv*(y+k)-K)
    print('identity for K, expanded monomials',len(K))
    M,v = Poly('M'),Poly('v')
    val = B*(m*Y+C-b*k*u)-k*C*M*(u-v)
    assert not (val-(m*Y*Y+k*(m-b)*u*Y-b*k*k*u*u+
                      C*Y+k*M*C*v+k*(1-M)*C*u))
    R,p=Poly('R'),Poly('p')
    assert not ((1+p*R)-p*R*(1+R)-(1-p*R*R))
    print('graph and scalar identities hold')


def expbounds(t):
    t=F(t)
    assert 0<=t<20
    lo=sum(t**i/factorial(i) for i in range(19))
    return lo,lo+t**19/factorial(19)/(1-t/20)


def constants():
    b=F(1,14)
    m=1-b
    c=F(1,200)
    k=beta=F(1,2)
    Z=F('1.51')
    assert 2-(1-c)*(1-beta)<=Z
    assert expbounds(F(7,2))[0]>28
    assert expbounds(F(13,8))[0]>5
    assert expbounds(F(7,6))[1]<F(360,109)
    assert 1+b*F(13,8)-F(109,251)*F(7,6)<F('.64')
    assert expbounds(F('.89')*c)[1] < min(F('1.01'),1/F('.99'))
    h,H=F('.72'),F('1.54')
    assert h<1-F('.255')/m and H>1+beta/m
    assert expbounds(F('.44'))[0]>max(H,1/h)
    assert expbounds(F('.42'))[0]>Z
    assert F('1.23')**2>Z and F('.615')/(m-F('.115'))<F('.76')
    R=F('1.13')
    assert F('.755')/(m-F('.255'))<R
    assert R**2/2<1 and F('.76')**2<1
    assert Z*beta < F('.76')
    assert b+F('.64')<F('.712')
    assert expbounds(1)[0]>2
    scalar = (m-F('.70'), k*(m-b)-k*k*F('.712')-F('.005'),
              k*F('.99')-F('.76')/F('2.8')-F('.005'))
    assert all(x>F(y) for x,y in zip(scalar,('.22','.24','.21')))
    assert F('.755')/h<F('1.06')
    assert k/(m*h)<F('.75')
    assert k/h*(b*F('1.44')+F('.64'))<F('.52')
    assert m-F('.52')>F('.40')
    loss=F('1.06')*b*F('.75')**2/F('1.6')*F('.76')
    assert loss<F('.021')
    print('scalar lower coefficients',*scalar,'Delta loss below',loss)
    assert -m+k+F('.32')<0
    assert -m+k+F('.255')+F('.16')<0
    assert c*beta<F('.003')
    assert c*(Z**2+F('.255')*Z)<F('.014')
    assert 2/(1-1/expbounds(2)[0])<F('2.32')
    assert F('.014')*F('2.32')<F('.034')
    assert 2*F('.014')*F('2.13')<F('.061')
    assert 2/(F('1.58')*(1-1/expbounds('1.58')[0]))<F('1.61')
    assert F('.755')*Z<F('1.15')
    assert F('.255')*F('.755')*F('.42')*20<F('1.62')
    p=F(1,20)
    assert (1-p)*(1-p*R**2)/(1+p*R)**2>F('.78')
    assert F('.78')*F('.99')>F('.77')
    rising=F('1.61')*(c*F('1.15')+max(c*F('1.62'),F('.755')*F('.255')**2/F('1.54')))
    assert rising<F('.063')
    print('u<v, l>2, cost/L below',rising)
    c0=F('.0051')
    assert c*F('1.01')<c0
    assert H/(1-1/expbounds(1)[0])<F('2.5')
    assert 3*c0<F('.016') and 10*c0==F('.051')
    assert H*H<F('2.4')
    assert 216/expbounds(3)[0]<11
    assert H*beta<1
    assert 4*2*(2+1)==24*(2-1)**2
    falling=F('.016')+max(6,2+22,2+24)*c0**2
    filtered=F('.051')+6*F('2.4')*c0**2
    assert falling<F('.017') and filtered<F('.052')
    print('u>v, cost coefficients below',falling,filtered)
    net = (F('.22')-F('.017'), F('.24')-F('.063'), F('.21')-F('.021')-F('.061'))
    assert all(x>F(y) for x,y in zip(net,('.20','.17','.12')))
    print('net lower coefficients',*net)




def alternate():
    c0=F('.0051')
    b,c=F(1,14),F(1,200)
    Z,R=F('1.51'),F('1.13')
    assert F('.01')+b+(F('.64')+F('.42')*b)/4<F('.25')
    assert c*F('1.76')*2*Z*F('2.32')/2<F('.031')
    assert c*F('1.76')*2*Z*F('2.13')<F('.057')
    assert F('1.21')/(1-1/expbounds(2)[0])<F('1.41')
    p=F(1,50)
    assert F('.69')**2 < F('.72')/Z
    assert (1-p)*F('.69')*(1-p*R*R)/(1+p*R)**3 > F('.60')
    neg=F('.99')*F('.60')/4
    a=c*(Z+1/(4*p))
    d=c*Z+F('0.25')**2/(4*neg)
    left=F('1.41')*Z/2*max(a,d)
    assert left<F('.121')
    assert F('.755')*2*6*2<19
    right_y=c0*max(F(49,16),F(49,18))+21*c0*c0
    right_t=c0*F(49,8)*F('1.54')+6*F('2.4')*c0*c0
    assert right_y<F('.017') and right_t<F('.049')
    print('independent split L, Y^2, T upper coefficients',left,right_y,right_t)


if __name__ == "__main__":
    identities()
    constants()
    alternate()
