"""Rational spot checks for the two boundary arguments; no ODE solver.

Run with python3 -I -B exact.py.  Fractions are exact.  The choices
gamma=1/n, p=t/n give rational powers on states y=z*w**n.
A symbolic log in an identity is tested at two dummy values when the
identity is affine in it.  Sign checks never use those dummy log values.
"""
from fractions import Fraction as F
from itertools import product
from collections import Counter

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
counts = Counter()


def cap(n):
    # Conservative constant with 2**(-1/n) <= 1 - 1/(2n).
    C = 4*n
    H = max(8, C)
    L = 1 + 3*C//2
    X = 1600*n**2
    assert 2*(H+2+4*L) + L**2 == 36*n*n+68*n+13 <= X
    assert (1 - F(1, 2*n))**n >= F(1, 2)
    return C, H, X


def test_barrier(n, t):
    C, H, X = cap(n)
    for a,beta,x,z,w in product((F(0),F(1,14),F(1,10000)), (F(1,5), F(1)),
                            (F(H), F(H+1)), (F(1,4),F(4),F(41,10),F(90)),
                            (F(1,4),F(3,4),F(9,10),F(1),F(5,4),F(10))):
        alpha = 1-beta
        b = F(1,23)
        y = z*w**n
        r = z*w**t
        D = alpha+beta*r
        P = x/D
        xp = a+b-(a+b*y/D)*x
        assert xp+b*y*(P-1) == a*(1-x)+b*(1-y)
        if y <= F(1,4):
            V = x+b*(y-F(1,4))
            assert xp+b*y*(P-1) >= a*(1-V)+3*b/4
        # Check both possible one-sided derivatives at z=4.
        for slope in ((0,C) if z==4 else (C,) if z>4 else (0,)):
            Jp = xp-b*(P-1)+b*slope*(w-1)
            assert Jp <= 0 and (x == H or Jp < 0)
            counts["barrier_derivatives"] += 1
        assert y/D <= w**(n-t)/beta
        if w <= 2:
            assert w/(1-w/(4*n)) <= 4
            assert D <= (alpha+beta*z)*2**n
            counts["short_lag_bounds"] += 1
        if w > 2:
            assert D >= alpha+beta*z
            counts["long_lag_bounds"] += 1


def test_small_saturation(n,t):
    _, _, X = cap(n)
    W = 2*X
    B = n**2 * (2 + F(max(1,W**(n-2)),4))
    c = 2*B+1
    beta0 = 1/(8*X*c)
    assert isinstance(beta0,F) and 0 < beta0 < F(1,2)
    for beta,x,z,w in product((F(1,2),beta0), (F(1,8),F(1),F(X)),
                (F(1,8),F(9,10),F(1),F(11,10),F(4)),
                (F(1,9), F(3,4), F(1), F(5,4), F(4), F(W))):
        a,b = F(1,101),beta/n
        alpha = 1-beta
        g, s = F(1,n), n-t
        y = z*w**n
        r = z*w**t
        D = alpha+beta*r
        G = lambda v: v*(v-1)/(alpha+beta*v)
        P = x/D
        xp = a*(1-x)+b*(1-y*P)
        h,j = P-1,w-1
        Q,R = (x-1)**2/x, (r-1)**2/D
        T = w**s-1-s*j
        assert 0 <= T <= n**2*max(1,W**(n-2))*j**2/2
        assert G(r) >= -1/(4*alpha)
        if r<=1 and z<=1:
            assert abs(r-z) <= n*abs(j)
        assert (G(r)-G(z))*j >= -n*j**2/alpha
        E0 = alpha*R+G(r)*T+s*(G(r)-G(z))*j
        assert E0 >= alpha*R-B*j**2
        assert h*h <= 2*X*Q/alpha**2+2*beta**2*R/alpha
        assert c*j*(h-j) <= c*(h*h-j*j)/2
        for Bt in ((F(-13),F(17)) if t==0 else ((w**t-1)/t,)):
            raw = (1-1/x)*xp/b+(y-D)*h+beta*s*(G(z)-z*Bt)*j
            assert raw == -(1+a/b)*Q-beta*(E0+s*z*Bt*j)
            counts["small_saturation_identity"] += 1
        if beta <= beta0:
            assert beta*c*X/alpha**2<=F(1,2) and c*beta**2<alpha**2
            # B_t*j is nonnegative, even for the logarithmic t=0 case.
            upper = -(1+a/b)*Q-beta*E0+beta*c*j*(h-j)
            assert (upper == 0) if (x==r==w==1) else (upper<0)
            counts["small_saturation_sign"] += 1


def test_fast(n,t):
    p,d,g = F(t,n), F(n-t,n), F(1,n)
    for beta,Y,q0,v0 in product((F(1,7),F(9,10),F(1)),
              (F(1,4),F(1),F(2)), (F(1,4),F(1),F(3,2)), (F(1,2),F(1),F(5,4))):
        alpha = 1-beta
        x = alpha+beta*Y
        A,B = alpha/x,beta*Y/x
        assert A+B == 1
        q,v = q0**n, v0**n
        y,z = Y*q,Y*v
        r0 = q0**t*v0**(n-t)
        r1 = v0**(n-t)
        D,D1 = A+B*r0, A+B*r1
        w = q0/v0
        j,h = w-1,1/D-1
        assert h == x/(alpha+beta*Y*r0)-1
        fixed = (q0-1)*h + B*(r1-1)*v0*j/D1
        neg = B*((r0-r1)*(q0-1)/D + (r1-1)*(v0-1))/D1
        assert fixed == -neg and neg>=0
        assert (r0-v)*j>=0
        assert j*(h-j) <= (B/D)**2*(v-1)**2/2-j**2/2
        assert (fixed==0 and j==0) == (q==v==1)
        for a,b in ((F(0),F(1,101)),(F(1,14),F(1,11))):
            xp = a*(1-x)+b*(1-y/D)
            assert xp == -(a+b/beta)*(x-1)+b*(Y-y/D)
        # Young's inequality used for the mixed terms, including a >> b.
        for a,b in ((F(0),F(1,800000)),(F(1,14),F(1,800000)),(F(9,10),F(1,7))):
            rate = a+b/beta
            kappa,c0,K = F(121),F(7),F(11)
            xi,rho = abs(x-1),abs(y-Y)+abs(z-Y)
            assert b<=rate<=2
            mixed = (c0*rate+2*kappa*b*K)*xi*rho
            assert mixed<=kappa*rate*xi**2+(c0*c0*rate/(2*kappa)+2*kappa*b*b*K*K/rate)*rho*rho
            counts["mixed_absorption"] += 1
        counts["fast_differentiations"] += 1
        # Verify the explicit matrix in the alternative local argument.
        u,m,l,r = -beta*p, -beta*d, g, -g
        det,tr = u*r-m*l,u+r
        k,o,f = r*r+l*l+det,-r*m-l*u,m*m+u*u+det
        assert det==beta*g and tr<0 and k>0 and k*f>o*o
        assert 2*(u*k+l*o)==2*(m*o+r*f)==2*det*tr
        assert u*o+l*f+k*m+o*r==0
        counts["local_matrix"] += 1


def test_boundary(n,t):
    p,d,g,s = F(t,n), F(n-t,n), F(1,n), n-t
    for a,b,wstar,w,P in product((F(0),F(1,13)), (F(1,1000),F(1,4)),
            (F(1,4),F(1),F(3)), (F(1,3),F(1),F(7)), (F(1,2),F(1),F(3))):
        x = (a+b)/(a+b*wstar**s)
        xp = a+b-(a+b*w**s)*x
        qp = xp/x
        j,h = w-1,P-1
        lp = g*(P-w)
        sp = s*w**s*lp
        qpp = -(a+b)*qp/x-b*sp
        derivative0 = h*(qp-p*h-d*j)+d*j*lp/g
        assert derivative0==h*qp-p*h*h-d*j*j
        for U,V in product((F(0),F(1)),repeat=2):
            # Affine identity in U=log(w), V=log(wstar).
            phi = w-1+(a+b)*U/(g*x)
            phistar = wstar-1+(a+b)*V/(g*x)
            derivative = derivative0-(lp*qp+U*qpp+b*sp*U)/g-phistar*qp
            assert derivative == (phi-phistar)*qp-p*h*h-d*j*j
            counts["boundary_identity"] += 1
        assert (w-wstar)*qp<=0
        c1,c2,c3 = a+b+g+p,(a+b)*g+a*p+b+g,g*(a+b)
        assert c1*c2 > c3 > 0
        counts["boundary_hurwitz"] += 1


for n,t in ((2,0),(3,1),(5,0),(5,3),(8,2),(8,6),(14,0),(14,11)):
    test_barrier(n,t)
    test_small_saturation(n,t)
    test_fast(n,t)
    test_boundary(n,t)

for name in sorted(counts):
    print(name,counts[name])
print('Exact sampled algebra passed. No trajectory or universal-inequality certification.')
