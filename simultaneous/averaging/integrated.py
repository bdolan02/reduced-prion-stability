"""Auxiliary checks for INTEGRATED.md. Use python3 -I -B integrated.py."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Assertions required")

helper = run_path(str(Path(__file__).resolve().with_name("quadratic.py")))
Poly = helper["Poly"]
exp_lower = helper["exp_lower"]
exp_upper = helper["exp_upper"]


def identities():
    # At an arbitrary point t of integration verify the expression for
    # the w derivative of F, including the integrated cross term.
    b, lam, y, D, d, s, w, j, h, H, k, p, g, D0, dw, I = map(
        Poly, "b lam y D d s w j h H k p gamma D0 dw I".split())
    rho = 1-p
    Y = y-1+lam*(D-1)
    Fw = (b*rho*d*Y+b*D*lam*rho*d
          +rho*rho*(d*d+D*d)*h-rho*D*d*g*(1+h))
    K = lam-1+2*lam*(D-1)-k*(1+p*s)
    adjusted = Fw-k*b*rho*d*(1+p*s)
    requested = rho*d*(b*(y+K)+rho*(D+d)*h-g*D*(1+h))
    assert not (adjusted-requested)
    # At the current endpoint, h/gamma = H+s-w. I stands for the
    # entire lag integral in (3), including rho h/b but before dropping
    # the favorable term. Recover the unadjusted integral of Fw times h.
    lag = b*b*I + k*b*rho*h*(s*d-w*dw)
    v = D*j
    bL = b*(lam*D+y)+p*d
    dv = b*(1+lam*(1-D-v)-y*(1+j))-d*(p*j+rho*h)
    dV = (v*dv+(b*D*Y+rho*D*d*h)*j
          +k*b*b*lam*(D0-1)*(H+s-w)+k*b*rho*w*dw*h+lag
          +k*b*(j*v+s*dv))
    claimed = (-D*(bL-b*k)*j*j-k*b*s*bL*j
               -k*b*b*(s*(y-1)+lam*s*(D-D0)+lam*(D0-1)*w)
               +b*b*(k*lam*(D0-1)*H+I))
    assert not (dV-claimed)
    # For the integral of d_t K_t, substitute the exact integrals
    # 2 int d_t^2=(dw+d) M and int d_t(1+p t)=p w M+q d.
    M, q, beta = map(Poly, ["M", "q", "beta"])
    raw = ((lam-1-2*lam*beta)*M+lam*(dw+d)*M-k*(p*w*M+q*d))
    rhs = M*(lam-1+lam*(dw+d-2*beta)-k*p*w)-k*q*d
    assert not (raw-rhs)
    print("Exact polynomial identities (3), (4) and adjusted integrand verified")


def constants():
    k, b, sig, beta = Q(1,8), Q(1,6), Q(1,200), Q(1,2)
    z, w = Q('1.51'), Q('.42')
    h = Q('1.02')
    # Section 1 uses the state bounds already checked in quadratic.py.
    helper["constants"]()
    assert sig*(Q(7,4)+Q('.49')) < Q('.012')
    assert exp_upper(Q('.012')) < h and Q(1)/h > Q('.98')
    assert Q('.755')*exp_upper(Q(1)) < Q('2.5')
    assert exp_upper(Q(1))**2 < 18 and exp_lower(Q('2.94')) > 18
    assert h*sig*b*Q('2.94')**2 < Q(1,7)
    assert k*(3*(b+Q(7,4))+z)/2 < Q(1,2)
    print("Integrated state and square estimates verified")
    # A coefficient of beta*B is recorded after division by beta.
    assert k*Q('.255')*h*sig*b/2 < Q('.001')
    assert Q('2.765') == z+Q('2.51')/2
    assert z*sig*Q('2.765')*beta < Q('.011')
    assert z*sig*Q('2.765') < Q('.021')
    assert sig*k*beta < Q('.001')
    assert k/beta == Q('.25') and 2*z-2-Q('.25') == Q('.77')
    assert z*Q('.77')*sig*max(10*beta**2,2*beta) < Q('.015')
    assert z*Q('.77')**2/(4*Q('.49')*12*Q('.85')) < Q('.045')
    neg = Q('.001')+max(Q('.011')+Q('.045'),Q('.021')+Q('.015'))
    print("Negative-ratio cost at most", neg)
    # Sections 4 and 5.
    e = exp_lower(Q(1))
    assert Q('2.72') > exp_upper(Q(1))
    assert Q('3.5')+beta/(2*e) < Q('3.7')
    assert 2*e**2/(e**2-1) < Q('2.32')
    assert 2*e/(e-1) < Q('3.2')
    assert h*sig*Q('3.7')*Q('2.32') < Q('.044')
    assert h*sig*Q('1.36')*Q('3.2') < Q('.023')
    assert h*sig*Q('2.72')*beta*4 < Q('.028')
    assert h*sig*Q('2.72')*max(beta*Q('4.16'),Q('2.72')) < Q('.038')
    assert h*sig < Q('.006')
    assert h*k*sig*Q('1.5') < Q('.001')
    assert 27/e**3 < Q('1.4') and 4/e**2 < 1
    assert 2*4*beta*(2+Q('1.4')) < 14
    assert Q(7,2)*(h*sig)**2*36 < Q('.004')
    assert 14*(h*sig)**2*7 < Q('.004')
    pos = Q('.001')+Q('.044')+Q('.001')+Q('.004')
    print("Nonnegative-ratio cost at most",pos)
    assert max(neg,pos) < Q('.06') and Q(1,16)-Q('.06') == Q(1,400)
    print("Retained integrated dissipation at least 1/400")


if __name__ == "__main__":
    identities()
    constants()
