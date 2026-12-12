"""Exact substitutions for COMPACT.md. Run python3 -I -B compact.py."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def cubic():
    count = 0
    for a, b, beta, gamma, p, t in product(
        [F(1, 100), F(2, 7), F(1)], [F(1, 100), F(1)],
        [F(0), F(1, 2), F(1)], [F(1, 10), F(1)],
        [F(0), F(1, 2), F(1)], [F(-2), F(0), F(1), F(3)]
    ):
        c1 = a+b+gamma+p*beta
        c2 = (a+b)*gamma+a*p*beta+b+beta*gamma
        c3 = gamma*(a*beta+b)
        # Jacobian in (x+b*y, y, z).
        det = (t+a)*((t+b+p*beta)*(t+gamma)+gamma*beta*(1-p))-(a-1)*b*(t+gamma)
        assert det == t**3+c1*t**2+c2*t+c3
        assert min(c1, c2, c3, c1*c2-c3) > 0
        count += 1
    print(count, "rational characteristic-polynomial substitutions")


def boundary():
    # At beta=1 set w=(y/z)^gamma and use integer s=(1-p)/gamma.
    # Lw, Lstar stand for the log values in linear cancellations.
    count = 0
    grid = [F(1, 4), F(1), F(3)]
    for a, b, p, s, w, star, P, Lw, Lstar in product(
        [F(1, 100), F(2, 7), F(3, 4)], [F(1, 100), F(1)],
        [F(0), F(1, 3), F(9, 10)], [1, 2, 7], grid, grid, grid,
        [F(-3, 2), F(0), F(4)], [F(-1), F(2)]
    ):
        d = 1-p
        gamma = d/s
        x = (a+b)/(a+b*star**s)
        assert 0 < x < 1+b/a
        h, j = P-1, w-1
        dx = a+b-a*x-b*w**s*x
        dw = gamma*w*(P-w)
        dq = dx/x
        assert dq == b*(star**s-w**s) and dq*(w-star) <= 0
        ddx = -(a+b*w**s)*dx-b*s*w**(s-1)*dw*x
        ddq = ddx/x-dq**2
        dp = P*(dq-p*h-d*j)
        daux = s*w**(s-1)*dw*Lw+w**s*dw/w-w**(s-1)*dw
        phi = j+(a+b)*Lw/(gamma*x)
        base = star-1+(a+b)*Lstar/(gamma*x)
        rate = ((1-1/P)*dp+d/gamma*(1-1/w)*dw
                -(dw*dq/w+Lw*ddq+b*daux)/gamma-base*dq)
        assert rate == (phi-base)*dq-p*h*h-d*j*j
        count += 1
    print(count, "rational boundary derivative substitutions with formal log values")


if __name__ == "__main__":
    cubic()
    boundary()
