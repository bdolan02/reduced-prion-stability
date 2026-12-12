"""Rational checks for EFFECTIVE.md. Run python3 -I -B effective.py."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def perturbation():
    # Formal values for the logarithms preserve their order and agree on ties.
    # All checks of the logarithmic cancellations are algebraic.
    count = 0
    changed = 0
    grid = [F(1, 2), F(1), F(3)]
    for a, b, beta, p, s, w, star, r in product(
        [F(1, 10), F(2, 7)], [F(1, 100), F(1)], [F(1, 4), F(99, 100), F(1)],
        [F(0), F(1, 2), F(4, 5)], [1, 2, 7], grid, grid, grid
    ):
        alpha, d = 1-beta, 1-p
        gamma = d/s
        x, y = (a+b)/(a+b*star**s), r*w**s
        D = alpha+beta*r
        P, sigma = x/D, beta*r/D
        h, j = P-1, w-1
        l = h-j
        dw = gamma*w*l
        dx = a+b-a*x-b*y*P
        dq = dx/x
        dp = dx/D-P*beta*r*(p*h+d*j)/D
        Q = (a+b)/x-a-b*w**s
        delta = dq-Q
        assert delta == -alpha*b*w**s*(x-1-h)/(beta*x)
        assert Q == b*(star**s-w**s)
        assert dp == P*(Q+delta-sigma*(p*l+j))
        dQ = -(a+b)*dx/x**2-b*s*w**(s-1)*dw
        for log_value in (lambda u: u-1, lambda u: 1-1/u):
            L, M = log_value(w), log_value(star)
            phi = j+(a+b)*L/(gamma*x)
            base = star-1+(a+b)*M/(gamma*x)
            dG = s*w**(s-1)*dw*L + w**s*(dw/w) - w**(s-1)*dw
            raw = ((1-1/P)*dp+d/gamma*(1-1/w)*dw
                   -(dw*Q/w+L*dQ+b*dG)/gamma-base*dq)
            # K times Q has this exact expression, including the diagonal.
            KQ = base-phi
            assert KQ*Q >= 0 and (Q or not KQ)
            correction = (1-sigma)*h*(p*l+j)
            assert raw == -p*h*h-d*j*j-KQ*Q+(l-KQ)*delta+correction
            assert abs(correction) <= 2*alpha/D*(l*l+j*j)
            assert -dp*L-h*dw/w == -gamma*l*(l+j)-P*L*(Q+delta-sigma*(p*l+j))
            changed += int(correction != 0)
            count += 1
    print(count, "rational checks of (3) and the correction derivative")
    print(changed, "with a nonzero saturation correction")


def budgets():
    count = 0
    for g, v, a, b, xi, zeta, l, j, Q in product(
        [F(1, 10), F(1, 2)], [F(1, 10), F(1, 2)], [F(1, 10), F(2, 7)],
        [F(1, 5), F(1)], *([[-1, 0, 1]]*5)
    ):
        n = xi+b*zeta
        assert b*b*(xi**2+zeta**2) <= 3*(xi**2+n*n)
        assert -xi**2-n*n+(1-a)*n*xi <= -(xi**2+n*n)*F(1, 2)
        T = v**(-2)
        C = (1+T)**2/(2*g)+3*T/2
        theta = v*g/(2*C)
        assert theta*g <= v*g
        assert ((1+T)*abs(l*j)+T*abs(Q*j)+T*j*j
                <= g*l*l/2+C*(j*j+Q*Q))
        count += 1
    print(count, "rational comparisons for the two square estimates")


if __name__ == "__main__":
    perturbation()
    budgets()
