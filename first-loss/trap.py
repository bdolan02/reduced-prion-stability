"""Exact scalar checks for the moving equilibrium trap in TRAP.md."""
from fractions import Fraction as Q


def exp_hi(x):
    assert 0 <= x <= 7
    t = s = Q(1)
    for i in range(1, 41):
        t *= x/i
        s += t
    return s + t*x/41/(1-x/42)


a = Q(1, 16384)
b = Q(1, 8404992)
alpha = Q(257, 513)
beta = 1-alpha
X = 2*alpha
B = b/beta
A = a+B
gd = Q(1, 131328)
gu = Q('.000829')
rows = [
    # gamma min,max,x min,max |q|,max |j|,weight,level,exp(U) cap,j at max
    (gd, gu, '.99', '.06', '1.7', '64', '1.15', '3.86', '1.365'),
    (Q('.0004'), gu, '.73', '.125', '5.4', '6', '13.1', '95', '5.02'),
    (Q('.00075'), gu, '.63', '.14', '6.15', '10', '17.4', '140', '5.73'),
]


def check(row):
    g, h, l, P, J, r, L, M, J0 = map(Q, row)
    assert gd <= g <= h <= gu
    R = l-alpha
    T = A*(1-l)/R
    assert R > alpha*P and P < 1 and J > 0 and r > 0 and R < beta
    assert A*(X-1)/(X-alpha) == B
    k = 1/(X-alpha+alpha*P)
    K = 1/(R-alpha*P)
    e = exp_hi(J)
    N = B*(e-1)/J
    U = B*alpha*e/R
    i, o = Q('.994'), Q('1.006')
    assert exp_hi(h*J) < o and i*o < 1
    assert (a+b) == a*X
    assert A*(1-l) > B*((R+alpha*P)*e-R), 'left'
    # lower bound on W in the box
    assert 2*alpha/X == 1
    # H >= 2 alpha q^2 / X by the v derivative bound
    c = i/2-(A+T)/(2*r*g)-h*(K/4)**2/(4*Q('.2'))
    assert c > 0
    assert c*J**2 > L, ('j',c*J**2)
    assert Q('.8')*P**2 > L*h, 'q'
    # upper bound on W at a maximum of u
    x0 = 1-(M-1)/513-b*M
    T0 = A*(1-x0)/(x0-alpha)
    assert l < x0 < 1 and B <= T0
    assert M*beta/(x0-alpha) < exp_lo(J0)
    assert 1+J0 > (X-alpha)/beta and J0 < J
    w = o*J0**2/2 + (B*J0+B*(exp_hi(J0)-1-J0)+r*T0**2/(2*(A-B)))/g
    assert w < L, ('initial',w)
    # lower bound on -W' after writing Y=gamma*j, d0=t+N(j)*j
    D = (1+P)/l
    assert i > D/4
    L1 = i*(i-D/4)
    L2 = k*(g/4-B*alpha*e-alpha*(T+B))
    C1 = max(o+(A+T)/g,r*N/g)
    C2 = max((A+T)/g,1/(4*l)+r*N/g)
    C3 = h*o*K/4+U*C2
    C4 = r*U
    assert L2 > 0, ('kq', L2)
    # Complete the square in d0 and then q.
    l1 = L1-C1**2/(4*r)
    l2 = L2-C4**2/(4*r)
    c3 = C3+C1*C4/(2*r)
    assert l1 > 0 and l2 > 0 and 4*l1*l2 > c3**2, ('deriv',l1,l2,c3)
    print('ok', *row)


def exp_lo(x):
    # positive Taylor lower bound
    assert 0 <= x <= 7
    t = s = Q(1)
    for i in range(1, 41):
        t *= x/i
        s += t
    return s


class Polynomial(dict):
    """Small rational polynomial ring for two expansion checks."""
    def __add__(self, other):
        total = Polynomial(self)
        for k, v in as_poly(other).items():
            total[k] = total.get(k, 0) + v
            if not total[k]:
                del total[k]
        return total

    __radd__ = __add__

    def __mul__(self, other):
        total = Polynomial()
        for k, v in self.items():
            for a1, b1 in as_poly(other).items():
                total = total + Polynomial({tuple(sorted(k+a1)): v*b1})
        return total

    __rmul__ = __mul__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other


def as_poly(value):
    if isinstance(value, Polynomial):
        return value
    return Polynomial({(): Q(value)}) if value else Polynomial()


def algebra():
    symbols = [Polynomial({(i,): Q(1)}) for i in range(17)]
    Y, t, q, F, N, U, m, l, n, c, R, E, k, rho, I, Z, r = symbols
    # t=theta, c=(A-theta)/gamma, E=eta/beta, I=1/x, Z=1/D.
    f = F*Y
    d0 = t+N*Y
    d = d0+U*q
    w = Q(1, 4)
    # Minus the derivative of the quadratic, by the three gradient terms.
    loss = ((1+n)*Y+t+E*q)*(q+f)-(q+w*Y)*(l*f+m*d)+(c*Y+R*t)*d
    C = c-w*m
    squares = ((1+n-w*l)*F+C*N)*Y*Y+R*t*t+(E-m*U)*q*q
    cross = ((F+C+R*N)*Y*t+(1-l*F+n-m*N+E*F+C*U)*Y*q+(1-m+R*U)*t*q)
    assert loss == squares+cross
    # Derivative of (2) after differentiating the integrals by hand.
    eta = E*beta
    rate = (q*f+rho*k*d-(f+d0)*(q+f)-c*Y*d
            -eta*k*(q+f)+w*Y*(Z*f+I*d)-r*t*d)
    # Use Delta*k*q = q-rho*k and B*alpha*exp(j) = rho*U.
    C0 = c-w*I
    claim = (F*(F-w*Z)*Y*Y+(F+C0-r*N)*Y*d0+r*d0*d0
             + k*q*(eta-rho*U)+(q-rho*k)*d0
             + eta*F*k*Y+U*((C0-r*N)*Y+r*d0)*q)
    assert -rate == claim
    print('ok derivative expansions')


def quadratic():
    # Tiny constant-coefficient quadratic in (j,q,theta).
    # Compare exact nonlinear coefficient ranges with the displayed bounds.
    r = 64
    P = Q('.0001')
    J = Q('.001')
    T = Q('.000000006')
    R0, R1 = beta*A/(A+T), beta*A/(A-T)
    X0, X1 = R0+alpha, R1+alpha
    assert R0 > alpha*P
    m0, m1 = (1-P)*R0/(X1*beta), (1+P)*R1/(X0*beta)
    l0 = (1-P)*(R0-alpha*P)/(X1*beta)
    l1 = (1+P)*(R1+alpha*P)/(X0*beta)
    E = exp_hi(J)
    F = exp_hi(gu*J)
    q = B/gd
    U = B*alpha*E/R0
    c0, c1 = -m1/4, (A+T)/gd
    r0, r1 = r*(1-T/A), r*(1+T/A)
    assert c1 > -c0 and l1 > 1 > l0 and m1 > 1 > m0
    yy = (1-l1/4)/F+c0*q*E
    tt = r0
    pp = gd/(4*beta)-m1*U
    yt = F+c1+r1*q*E
    yp = max(l1*F-1,1-l0/F) + q*max(m1*E-1,1-m0/E) + gu*F/(4*beta)+c1*U
    pt = max(m1-1,1-m0)+r1*U
    assert yy > Q('.74') and tt > 63 and pp > Q('.0000035')
    assert yt < 12 and yp < Q('.0009') and pt < Q('.0003')
    aa = Q('.74')-Q(12**2, 4*63)
    bb = Q('.0000035')-Q('.0003')**2/(4*63)
    cc = Q('.0009')+12*Q('.0003')/(2*63)
    assert aa > 0 and bb > 0 and 4*aa*bb > cc**2
    assert Q(1, 2)-A/(r*gd)-gu*(1/(4*beta))**2/2 > Q('.2')
    assert min(Q('.2')*gd*J**2, P**2/2, r*T**2/(4*A)) > Q('1e-12')
    print('ok quadratic')


def sections():
    g, h, l, P, J, r, L, M, J0 = map(Q, rows[2])
    R = l-alpha
    T = A*(1-l)/R
    assert alpha*(1+Q(33,128)) > l
    assert exp_hi(Q('1.35')) < beta/R
    psi = r*A*(beta/R-1-Q('1.35'))
    assert psi > r*B**2/(2*(A-B))
    for j, theta in [(Q('5.62'), B), (Q('5.35'), T)]:
        assert j < J
        assert Q('.503')*j*j+(theta*j+B*(exp_hi(j)-1-j)+psi)/g < L
    assert M*beta/(alpha*Q(33,128)) > exp_hi(Q('5.62'))
    # Rising x_chart = -1.
    low = alpha*(1+Q(94,128))
    p = Q('.05')
    j = Q('4.86')
    assert low > l and p < P and j < J
    assert 94*exp_lo(j+1) > 32768
    assert (low-alpha-alpha*p)/X > Q('.34')
    T1 = A*(1-low)/(low-alpha)
    assert T1 > B
    cost = p*p/Q('.68') + B*j + B*(exp_hi(j)-1-j) + r*T1*T1/(2*(A-B))
    assert Q('.503')*j*j+cost/g < L
    assert 116+p*(128+116) > 128
    print('ok sections')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('assertions required')
    assert exp_hi(Q('1.35')) < Q('3.86')
    assert exp_hi(Q('4.55')) < 95 and exp_lo(Q('5.55')) > 257
    algebra()
    quadratic()
    sections()
    assert exp_lo(Q('.004')) > (X-alpha)/beta
    assert (Q('1.35')-Q('.004'))*(1-gu) > 1
    assert 257 > exp_hi(Q('2.35'))
    for row in rows:
        check(row)
