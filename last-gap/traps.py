"""Rational verification of four normalized trapping levels. Python standard library only."""
from fractions import Fraction as Q

if not __debug__:
    raise SystemExit("enable assertions")


def exp_pair(x):
    """Taylor through degree 42, geometric tail after the next term."""
    assert 0 < x <= 6
    a = s = Q(1)
    for j in range(1, 43):
        a *= x/j
        s += a
    return s, s+a*x/43/(1-x/44)


def floor6(x):
    assert x > 0
    u, v = divmod((10**6*x)//1, 10**6)
    return str(u) + '.' + str(v).zfill(6)


# Endpoints of 40000 gamma, then l, P, J, i, o, k_plus, L. The slow-term factor is 4.
DATA = (
    '100 200 .655 .28 5.7 .985 1.015 17.3 14.9',
    '200 400 .700 .37 5.3 .973 1.027 14.5 12.6',
    '400 800 .760 .47 4.8 .951 1.050 10.2 10.1',
    '800 2000 .855 .59 4 .899 1.108 6.1 6.5',
)

a, b = Q(1, 16384), Q(1, 8404992)
alpha, beta = Q(257, 513), Q(256, 513)
B = b/beta
A, Xi = a+B, 2*alpha
assert A*(Xi-1)/(Xi-alpha) == B
assert alpha < Q('.501') and A < Q('.000062') and B < Q('.00000025')
assert A-B > Q('.000061') and B*(exp_pair(Q(6))[1]-7) < Q('.0001')


def verify(text):
    left, right, w, P, J, i, o, k, level = map(Q, text.split())
    g, h = left/40000, right/40000
    R = w-alpha
    T = A*(1-w)/R
    kl = 1/(Xi-alpha+alpha*P)
    assert 0 < g < h and 0 < P < 1 and 0 < J <= 6 and w < 1
    assert R > alpha*P and w-Q('.501')*(1+P) > 0
    assert (1+P)/(4*w) < i < 1-h*J/2
    assert exp_pair(h*J)[1] < 1+o*h*J
    assert exp_pair(alpha*P*k)[0]*(R-alpha*P) > R
    EJ = exp_pair(J)[1]
    inward = A*(1-w)-B*((R+alpha*P)*EJ-R)
    assert inward > 0

    # Distinct Schur complements for the two faces.
    c0 = i/2-(A+T)/(8*g)
    cj = c0-h*k*k/64
    cq = cj/c0
    assert c0 > 0 and min(cj*J*J, cq*P*P/h) > level > 0

    # Negative derivative in (|d0|, |Y|, |q|) with off-diagonal entries -C_i/2.
    N = B*(EJ-1)/(J*g)
    U = B*alpha*EJ/R
    L1 = i*(i-(1+P)/(4*w))
    L2 = kl*(g/4-B*alpha*EJ-alpha*(T+B))
    C1 = max(o+(A+T)/g, 4*N)
    C2 = max((A+T)/g, 1/(4*w)+4*N)
    C3 = h*o*k/4 + U*C2
    C4 = 4*U
    p1, p2 = L1-C1*C1/16, L2-C4*C4/16
    det = 4*L1*L2-C1*C1*L2/4-C3*C3-C4*C4*L1/4-C1*C3*C4/4
    assert det == 4*p1*p2-(C3+C1*C4/8)**2
    assert min(p1,p2,det) > 0
    print(left, right, level, *(floor6(v) for v in (10**6*inward,cj*J*J,cq*P*P/h,p1,p2,det)))
    return left, right


if __name__ == '__main__':
    print('left right L | lower bounds for 1e6*inward, j face, q face, p1, p2, det')
    prev = 100
    for text in DATA:
        a0, b0 = verify(text)
        assert prev == a0
        prev = b0
    assert prev == 2000
    print('PASS four traps, closed parameter bands and common entry constants')
