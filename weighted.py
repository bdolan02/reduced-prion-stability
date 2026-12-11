"""Rational verification of selected instances in Section 4 of NOTE.md.

Write p=m/N, gamma=d/N and w=h**d. Even irrational powers in the
general proof become rational on this grid. At u=0, log(w) is treated
as an indeterminate, so we check the affine identity at two values.
Finite checks supplement the proof and do not establish a general sign.
"""
from collections import Counter
from fractions import Fraction as R
from itertools import product


def check_case(N, m, d, h, z, x, alpha, counts):
    theta, p, gamma = R(N-m-d, N), R(m, N), R(d, N)
    s, t, ell = (1-p)/gamma, p/gamma, theta/gamma
    u = t - ell
    v = -u
    if v > 1 and s < max(v*(v+1)/2, 2*v - 1/v):
        return
    # Test equality in the rate constraint.
    a, b = theta/3, theta*2/3
    beta = 1-alpha
    y, w, r = z*h**N, h**d, z*h**m
    ws, wl, wu = h**(N-m), h**(N-m-d), h**(2*m+d-N)
    D = alpha+beta*r
    P = x/D
    gap = 1-ws+s*wl*(w-1)
    assert gap >= 0 and (gap == 0) == (w == 1)

    for token in (R(0), R(1)):
        B = (wu-1)/u if u else token
        E = (r-1)*(y/D-1)+s*wl*(z*B-z+1)*(w-1)
        Q = wu*(ws-1)-s*(w-1)+s*B*(w-1)
        assert E == alpha*ws*(r-1)**2/D + gap + z*wl*Q
        if u:
            assert Q >= 0 and E >= 0 and (E == 0) == (y == z == 1)
        if 0 < v <= 1:
            T1 = ws*wu - 1 - (1+t)*(w-1)
            T2 = w*wu - 1 - (1-v)*(w-1)
            assert Q == T1 + (s/v-1)*(1-wu)*(w-1) - T2
        if v > 1:
            second = t*(t+1)*ws-s*(v-1)*w+(s-v)*(v+1)
            first = ws*wu - 1 - (v-1/v)*(w-1) + (1-w*wu)/v
            assert (second if w <= 1 else first) >= 0
        # L(x) is also a formal variable. L(x)+L(1/x)=(x-1)^2/x.
        for L in (R(0), R(1)):
            xp = a*(1-x)+b*(1-y*P)
            actual = ((1-1/x)*xp/b + (y-D-theta*L/b)*(P-1)
                      + beta*s*wl*(z-1-z*B)*(w-1))
            predicted = -((a+b)*(x-1)**2/x+theta*L*(P-1))/b - beta*E
            assert actual == predicted
    key = 'u=0' if not u else 'u>0' if u > 0 else '-1<=u<0' if v <= 1 else 'u<-1'
    counts[key] += 1


def main():
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    counts = Counter()
    grid = tuple(map(R, ('1/5', '1/2', '1', '5/4', '4')))
    alphas = (R(1, 20), R(1, 2), R(19, 20))
    for N in range(2, 11):
        for m, d in product(range(N-1), range(1, N)):
            if m+d < N:
                for h, z, x, alpha in product(grid, grid, grid, alphas):
                    check_case(N, m, d, h, z, x, alpha, counts)
    print('Exact weighted checks passed', dict(counts), 'total', sum(counts.values()))
    print('At u=0 the two log(w) coefficients are checked without a sign claim.')


if __name__ == '__main__':
    main()
