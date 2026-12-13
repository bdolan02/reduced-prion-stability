"""Numerical replay in unscaled ODE coordinates, using only Python 3.9 Decimal.

Integrate V,W,Q,Y with Y=Q W**(1/gamma), Y'=(P-1)Y, P=V/(8192(1+512Q)).
At W=1 both the initial and final values of Y should agree with Q.
All computations are numerical, with no interval enclosures.
"""
from csv import DictReader
from decimal import Decimal as D, getcontext
from pathlib import Path
from sys import argv

getcontext().prec = 41
ONE = D(1)
ZERO = D(0)
TAU = ONE/8192
DELTA = ONE/16384
ORDER = 32


def product(v, w, n, start=0):
    return sum((v[j]*w[n-j] for j in range(start, n+1)), ZERO)


def step(state, g):
    V, W, Q, Y = ([s] for s in state)
    P = []
    div = ONE/(ONE+512*Q[0])
    for n in range(ORDER):
        # (1+512 Q) P = V/8192. Compute the current Taylor coefficient.
        P.append((TAU*V[n]-512*product(Q, P, n, 1))*div)
        py = product(P, Y, n)
        V.append(((ONE if n == 0 else ZERO)-DELTA*V[n]-py)/(n+1))
        W.append(g*(product(P, W, n)-product(W, W, n))/(n+1))
        Q.append((product(W, Q, n)-Q[n])/(n+1))
        Y.append((py-Y[n])/(n+1))
    return V, W, Q, Y


def poly(p, t):
    x = p[-1]
    for a in p[-2::-1]:
        x = x*t+a
    return x


def crossing(v, c, g, h):
    q = c.exp()
    start = (v, ONE, q, q)
    down = 0
    for k in range(int(2500/h)):
        series = step(start, g)
        stop = tuple(poly(p, h) for p in series)
        if start[1] >= 1 > stop[1]:
            down += 1
        if start[1] < 1 <= stop[1]:
            assert down == 1
            w = series[1]
            dw = [j*w[j] for j in range(1, len(w))]
            t = h*(1-start[1])/(stop[1]-start[1])
            for _ in range(7):
                t -= (poly(w, t)-1)/poly(dw, t)
            a, b, u, y = (poly(p, t) for p in series)
            assert 0 <= t <= h and poly(dw, t) > 0 and abs(b-1) < D("1e-37")
            return a, u.ln(), k*h+t, (y/u).ln()
        start = stop
    raise RuntimeError("upward crossing not found")


def inspect(v, c, g, h):
    # Central differences of the actual return map at fixed gamma.
    hv, hc = D("1e-8"), D("1e-9")
    plus, minus = crossing(v+hv, c, g, h), crossing(v-hv, c, g, h)
    a, b = ((plus[j]-minus[j])/(2*hv) for j in (0, 1))
    plus, minus = crossing(v, c+hc, g, h), crossing(v, c-hc, g, h)
    d, e = ((plus[j]-minus[j])/(2*hc) for j in (0, 1))
    det = a*e-b*d
    tr = a+e
    disc = (tr*tr-4*det).sqrt()
    print("Jacobian_V_logQ", a, d, b, e)
    print("multipliers", (tr+disc)/2, (tr-disc)/2)
    return a-1, d, b, e-1


def determinant(A):
    return sum(A[0][i]*(A[1][(i+1) % 3]*A[2][(i+2) % 3]
                        - A[1][(i+2) % 3]*A[2][(i+1) % 3]) for i in range(3))


def fold_check(v, c, g, h):
    """One augmented Newton correction with finite differences in a,c,G."""
    z = ((v-8192)/64, c, g*64000)
    delta = (D("1e-10"), D("1e-10"), D("1e-9"))
    memo = {}

    def sample(*shifts):
        key = [0]*3
        for i, j in shifts:
            key[i] += j
        if tuple(key) not in memo:
            a, b, G = (z[i]+delta[i]*key[i] for i in range(3))
            vv, cc, _, _ = crossing(8192+64*a, b, G/64000, h)
            memo[tuple(key)] = ((vv-8192)/64-a, cc-b)
        return memo[tuple(key)]

    def first(k, i):
        return (sample((i, 1))[k]-sample((i, -1))[k])/(2*delta[i])

    def second(k, i, j):
        if i == j:
            return (sample((i, 1))[k]-2*sample()[k]+sample((i, -1))[k])/delta[i]**2
        return sum(u*w*sample((i, u), (j, w))[k]
                   for u in (-1, 1) for w in (-1, 1))/(4*delta[i]*delta[j])

    a, b, e = (first(0, i) for i in range(3))
    p, q, f = (first(1, i) for i in range(3))
    detz = a*q-b*p
    third = [q*second(0, 0, i)+a*second(1, 1, i)
             - p*second(0, 1, i)-b*second(1, 0, i) for i in range(3)]
    A = [[a, b, e], [p, q, f], third]
    rhs = (*sample(), detz)
    det = determinant(A)
    print("augmented_determinant", det)
    correction = []
    for i in range(3):
        C = [r[:] for r in A]
        for j in range(3):
            C[j][i] = rhs[j]
        correction.append(determinant(C)/det)
    x, y, G = (z[i]-correction[i] for i in range(3))
    vv, cc, T, _ = crossing(8192+64*x, y, G/64000, h)
    print("corrected_V_logQ_Q_gamma_T", 8192+64*x, y, y.exp(), G/64000, T)
    print("corrected_V_logQ_residual", vv-(8192+64*x), cc-y)
    vr = (-b/a, ONE)
    wc = ONE/(1-(p/a)*vr[0])
    wl = (-wc*p/a, wc)
    fg = wl[0]*e+wl[1]*f
    q2 = sum(wl[k]*vr[i]*vr[j]*second(k, i, j)
             for k in (0, 1) for i in (0, 1) for j in (0, 1))
    print("w_dot_F_G", fg, "w_dot_F_zz_vv", q2, "d2_gamma_dc2", -q2/fg/64000)
    assert abs(vv-(8192+64*x)) < D("1e-21") and abs(cc-y) < D("1e-21")
    assert abs(det) > D("1e-4") and fg < 0 < q2


def main():
    h = D(argv[1]) if len(argv) > 1 else D(8)
    assert h in (4, 8)
    print("order", ORDER, "step", h, "precision", getcontext().prec)
    with Path("branch_2.csv").open() as f:
        records = list(DictReader(f))
    for row in records:
        if row["branch"] != "fold" and row["G"] not in ("80", "100"):
            continue
        v, c, g, T = (D(row[i]) for i in ("V", "logQ", "gamma", "T"))
        print("replay", row["branch"], "gamma", g)
        a, b, t, closure = crossing(v, c, g, h)
        print("residual_V_logQ_T_logYoverQ", a-v, b-c, t-T, closure)
        assert abs(a-v) < D("1e-10") and abs(b-c) < D("1e-11")
        assert abs(t-T) < D("1e-9") and abs(closure) < D("1e-20")
        p, q, r, s = inspect(v, c, g, h)
        if row["branch"] == "fold":
            fold_check(v, c, g, h)
            continue
        # One Newton correction of the binary64 result followed by replay.
        det = p*s-q*r
        v, c = v-((a-v)*s-(b-c)*q)/det, c-((b-c)*p-(a-v)*r)/det
        a, b, t, closure = crossing(v, c, g, h)
        print("corrected_V_Q_T", v, c.exp(), t)
        print("corrected_V_logQ_residual", a-v, b-c)
        assert abs(a-v) < D("1e-22") and abs(b-c) < D("1e-22")


if __name__ == "__main__":
    main()
