"""Sparse exact polynomial checks for TRAP.md and CONTACT.md.

Each variable is assigned a distinct prime. The product of the primes with
multiplicity identifies a monomial uniquely. All coefficients are integers.
No expression is evaluated at a sample of the state or parameters.
"""
if not __debug__:
    raise RuntimeError("Enable assertions")


class Poly:
    def __init__(self, data):
        self.coeff = {p:c for p,c in data.items() if c}

    @staticmethod
    def items(value):
        if isinstance(value, int):
            return ((1, value),)
        return value.coeff.items()

    def __add__(self, value):
        out = self.coeff.copy()
        for p,c in self.items(value):
            out[p] = out.get(p, 0)+c
        return Poly(out)

    __radd__ = __add__

    def __mul__(self, value):
        out = {}
        for p,c in self.coeff.items():
            for r,a in self.items(value):
                out[p*r] = out.get(p*r, 0)+c*a
        return Poly(out)

    __rmul__ = __mul__

    def __neg__(self):
        return self*(-1)

    def __sub__(self, value):
        return self + (-value)

    def __rsub__(self, value):
        return (-self) + value


def variables(n):
    primes = (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53)
    assert all(all(p%q for q in range(2,p)) for p in primes)
    assert len(set(primes)) == len(primes) >= n
    return [Poly({p:1}) for p in primes[:n]]


def equal(label, x, y):
    assert not (x-y).coeff, label
    print("PASS", label)


def normalized():
    # e = exp(j), w = rho + alpha, b = beta*B.
    e, rho, alpha, B, a, q = variables(6)
    w, beta, A = rho+alpha, 1-alpha, a+B
    wdot = a+beta*B-a*w-B*(rho+alpha*q)*e
    rho_times_d = A*(w-1)+rho*B*(e-1)+B*alpha*e*q
    equal("normalized w equation", wdot, -rho_times_d)

    # g=gamma, I=1/w, Z=1/D, B*alpha*exp(j)=rho*U.
    g,j,q,F,N,rho,k,U,I,Z,A,t,r = variables(13)
    Y = g*j
    f = F*Y
    d0 = t+N*Y
    d = d0+U*q
    jdot = -q-f
    tdot = -(A-t)*d
    kdot = Z*f+I*d
    Hdot = q*f+rho*k*d
    slowdot = -r*t*d
    direct = 4*(Hdot + f*jdot + tdot*j+t*jdot + N*Y*jdot + slowdot)
    direct += g*(kdot*j+k*jdot)
    CY = (4*(A-t)-g*I)*j   # 4*C0*Y
    intermediate = (4*(f+d0)+g*k)*(q+f)-(4*q+Z*Y)*f+(CY+4*r*t-4*rho*k)*d
    equal("negative derivative before expansion", -direct, intermediate)
    # Replace Delta*k*q by q-rho*k, valid also when q=0.
    expanded = F*(4*F-Z)*Y*Y + (4*(F-r*N)*Y+CY)*d0 + 4*r*d0*d0
    expanded += k*q*(g-4*rho*U)+4*(q-rho*k)*d0+g*F*k*Y
    expanded += U*q*(CY-4*r*N*Y+4*r*d0)
    equal("TRAP (3)", -direct, expanded)


def reverse():
    m,X,K,E,G,R = variables(6)
    D,P = 1+m*K, 1+m*X
    Dx = K-X
    DX = D*(m*X-1)+E*P
    H = X+m*E
    equal("H equation", DX+m*E*Dx, D*(m*H-1+(1-m*m)*E))
    DPu = P*(E-1)*Dx+X*DX
    equal("first energy identity", DPu, 2*m*X*X*D+K*(E-P)*P)
    equal("second energy identity", DPu+2*m*X*Dx, P*K*(E-1+m*X))
    # R=exp(gamma*(y-x)), R*m*y' = R-1. Compare D*m*T'.
    equal("coordinate identity", D*(R-1)-m*(R-1)*Dx, (R-1)*P)
    equal("velocity factor", D-m*Dx, P)
    Kprime = -K*G
    DDv = Kprime*D-DX-m*Kprime*Dx
    equal("acceleration", DDv, D*(1-m*X)-P*(E+K*G))


normalized()
reverse()
