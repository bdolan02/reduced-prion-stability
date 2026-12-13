"""Exact constants for the proportional bound. Standard library only."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Enable assertions")

# The three expressions are affine in each variable separately.
def diagonal(lam, M):
    eta = (5 + 3*lam)/8
    return eta*M, eta*M - lam, F(1,200)*(3*lam+1)


d = [diagonal(l,M) for l,M in product((F(0),F(1)), (F('.99'),F('1.01')))]
minimum = min(t[0] for t in d)
lo,hi = min(t[1] for t in d),max(t[1] for t in d)
assert minimum == F('.61875')
assert lo == -F('.01') and hi == F('.63125')
assert max(t[2] for t in d) == F('.02')
print("minimum eta M, range of eta M - lambda",minimum,lo,hi)
m = F(13,28)
assert F('1.03')/4 < F('.26')
assert F(1,4) <= F('.26')
assert m*(1+2*lo) >= F('.45') and m*(minimum+lo) >= F('.28')
assert m*(1-hi) >= F('.17') and m*(minimum-hi*F('.26')) >= F('.21')
h = F('.0051')
assert h*F('.75') < F('.005')
assert F('2.1')*h < F('.011')
assert F('1.1')*h*F('2.1')*3 < F('.04')
assert F('.45')-F('.25')-F('.075')-F('.001') >= F('.12')
assert F('.17')-F('.075')-F('.001') == F('.094')
assert 1-F(1,28)-F('.04')-F('.001') > F('.92')
for case,available,cost,scale in (
    ("opposite", ('.12','.28'),('.053','.26'),(2,10)),
    ("same or zero", ('.094','.21'),('.027','.053'),(1,2))
):
    limited = (5*h*scale[0]+28*h*h*F('1.2'),5*h*scale[1]+56*h*h)
    assert all(x<=F(y) for x,y in zip(limited,cost))
    final = [F(a)-max(F('.04'),F(k),F('.001')) for a,k in zip(available,cost)]
    assert final[0]>=F('.05') and final[1]>=F('.02')
    print(case, "limited residual", *limited, "remaining U and V1", *final)
assert F('.92')-F('.12') == F('.8')
# Old obstruction states A and B at p=0, beta=1/2, a=b=1/n.
# State A has exact drift 200/n. In B we drop the positive V1 term.
for n in (600,1000,100000):
    b = F(1,n)
    C = G = F(-3,8)
    r = 1+C-F(3,4)-b*G
    assert r == (3*b-1)/8
    lower = n*r*r/2+F('.8')*G*G
    assert lower > 0 and 200*b == n*(20*b)**2/2
    print("n",n,"A exact",200*b,"B rational lower bound",lower)
