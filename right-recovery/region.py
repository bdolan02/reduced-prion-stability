"""Check the constants and the six saturation intervals in REGION.md using rationals."""
from fractions import Fraction as F
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit('enable assertions')

xi = F(513,512)
M = 2*xi
ell0 = F(2**23,30)
low = F(1,100)
lines = []
t = F(1,8404992)
assert t < F(1,2**23) and F(1,16384)+t < F(514,2**23)
assert F(1,16384)/t > 512 and low < F(256,513) < F(1,2)

# Very small beta. Use the bound of UNIFORM_RATES section 2 with the actual maximum of w.
assert xi/(1-low) < F('1.013')
assert 400*(2+F('1.013')**18/4) < 1000
assert 4*low*2001*xi < 513 and 1-low-2*2001*low**2 > 0
lines.append('PASS example strictly inside the rate bounds and weak saturation through 1/100')

# Crude uniform caps followed by the sharper filter estimate.
def nmax(l,h,s):
    return (1+F(1,512)/l)*(xi/(1-h))**s

for i in range(1,17):
    l,h = F(i,100), F(i+1,100)
    n = nmax(l,h,20)
    assert n/(1+l*(n-1)) < 6
assert F(17,100)*6 > 1
assert nmax(low,F(1,5),20) < 120
assert nmax(low,F(1,2),8) < 390
assert nmax(low,F(1,3),8) < 120
for l,h,level,q,limit,ps in [
    (F(1,5),F(1,3),15,F('4.53'),120,['1.41','1.26','1.19']),
    (F(1,3),F(15,32),12,F('5.68'),390,['1.37','1.24','1.17']),
    (F(15,32),F(1,2),6,F('6.02'),390,['1.26','1.17','1.12'])]:
    assert 3*xi < 1+l*(level-1)
    assert (q/3)**8 > nmax(l,h,8)
    for i,p in enumerate(map(F,ps)):
        u,v = 8+4*i,12+4*i
        assert p**u > level and 3*p < q
        assert (4*q**3/(27*(q-p)**2))**v < limit
assert M/(20*(M-1)) == F(1,10)-F(1,5140)
assert (F('2.005')/M)**5140 > 9
assert M/(16*(M-1)) < 1
assert (F(1,9)*2**10) > 1
assert M**16 < 2**17
g = (M-1)/(M+1)
assert 2*sum(g**(2*i+1)/(2*i+1) for i in range(5))/(M-1) > F('.692')
lines.append('PASS state caps x <= 6, z <= 390, z <= 120 if beta <= 1/3, history')

# Decay estimates in both signs of the slow deviation.
assert (19*F('.9')-10*F('.692'))*390 < F('.03')*ell0/2
for xmax,amin in [(6,F(4,5)),(5,F(1,2))]:
    assert (2500*xmax**2)*(xi**2/F('.55')+F('.9')**2/4) < amin*ell0
assert F(513,1)/xi-4-500 == 8 and 513*F('.1')-4-4 > 43
assert 4*F('.25') == 1 and (513*F('.1')*4-4-4)*F('.75')**2 > 110
assert F('.9')**2/16 < F('.051')
costs = [F('.3')*xi+F('.55')*F('.09'),
         F('.09')*514/(4*180)+F('.3')+F('.55')*F('.09'),
         F(1,4)/(F(513,180)-F('1.10'))+F(1,30)+F('1.10')/900,
         F(514**2,2000*900)+xi/30+F('.55')/900]
assert max(costs)+F('.051') < F('.465')
assert F(1,2)-F('.465') == F('.035')
assert F('.3')*20*390 < F('.02')*ell0/2
lines.append('PASS completion of squares and four slow-deviation cases')

# Change of incidence exponent.
assert F(20,7) < 3 and M**2+M+1+1/(M-1) < 20
small = xi/F('.95')
assert (small**20-1)/(small-1) < 40
for beta0,coef in [(low, F(20)/(F('.98')*F('.95')*ell0)),
                    (F('.05'),F(20)/(F('.98')*F('.1')*ell0/2))]:
    assert coef*2*(1+xi/30)**2 < F('.035')*2*beta0
    assert 2*coef < 8
assert 1+F(2,1)*xi/30 < F('1.07')
assert F('.3')+F(5,30) < F('.47')
assert 6*(1+F('.47')/4)+390*F('.8')/4 < 100 < 110
for inv,maximum in [(F(280),6),(F(783),3)]:
    assert F('.98')*F('.02')*2*ell0/(4*inv) > F('1.07')*(maximum-1)+F('.75')+F('.6')
assert F(20)*783/(4*F('.98')*2*ell0) < 8
assert 1+xi*F('.3') < F('1.35')
assert F('.98')*F('.02')*2*(2*low)*ell0/2/4 > F('1.35')
assert F('.98')**(-20) < 1+25*F('.02')
cost = 25/(2*F('.98')*ell0)
assert 6*cost < F('.00028')
assert F('.00028')*2*F('1.07')**2 < F('.035')*2*low
assert 1+180*F('1.5') == 271 and F('.00028')*2*271**2 < 43
assert 390*2*cost*2 < 43
assert F('1.07')+F('.6')*2 < F('2.3')
assert 2*F('2.3')**2*cost < F('.025')**2
assert F('1.07')+F('.6')*F('.3') < F('1.26')
assert 2*F('1.26')**2*cost < F('.00015')
assert (F('.00015')-low**2)*6/(1-F('.025')*6) < F('.035')*2*low
lines.append('PASS both signs of incidence correction including the small-beta ranges')


def root(a,order,precision):
    """Outward bounds by integer powers for a in [0,1]."""
    assert 0 <= a <= 1
    d = 1 << precision
    m,n = a.numerator*(d**order),a.denominator
    lo,hi = 0,d+1
    while hi-lo>1:
        q = (hi+lo)//2
        if n*q**order <= m:
            lo = q
        else:
            hi = q
    assert n*lo**order <= m < n*hi**order
    return F(lo,d),F(hi,d)


def upperlog(y):
    assert y >= 1
    h = (y-1)/(y+1)
    return 2*h*(1+h*h/(3*(1-h*h)))


def band(l,h,n,bits):
    top = min(6,1/l)
    points = [F(0),F(1,2),F(1),top]
    m = xi/(1-h)
    price = (m**20-1-20*(m-1))/(m-1)**2
    factor = F(2) if m <= 2 else F('2.005')
    table = []
    for a,b in zip(points,points[1:]):
        panels = int((b-a)*n)+1
        step = (b-a)/panels
        u = a
        for i in range(1,panels+1):
            v = a+i*step
            assert u < v <= top and l*u < 1
            if v <= F(1,2):
                y = 2*v
                c = 8*(1-2*u)/(7*(8-2*u))
                ia = 7*(8-y/8)/(8-y)
                xa = 7*root(y**6,7,bits)[1]/(2*(8-y))
            else:
                assert u >= F(1,2)
                c,ia,xa = 0,F(63,8)+upperlog(2*v),v
            j = 1-F(8,9)*l*u
            z = factor*root(j,10,bits)[0]-1
            assert z > 0
            cap = min(price,max(2**17,factor**20*j*j/z**2))
            if u < 1:
                q = (1-F('1.8')*l)*(1-u)/(2*(1-h*u))
            else:
                q = (1-F('1.8')*h)*(1-u)/(2*(1-l*u))
            loss = max(0,xi*v*ia/30+xa*q)
            gap = F('.93')-F('6.16')*c*(1-l*u)-cap*loss/((1-h)*ell0)
            table.append(gap)
            u = v
        assert u == b
    return len(table), min(table)


cuts = list(map(F,['.01','.45','.47','.48','.49','.498','.5']))
assert cuts[0] == low and cuts[-1] == F(1,2)
for density,precision in [(1024,26),(1433,33)]:
    total = 0
    for a,b in zip(cuts,cuts[1:]):
        assert a < b
        count,margin = band(a,b,density,precision)
        total += count
        floor = int(1000000*margin)
        assert F(3,1000) < F(floor,1000000) < margin
        lines.append(' '.join(map(str,['PASS',a,b,count,'rectangles, margin above',str(floor)+'/1000000'])))
    lines.append('PASS '+str(total)+' closed rectangles with '+str(precision)+'-bit root bounds')
data = ('\n'.join(lines)+'\n').encode()
if sys.argv[1:] == ['--check']:
    assert data == Path(__file__).with_name('region.txt').read_bytes()
elif sys.argv[1:]:
    raise SystemExit('only optional argument is --check')
sys.stdout.buffer.write(data)
