"""Independent exact rational audit for Paper II. Only printed enclosures are used.
Run with Python 3.9+ and assertions enabled. Supply the phase study root.
No floating point arithmetic or numerical integration occurs here.
"""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
from math import gcd
from sys import argv
from re import findall, escape
if not __debug__:
    raise RuntimeError("enable assertions")
base = Path(argv[1]) / "results"

def read(file):
    data = (base / file).read_bytes()
    print(file, sha256(data).hexdigest())
    return data.decode()

def pair(s, name):
    intervals = findall(escape(name) + r" \[([0-9.\-]+), ([0-9.\-]+)\]", s)
    assert len(intervals) == 1
    x, y = map(F, intervals[0])
    assert x <= y
    return x, y

def decimal(x, digits=16):
    m = 10**digits
    f = x*m
    q = f.numerator // f.denominator
    r = -((-f.numerator) // f.denominator)
    return f"[{q // m}.{q%m:0{digits}d},{r // m}.{r%m:0{digits}d}]"

seed, aseed, space, charts = map(read, ["seed.out","aseed.out","spacing.out","charts.out"])
P, T = pair(seed, "period"), pair(aseed, "period")
assert P == tuple(map(F, ("1587.244755240196446150","1587.244755240196446151")))
assert T == tuple(map(F, ("1839.867154668168440649","1839.867154668168440650")))
for wide,label in ((P,"S tiles 397 period"),(T,"A tiles 460 period")):
    fine = pair(space,label)
    assert wide[0] < fine[0] <= fine[1] < wide[1]
    assert 0 < wide[0]
# All t in [0,P] lie in the first 397 four-unit panels. The last offset
# image t+252 lies before T, and the final panel extends to 1840.
assert 396*4 < P[0] < P[1] < 397*4
assert 459*4 < P[0]+252 < P[1]+252 < T[0] < T[1] < 460*4
for prefix in ["A upper y","S upper y"]:
    assert pair(charts,prefix)[1] < -8
speed = pair(charts, "A velocity")[1] / 128
assert 0 < speed < F(".025") < F(".055")
margin = pair(space,"complete turn w 252 lower")[0]
assert margin > F(".8195")
assert F(".8195")-2*F(".055") > F(".70")
# Lower polynomial of exp(x) for x>0 by nonnegativity of omitted terms.
assert 1+F(".70")+F(".70")**2/2+F(".70")**3/6 > 2
assert sum((F(6)**i)/j for i,j in enumerate([1,1,2,6,24,120,720,5040])) > 257
print("PASS clocks, strict period enclosures, cycle suprema, profile derivative and level")
# Residues r(k)=kP-q(k)T over independent P,T intervals. Verify all
# integer floors and order. For each gap bound the joint linear form
# (k1-k0)*P+(q0-q1+[wrap])*T, keeping common period errors correlated.
def term(i, box):
    return (i*box[0], i*box[1]) if i>=0 else (i*box[1], i*box[0])

def form(a,b):
    return tuple(x+y for x,y in zip(term(a,P),term(b,T)))

def gap(n):
    multiples = []
    for k in range(n):
        q = (k*P[0])//T[1]
        assert q == (k*P[1])//T[0]
        lo,hi = form(k,-q)
        assert 0 <= lo <= hi < T[0]
        multiples.append((lo,hi,k,q))
    multiples.sort()
    assert multiples[0] == (0,0,0,0)
    gaps = []
    for i,(lo,hi,k,q) in enumerate(multiples):
        lo2,hi2,j,r = multiples[(i+1)%n]
        wrap = int(i+1==n)
        assert hi < lo2+wrap*T[0]
        low,up = form(j-k,q-r+wrap)
        assert 0 < low <= up
        gaps.append((low,up))
    assert sum(l for l,h in gaps) <= T[0] <= T[1] <= sum(h for l,h in gaps)
    return max(l for l,h in gaps),max(h for l,h in gaps)

lo,hi=gap(1024)
print("PASS 1024 consecutive residues, all floors, strict order, wraparound, gap sum")
print("greatest circular gap in model units",decimal(lo).split(",")[0]+","+decimal(hi).split(",")[1])
print("lower bound on full-turn margin for shifts within 2", decimal(margin-2*speed))
assert F("3.95926993365") < lo <= hi < F("3.95926993366") < F("3.96") < 4
print("PASS largest gap < 3.96 < 4, hence every translate meets (250,254)")
print("PASS separation > 0.8195 - 2(0.055) = 0.7095 > 0.70 > log(2)")
# Alternative proof using only the coprime rational mesh. Any circular
# phase is within T/772 of a translated mesh point. For k = 0,...,385
# the corresponding actual point moves by at most (385/386)*defect.
assert gcd(333,386)==1
defect = max(map(abs,form(386,-333)))
assert defect < F(".714") and T[1]/772 < F("2.384")
radius=T[1]/772+defect
assert radius < F("3.1")
assert F(".8195")-F("3.1")*F(".025")==F(".742")>F(".70")
print("PASS 386-point mesh, |386 P - 333 T| at most",decimal(defect))
print("covering radius at most",decimal(radius))
print("PASS strict complete-turn separation > 0.742 > log(2)")
# Numerical geometry inequalities for the basin sign. The graph can be
# inverted on its entire image, including more than the cited inner box.
a,b = F("1.646"),F("1.6998")
shear = F(".403")
assert F(".989") < a/(1+shear*a) < b/(1+shear*b) < F("1.009")
assert (1+shear*a)*(F(".0005")-F("1e-9")) > F(".0008")
assert F(".590") < 1/(1+shear*b) < 1/(1+shear*a) < F(".602")
assert F("1e-9")+F("1.6998")*(F(".0005")+F("1e-9")) < F(".00085")
print("PASS graph slope, chart coverage, secant estimates")
modes = read('modes.out')
for name, panels in [('neutral',[30,311]),('unstable',[33,267]),('stable',[13,422])]:
    roots=findall('root '+name+r' (\d+) direction (-?1) interval \[[^]]+\] slope factor \[([-.\d]+), ([-.\d]+)\]',modes)
    assert [int(r[0]) for r in roots] == panels
    assert abs(panels[1]-panels[0]-256)>1
    assert int(roots[0][1])==-int(roots[1][1])
    for _,direction,left,right in roots:
        assert 0 < int(direction)*F(left) and 0 < int(direction)*F(right)
assert 'alias candidates 11' in modes
dets=findall(r'min determinants \[([0-9.]+), [0-9.]+\] \[([0-9.]+), [0-9.]+\]',modes)
assert len(dets)==1 and F(dets[0][0]) > 41 and F(dets[0][1]) > F(".026")
print("PASS modal panel separations, derivative signs and determinant margins")
