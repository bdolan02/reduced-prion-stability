"""Read only low-side literal rows. Check F' endpoints and disjoint coverage."""
import ast
from fractions import Fraction as F
from itertools import product
from pathlib import Path

if not __debug__:
    raise RuntimeError("run with assertions enabled")
src = Path(__file__).resolve().parent.parent / "strip/low_fourteenth.py"
nodes = ast.parse(src.read_text()).body
rows, = [ast.literal_eval(t.value) for t in nodes if isinstance(t,ast.Assign)
         and any(isinstance(x,ast.Name) and x.id == "ROWS" for x in t.targets)]
exps = {0,1000}
ratios = {0}
slope_values = []
knots = 0
decreasing = 0
for lo,hi,l,r,p in rows:
    assert 0 <= lo < hi <= 1000 and l >= 0 and (r is None or l < r)
    assert p[0] <= 30000 and min(p) > 0 and p[-1] < 140000
    exps.update((lo,hi))
    ratios.add(l)
    if r is not None:
        ratios.add(r)
    dt = F(4,5*(len(p)-1))
    knots += len(p)
    for i,(a,b) in enumerate(zip(p,p[1:])):
        x = F(1,5)+dt*i
        y = x+dt
        c = (b-a)/dt
        decreasing += c<0
        assert a*x <= b*y and min(a+x*c,b+y*c) >= 0
        slope_values.extend((1+x*c/a,1+y*c/b))
exps,ratios = sorted(exps),sorted(ratios)
count = 0
for (a,b),(c,d) in product(zip(exps,exps[1:]),zip(ratios,ratios[1:]+[None])):
    i,j = F(a+b,2),c+1 if d is None else F(c+d,2)
    matching = [(u,v,w,h) for u,v,w,h,_ in rows if u<i<v and w<j and (h is None or j<h)]
    (u,v,w,h), = matching
    assert u<=a and b<=v and w<=c and (h is None or (d is not None and d<=h))
    count += 1
print("rows",len(rows),"knots",knots,"decreasing c intervals",decreasing)
print("minimum eta",min(slope_values),"covered cells",count)
