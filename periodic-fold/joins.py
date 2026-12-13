"""Independent Fraction reconstruction. No C++, no predictor, no floating point tests."""
from fractions import Fraction as Q
from pathlib import Path
if not __debug__:
    raise RuntimeError("Enable assertions")
path = Path('segments.txt')
rho = Q('1e-7')
rseed = Q('1e-22')
def radius(k,p):
    if k=='turn' and ev(p[0],-1)>=Q('-4.18') and ev(p[0],1)<=Q('-3.92'):
        return Q('1e-8')
    return rho
charts = {
    'stable':(45,3,Q('6'),Q('10')),
    'saddle':(66,3,Q('5.5'),Q('10')),
    'turn':(63,0,Q('-4.86'),Q('-3.72')),
}
groups = {k:[] for k in charts}
def ev(c,t):
    return sum(a*t**i for i,a in enumerate(c))
def point(p,t):
    return tuple(ev(c,t) for c in p)
for n,line in enumerate(path.read_text().splitlines(),1):
    k,*vals = line.split()
    assert k in charts and len(vals)==28
    assert all(abs(int(a))<=50*10**15 for a in vals)
    p = tuple(tuple(Q(int(a),10**15) for a in vals[7*j:7*j+7]) for j in range(4))
    groups[k].append((n,p))
for k,(count,j,left,right) in charts.items():
    group = groups[k]
    assert len(group)==count
    old = None
    for n,p in group:
        fixed = p[j]
        assert fixed[1]>0 and not any(fixed[2:])
        low,high = point(p,-1),point(p,1)
        assert low[j]==left if old is None else low==old
        old = high
    assert old[j]==right
    print(k,count,'closed pieces,',count-1,'exact full joins,',left,right)
central = [n for n,p in groups['turn'] if Q('-4.08')<=ev(p[0],-1) and ev(p[0],1)<=Q('-4.02')]
tight = [n for n,p in groups['turn'] if radius('turn',p)<rho]
assert central==[151,152,153] and tight==list(range(146,159))
print('Central rows',central,'tight rows',tight)
for name,keys in {
    'start':['stable'], 'stable':['stable'], 'return':['saddle'], 'saddle':['saddle'],
    'left':['stable','turn'], 'right':['saddle','turn'], 'fold':['turn'],
}.items():
    q = tuple(Q(x) for x in Path('seeds/'+name+'.txt').read_text().split())
    assert len(q)==4
    for k in keys:
        j = charts[k][1]
        dr = rseed if j==0 else Q(0)
        hit = []
        for n,p in groups[k]:
            t = (q[j]-p[j][0])/p[j][1]
            dt = dr/p[j][1]
            if abs(t)+dt>1:
                continue
            # Lipschitz bound from sum i*|a_i| on [-1,1]
            err = []
            for i,c in enumerate(p):
                if i==j:
                    continue
                displacement = rseed if i<3 or name=='fold' else Q(0)
                err.append(abs(ev(c,t)-q[i])+displacement+dt*sum(m*abs(a) for m,a in enumerate(c)))
            assert max(err)<radius(k,p)
            hit.append(n)
        assert hit
        print(name,k,'included on rows',hit)
