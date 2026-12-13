"""Check the low and high row joins on every claimed closed parameter cell."""
import ast
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")
root = Path(__file__).resolve().parent
raw = ast.parse((root / "low_fourteenth.py").read_text())
low, = [ast.literal_eval(node.value) for node in raw.body
        if isinstance(node, ast.Assign) and getattr(node.targets[0], 'id', None)=='ROWS']
high = [tuple(map(int,line.split())) for line in (root / "high_rows.txt").read_text().splitlines()]
assert low and high

# Gamma is expressed in thousandths, lambda exactly. Infinity is encoded
# as either zero or None. Each finite row includes both endpoints.
gamma = {0, 100, 1000}
ratios = {0, 3}
for table in (low, high):
    for a,b,l,r,*_ in table:
        assert 0<=a<b<=1000 and 0<=l and (not r or l<r)
        gamma.update((a,b))
        ratios.add(l)
        if r:
            ratios.add(r)
checked = set()
pairs = set()
for g in sorted(gamma-{1000}):
    for v in sorted(ratios):
        matched = []
        for table in (low, high):
            indices = [i for i,(a,b,l,r,*_) in enumerate(table)
                       if a<=g<b and l<=v and (not r or v<r)]
            assert len(indices)==1,(g,v,indices)
            matched.append(indices[0])
        i,j = matched
        assert low[i][4][-1]==high[j][4],(g,v,i,j,low[i][4][-1],high[j][4])
        checked.add((g,v))
        pairs.add((i,j))
assert checked
print('Low rows', len(low), 'high rows', len(high))
print('Common cells', len(checked), 'matched pairs', len(pairs))
print('Rows used',len({i for i,_ in pairs}),len({j for _,j in pairs}))
print('Covered every positive lambda and every gamma in (0,1]')

