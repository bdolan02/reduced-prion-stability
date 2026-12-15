"""Plot the enclosed period samples. Curves between samples are visual guides."""
from pathlib import Path
import csv, html
d=Path(__file__).resolve().parent
ink='#15334c'; muted='#466179'; grid='#dbe4ea'; cold='#00726d'; warm='#b4521d'; paper='#ffffff'
print('<svg width="1340" height="660" viewBox="0 0 1340 660" xmlns="http://www.w3.org/2000/svg" role="img" aria-labelledby="title desc">')
print('<title id="title">The periodic solutions at three fixed incidence exponents</title>')
print('<desc id="desc">The upper branch has longer periods and attracts. The lower branch is a saddle. The curves meet at two folds. Near the maximum in incidence exponent, the loop is tiny.</desc>')
print('<rect width="1340" height="660" fill="'+paper+'"/><g font-family="Helvetica,Arial,sans-serif">')
data={}
with (d/'periods.csv').open() as fh:
    for n,row in enumerate(csv.reader(fh)):
        if n==0:continue
        name=row[0]
        i,gl,gu,al,au,bl,bu,f=map(int,row[1:])
        a=data.setdefault(name,[])
        assert len(a)==i
        assert gl<=gu and al<=au and bl<=bu and (al>bu if not f else al==bl and au==bu)
        if a:assert a[-1][0]<(gl+gu)/2e12
        a.append(((gl+gu)/2e12,(al+au)/2e7,(bl+bu)/2e7))
assert [len(a) for a in data.values()]==[102,102,101]
def line(x,y,u,v,c=grid,w=1):
    print(f'<line x1="{x:.3f}" y1="{y:.3f}" x2="{u:.3f}" y2="{v:.3f}" stroke="{c}" stroke-width="{w}"/>')
def label(x,y,s,size=16,c=ink,anc='start',b=400):
    print(f'<text x="{x}" y="{y}" text-anchor="{anc}" font-size="{size}" font-weight="{b}" fill="{c}">{html.escape(s)}</text>')
def dot(x,y,r=5.6,c=ink):
    print(f'<circle cx="{x:.3f}" cy="{y:.3f}" r="{r}" fill="{c}" stroke="{paper}" stroke-width="1.6"/>')
def trace(x0,x1,lo,hi,gmin,gmax,gticks,yticks,names,precision):
    X=lambda g:x0+(x1-x0)*(g-gmin)/(gmax-gmin)
    Y=lambda t:536-(536-160)*(t-lo)/(hi-lo)
    for y in yticks:
        line(x0,Y(y),x1,Y(y))
        label(x0-12,Y(y)+5,str(y),16,muted,'end')
    line(x0,536,x1,536,muted)
    for tick in gticks:
        x=X(tick)
        line(x,536,x,543,muted)
        label(x,565,f'{tick:.{precision}f}',16,muted,'middle')
    label((x0+x1)/2,598,'γ × 10³',18,ink,'middle')
    for n in names:
        a=data[n]
        assert all(lo<z[2]<=z[1]<hi and gmin<z[0]<gmax for z in a)
        for i,c,att in [(1,cold,''),(2,warm,'stroke-dasharray="7 4"')]:
            pts=' '.join(f'{X(v[0]):.3f},{Y(v[i]):.3f}' for v in a)
            print(f'<polyline fill="none" points="{pts}" stroke="{c}" stroke-linecap="round" stroke-linejoin="round" stroke-width="3.5" {att}/>')
        for v in (a[0],a[-1]):dot(X(v[0]),Y(v[1]))
    return X,Y
label(36,43,'Two periodic orbits meet at each end of a loop',29,ink,b=700)
label(37,76,'Least period in original time units   ·   Fixed rates, varying γ',18,muted)
line(820,49,856,49,cold,3.5)
label(866,55,'Attracting',17)
for x in (976,989,1002):line(x,49,x+8,49,warm,3.5)
label(1020,55,'Saddle',17)
dot(1122,49)
label(1137,55,'Fold',17)
line(37,96,1303,96)
label(37,132,'A   Two fixed levels',21,ink,b=700)
label(813,132,'B   At the earlier level  p₀ ≈ 0.00706476',21,ink,b=700)
line(780,123,780,596)
X,Y=trace(102,740,1450,1965,.75,2.2,[.8,1,1.2,1.4,1.6,1.8,2,2.2],range(1500,1951,100),('zero','1/160'),1)
label(X(1.015),Y(1750),'p = 0',18,ink,b=600)
line(X(1.077),Y(1741),X(1.104),Y(1713),muted,1.2)
label(X(1.54),Y(1662),'p = 1/160',16,ink,'middle',600)
line(X(1.54),Y(1685),X(1.54),Y(1696),muted,1.2)
x1=X(data['old'][0][0]);x2=X(data['old'][-1][0])
y1=Y(1749);y2=Y(1737)
print(f'<rect x="{x1-2}" y="{y1-2}" width="{x2-x1+4}" height="{y2-y1+4}" fill="none" stroke="{ink}" stroke-width="1.5"/>')
for i,c in [(1,cold),(2,warm)]:
    pts=' '.join(f'{X(v[0]):.3f},{Y(v[i]):.3f}' for v in data['old'])
    print(f'<polyline fill="none" points="{pts}" stroke="{c}" stroke-width="1.25"/>')
label(x1-10,(y1+y2)/2+5,'B',16,ink,'end',700)
label(X(.903),Y(1545),'First loss',16)
label(X(2.04),Y(1888)+27,'Second zero',16,ink,'end')
X,Y=trace(871,1293,1737,1749,1.532,1.565,[1.535,1.545,1.555,1.565],range(1738,1749,2),('old',),3)
x,y,_=data['old'][0]; label(X(x)+8,Y(1737.34),'γ ≈ 0.0015349944',16)
x,y,_=data['old'][-1]; label(X(x)-34,Y(y)+37,'γ = 1/640',16,ink,'end')
line(37,618,1303,618)
label(37,645,'Validated period samples joined for illustration. Each loop belongs to the same component.',16,muted)
label(1303,645,'bdolan02',16,muted,'end')
print('</g></svg>')
