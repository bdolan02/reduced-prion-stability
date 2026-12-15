"""Plot the fixed-rate count and direct period inversions. Lines join samples."""
from pathlib import Path
from fractions import Fraction as F
from xml.sax.saxutils import escape
import csv
import re

if not __debug__:
    raise RuntimeError('enable assertions')
local=Path(__file__).resolve().parent
root=local.parent
family=root/'fold-connection/periods'


def enclosure(s):
    a,b=map(F,re.search(r'\[([0-9.]+), ([0-9.]+)\]',s).groups())
    assert 0<a<b
    return a,b


def mid(s):
    return sum(enclosure(s))/2


ends=[enclosure(x) for x in (root/'right-recovery/window.txt').read_text().splitlines()[:2]]
samples=[]
with (family/'periods.csv').open() as stream:
    for tag,i,gl,gu,al,au,sl,su,f in csv.reader(stream):
        if tag!='zero':
            continue
        i,gl,gu,al,au,sl,su,f=map(int,(i,gl,gu,al,au,sl,su,f))
        assert i==len(samples) and gl<=gu and al<=au and sl<=su
        assert f==int(i in (0,101)) and ((al,au)==(sl,su) if f else al>su)
        if f:
            a,b=ends[int(i>0)]
            assert F(gl,10**15)<=a<b<=F(gu,10**15)
        samples.append((F(gl+gu,2*10**15),F(al+au,2*10**7),F(sl+su,2*10**7)))
assert len(samples)==102 and all(u[0]<v[0] for u,v in zip(samples,samples[1:]))
sol=[]
for s in (local/'examples.txt').read_text().splitlines():
    t,_,kind,flag=s.split()[:4]
    assert flag=='gamma' and s.endswith(' PASS')
    sol.append((int(t),kind,mid(s)))
assert [t for t,_,_ in sol]==[1500]*2+[1700]*2+[1900]*2
assert [k for _,k,_ in sol]==['saddle','saddle','attracting','saddle','attracting','attracting']
assert all(ends[0][1]<g<ends[1][0] for _,_,g in sol)
raw=(family/'stationary.out').read_text().splitlines()
gg=[mid(x) for x in raw if x.startswith('  gamma ')]
tt=[mid(x) for x in raw if x.startswith('  period ')]
assert len(gg)==len(tt)==2 and tt[0]<1500<1900<tt[1]

ink='#122e40'
muted='#486172'
attract='#05665c'
saddle='#ad3f21'
grid='#cddbe0'
paper='#ffffff'
colors={'attracting':attract,'saddle':saddle}
left,right=115,1200
top,base=206,614


def X(g):
    return left+(right-left)*(float(g)*1000-.55)/1.85


def Y(t):
    return base-(base-top)*(float(t)-1440)/510


def label(x,y,s,size=19,color=ink,where='start',weight=400):
    print(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" font-weight="{weight}" text-anchor="{where}" fill="{color}">{escape(s)}</text>')


def line(x,y,u,v,color=grid,width=1.2,dash=''):
    style=f' stroke-dasharray="{dash}"' if dash else ''
    print(f'<path d="M{x:.2f} {y:.2f} L{u:.2f} {v:.2f}" fill="none" stroke="{color}" stroke-width="{width}"{style}/>')


def point(x,y,color,edge=paper,r=6.2):
    print(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{color}" stroke="{edge}" stroke-width="2.6"/>')


print('<svg xmlns="http://www.w3.org/2000/svg" width="1260" height="766" viewBox="0 0 1260 766" role="img" aria-labelledby="title desc">')
print('<title id="title">How many cycles occur at a given exponent or period?</title>')
print('<desc id="desc">At fixed rates and p equal to zero there are no cycles outside the closed interval, one at each fold, and two at every interior exponent. A horizontal line at least period 1700 meets the attracting branch at gamma about 0.00105347 and the saddle branch at gamma about 0.00185952.</desc>')
print(f'<rect width="1260" height="766" fill="{paper}"/><g font-family="Helvetica,Arial,sans-serif">')
L,R=[X(sum(b)/2) for b in ends]
label(47,48,'Cycles on the fixed-rate line',32,ink,'start',700)
label(1200,47,'p = 0',23,muted,'end',600)
label(47,83,'The equilibrium is locally stable for every γ. It attracts all positive solutions exactly outside the shaded interval.',20,muted)
for a,b,n,col in [(left,L,'0 cycles',muted),(L,R,'2 cycles between the folds',ink),(R,right,'0 cycles',muted)]:
    label((a+b)/2,126,n,19,col,'middle',600)
    line(a,144,b,144,col,4)
for x,f in zip((L,R),ends):
    point(x,144,ink,r=7)
    label(x,177,f'1 cycle at γ ≈ {float(sum(f)/2):.9f}',18,ink,'middle',600)
    line(x,185,x,top,grid,1.4)
print(f'<rect x="{L:.2f}" y="{top}" width="{R-L:.2f}" height="{base-top}" fill="#eff5f6"/>')
for t in range(1500,1950,100):
    line(left,Y(t),right,Y(t),grid if t!=1700 else '#708b99',1.5 if t==1700 else 1,'4 4' if t==1700 else '')
    label(left-16,Y(t)+6,str(t),18,muted,'end')
for x in L,R:
    line(x,top,x,base,'#8096a1',1.4,'4 4')
line(left,base,right,base,muted,1.45)
for i in range(6,25,2):
    x=X(F(i,10000))
    line(x,base,x,base+7,muted)
    label(x,base+30,f'{i/10000:.4f}',17,muted,'middle')
label((left+right)/2,681,'Exponent γ',20,ink,'middle',600)
print(f'<text transform="translate(36 410) rotate(-90)" text-anchor="middle" font-size="19" font-weight="600" fill="{ink}">Least period T</text>')
for j,color,extra in [(1,attract,''),(2,saddle,' stroke-dasharray="9 6"')]:
    pts=[(g,v[j-1]) for g,*v in samples]
    pts+=[(g,t) for t,k,g in sol if colors[k]==color]
    pts.append((gg[2-j],tt[2-j]))
    data=' '.join(f'{X(g):.2f},{Y(t):.2f}' for g,t in sorted(pts))
    print(f'<polyline points="{data}" stroke="{color}" fill="none" stroke-width="4" stroke-linejoin="round" stroke-linecap="round"{extra}/>')
for row,x,side in [(samples[0],L,-1),(samples[-1],R,1)]:
    y=Y(row[1])
    point(x,y,ink,r=5.2)
    line(x,y,x+side*32,y,ink,1.4)
    label(x+side*40,y+6,'Fold',18,ink,'start' if side>0 else 'end',600)
for t,k,g in sol:
    x,y=X(g),Y(t)
    point(x,y,paper,colors[k],4.5 if t==1900 else 5.4 if t==1500 else 7.4)
    if t==1700:
        line(x,y+10,x,y+36,colors[k],1.45)
        label(x+8,y+55,f'{float(g):.8f}',18,colors[k],'start',600)
for g,t,sign in zip(gg,tt,(1,-1)):
    x,y=X(g),Y(t)
    point(x,y,saddle if sign==1 else attract,r=5.5)
    label(x,y+sign*23+(5 if sign<0 else 0),f'{float(t):,.2f}',17,ink,'middle',600)
label(X(F(142,100000)),Y(1810)-34,'Attracting',20.2,attract,'middle',700)
label(X(F(157,100000)),Y(1570)+28,'Saddle',20,saddle,'middle',700)
line(48,704,1212,704,grid)
point(66,733,paper,muted,5)
label(86,740,'Six directly enclosed solutions at T = 1,500, 1,700 and 1,900. Curves join certified samples. Labels are rounded.',18,muted)
print('</g></svg>')
