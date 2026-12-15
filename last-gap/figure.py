"""Scientific figure. One certified family of cycles is drawn using samples.
The straight joins are illustrative. The line classification uses the theorems.
"""
from pathlib import Path
from fractions import Fraction as F
from xml.sax.saxutils import escape
import csv,re

if not __debug__:
    raise SystemExit('enable assertions')
root=Path(__file__).resolve().parents[1]
text=(root/'right-recovery/window.txt').read_text().splitlines()
def enclosed(line):
    t=re.findall(r'\d+\.\d+',line)
    assert len(t)==2
    a,b=map(F,t)
    assert a<b
    return a,b
bounds=[enclosed(line) for line in text[:2]]
sample=[]
with (root/'fold-connection/periods/periods.csv').open() as f:
    for row in csv.reader(f):
        if row[0]!='zero':continue
        i,gl,gu,al,au,sl,su,fold=map(int,row[1:])
        assert i==len(sample) and gl<=gu and al<=au and sl<=su
        assert fold==int(i in (0,101)) and ((al,au)==(sl,su) if fold else al>su)
        if fold:
            a,b=bounds[int(i>0)]
            assert F(gl,10**15)<=a<=b<=F(gu,10**15)
        g=(gl+gu)/2e15
        if i:assert sample[-1][0]<g
        sample.append((g,(al+au)/2e7,(sl+su)/2e7))
assert len(sample)==102 and all(0<g<.003 and 1450<s<=a<1950 for g,a,s in sample)
ink='#132f40';muted='#445f70';teal='#03685e';red='#b34524';blue='#185990'
grid='#d5e0e5';light='#fbf3ed';paper='#ffffff'
print('<svg xmlns="http://www.w3.org/2000/svg" width="1260" height="706" viewBox="0 0 1260 706" role="img" aria-labelledby="title desc">')
print('<title id="title">Global stability and the two folds on the fixed parameter line</title>')
print('<desc id="desc">All positive states approach equilibrium outside one closed interval. One cycle remains at each endpoint. In the interior an attracting and a saddle cycle coexist with the stable equilibrium. Other interior cycles have not been excluded everywhere.</desc>')
print(f'<rect width="1260" height="706" fill="{paper}"/><g font-family="Helvetica,Arial,sans-serif">')
def txt(x,y,v,size=18,c=ink,align='start',weight=400):
    print(f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="{align}" font-weight="{weight}" fill="{c}" font-size="{size}">{escape(v)}</text>')
def line(x,y,u,v,c=grid,w=1,dash=''):
    style=f' stroke-dasharray="{dash}"' if dash else ''
    print(f'<line x1="{x:.2f}" y1="{y:.2f}" x2="{u:.2f}" y2="{v:.2f}" stroke="{c}" stroke-width="{w}"{style}/>')
def dot(x,y,c):
    print(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="6.2" fill="{c}"/>')
def X(g):return 104+1065*g/.003
def Y(t):return 585-.7*(t-1450)
L=X(sample[0][0]);R=X(sample[-1][0]);u=X(0);v=X(.003)
txt(41,45,'Global attraction fails on one closed interval',31,ink,'start',700)
txt(1212,44,'Fixed rates    ·    p = 0',20,muted,'end')
line(41,67,1217,67)
for a,b,t,c in [(u,L,'Globally stable',teal),(L,R,'Periodic solutions exist',red),(R,v,'Globally stable',teal)]:
    line(a,128,b,128,c,8)
    txt((a+b)/2,104,t,21,c,'middle',600)
print(f'<path d="M{v} 119 l18 9 -18 9 Z" fill="{teal}"/>')
print(f'<circle cx="{u}" cy="128" r="6" fill="{paper}" stroke="{teal}" stroke-width="2"/>')
txt(u,156,'0',17,muted,'middle')
txt(v+20,156,'γ → ∞',18,muted,'end')
for k,x in enumerate((L,R)):
    dot(x,128,red)
    txt(x,164,'γ'+('₋','₊')[k]+f' ≈ {float(sum(bounds[k])/2):.12f}',20,ink,'middle',600)
    line(x,179,x,235,grid,1.3)
txt(42,213,'Least period in original time units',19,ink,'start',600)
print(f'<rect x="{L:.2f}" y="235" width="{R-L:.2f}" height="350" fill="{light}"/>')
for t in range(1500,1950,100):
    line(u,Y(t),v,Y(t),grid,1)
    txt(u-16,Y(t)+6,str(t),17,muted,'end')
for x in L,R:
    line(x,235,x,585,'#9b8377',1.2,'4 5')
line(u,585,v,585,muted,1.2)
for k in range(7):
    g=k*.0005
    x=X(g)
    line(x,585,x,592,muted,1.2)
    txt(x,616,'0' if k==0 else f'{g:.4f}',18,muted,'middle')
txt((u+v)/2,649,'Exponent γ',19,ink,'middle',600)
for j,c,style in [(1,blue,''),(2,red,' stroke-dasharray="8 5"')]:
    points=' '.join(f'{X(row[0]):.2f},{Y(row[j]):.2f}' for row in sample)
    print(f'<polyline points="{points}" stroke="{c}" stroke-width="3.5" stroke-linecap="round" stroke-linejoin="round" fill="none"{style}/>')
x0,y0=L,Y(sample[0][1])
x1,y1=R,Y(sample[-1][1])
for x,y,sign,row,name in [(x0,y0,-1,sample[0],'Lower fold'),(x1,y1,1,sample[-1],'Upper fold')]:
    line(x,y,x+sign*38,y,ink,1.4)
    dot(x,y,ink)
    anc='start' if sign>0 else 'end'
    txt(x+sign*50,y-6,name,19,ink,anc,600)
    txt(x+sign*50,y+19,f'Period ≈ {row[1]:.3f}',18,ink,anc)
for j,c,idx,x,y,lab in [(1,blue,43,506,305,'Attracting cycle'),(2,red,61,772,521,'Saddle cycle')]:
    a,b=X(sample[idx][0]),Y(sample[idx][j])
    txt(x,y,lab,19,c,'middle',600)
    line(x+(-1 if j==2 else 1)*43,y+(-16 if j==2 else 9),a,b,c,1.35)
line(41,664,1217,664)
txt(41,690,'Curves join 102 enclosed samples for illustration. The exact number of cycles in the middle of the interval remains open.',17,muted)
print('</g></svg>')
