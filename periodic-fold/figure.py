"""Illustrative drawing from the polynomial predictors. Pure Python 3."""
from pathlib import Path
from html import escape

root=Path(__file__).resolve().parent
def seed(key):
    h,_,t,r=map(float,(root/'seeds'/(key+'.txt')).read_text().split())
    return h, r/6.4, t*128

hf,gf,tf=seed('fold')
hl,hr=seed('left')[0],seed('right')[0]
curves={'stable':[(gf,tf)],'saddle':[(gf,tf)]}
for row in (root/'segments.txt').read_text().splitlines():
    label,*data=row.split()
    coeff=[int(n)/10**15 for n in data]
    for i in range(13):
        s=i/6-1
        h,y,L,r=[sum(a*s**k for k,a in enumerate(coeff[j:j+7])) for j in range(0,28,7)]
        if label=='turn' and not hl<=h<=hr:
            continue
        group=label if label!='turn' else ('stable' if h<hf else 'saddle')
        curves[group].append((r/6.4,128*L))
for name in curves:
    curves[name]=sorted(set(curves[name]))

navy='#142f44'
teal='#00796c'
orange='#b94a22'
muted='#466076'
grid='#dbe4eb'
purple='#6146a4'
out=['<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="780" viewBox="0 0 1120 780" role="img" aria-labelledby="title desc">',
     '<title id="title">Two periodic orbits meet at a fold</title>',
     '<desc id="desc">For gamma above 0.0008287658914 through 1/640, an attracting and a saddle cycle coexist with a stable equilibrium. The first loss of global attraction is unresolved.</desc>',
     '<rect x="0" y="0" width="1120" height="780" fill="white"/>',
     '<g font-family="Helvetica, Arial, sans-serif">']
def text(x,y,s,size=17,col=navy,weight=400,anchor='start'):
    out.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" fill="{col}" text-anchor="{anchor}">{escape(s)}</text>')
def path(points,col=grid,width=1,dash=''):
    p=' '.join(f'{x:.2f},{y:.2f}' for x,y in points)
    attr=f' stroke-dasharray="{dash}"' if dash else ''
    out.append(f'<polyline points="{p}" fill="none" stroke="{col}" stroke-width="{width}" stroke-linejoin="round" stroke-linecap="round"{attr}/>')
def dot(x,y,col):
    out.append(f'<circle cx="{x}" cy="{y}" r="6" fill="{col}" stroke="white" stroke-width="2"/>')

text(57,46,'REDUCED PRION MODEL    /    ONE PARAMETER LINE',15,teal,700)
text(57,92,'Two periodic orbits meet at a fold',37,navy,700)
text(57,126,'The equilibrium remains locally stable throughout. The first loss of global attraction could occur earlier.',18,muted)
text(57,181,'Least period in model time',18,navy,700)
path([(648,175),(688,175)],teal,4)
text(702,181,'Attracting cycle',17,teal,600)
path([(871,175),(911,175)],orange,4,'9 6')
text(925,181,'Saddle cycle',17,orange,600)
X=lambda g:117+(g-.8)*1130
Y=lambda t:579-(t-1450)*.88
for t in range(1450,1851,100):
    path([(117,Y(t)),(1021,Y(t))])
    text(98,Y(t)+6,str(t),16,muted,400,'end')
for i in range(8,17):
    g=i/10
    path([(X(g),Y(1450)),(X(g),Y(1850))])
    text(X(g),609,f'{g:.1f}',16,muted,400,'middle')
for g,s in [(1.25,'1/800'),(1.5625,'1/640')]:
    path([(X(g),Y(1450)),(X(g),Y(1850))],'#839aae',1.4,'5 5')
    text(X(g)+(11 if g==1.25 else -11),565,"γ = "+s,16,navy,600,"start" if g==1.25 else "end")
for name,color,dash in [('saddle',orange,'8 6'),('stable',teal,'')]:
    path([(X(g),Y(t)) for g,t in curves[name]],color,4,dash)
for name,color,offset in [('start',teal,-12),('stable',teal,-14),('saddle',orange,31),('return',orange,33)]:
    h,g,t=seed(name)
    dot(X(g),Y(t),color)
    text(X(g)-11,Y(t)+offset,f'{t:.2f}',17,color,700,'end')
path([(X(gf),Y(tf)),(X(gf),310),(188,277),(233,277)],purple,1.5)
dot(X(gf),Y(tf),purple)
text(244,274,'Fold',18,purple,700)
text(244,298,'γ ≈ 0.0008287658914',17,purple)
text(569,653,'Exponent γ × 1,000',19,navy,600,'middle')
path([(57,679),(1060,679)])
text(57,714,'First failure of global attraction',18,navy,700)
text(394,714,'1/131328 < γ* ≤ γ at the fold',18,purple,600)
text(57,751,'The curves illustrate the polynomial approximations. Interval checks establish the branches.    •    bdolan02',16,muted)
out.append('</g></svg>')
(root/'branches.svg').write_text('\n'.join(out)+'\n')
