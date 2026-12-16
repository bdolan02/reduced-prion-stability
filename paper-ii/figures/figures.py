"""Regenerate the four vector figures in place. No numerical integration.
Run python3 -I -B figures.py PATH_TO_PAPER_II
by supplying the directory containing tables/ and decision/.
The plots illustrate results. The rational checks are in qa/check_paper.py.
"""
import csv, hashlib, math, os, sys
from pathlib import Path
# Keep the draft date and PDF IDs identical across TeX environments.
os.environ["SOURCE_DATE_EPOCH"]="1797346800"
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase.pdfmetrics import stringWidth

if not __debug__ or len(sys.argv)!=2: raise SystemExit(__doc__)
src=Path(sys.argv[1])
out=Path(__file__).resolve().parent
navy='#133343'
slate='#345564'
grey='#55707C'
pale='#C7D9DC'
light='#EDF5F4'
teal='#006C66'
rust='#A93F1B'
gold='#985B13'
white='#FFFFFF'
W=460

def inp(path):
    b=(src/path).read_bytes()
    print('source',path,hashlib.sha256(b).hexdigest())
    return b.decode('utf-8').splitlines()
def rows(path): return list(csv.DictReader(inp('tables/'+path+'.csv')))
def start(name,h):
    global c,H,labels,path
    path=out/(name+'.pdf')
    H=h
    labels=[]
    c=canvas.Canvas(str(path),pagesize=(W,h),invariant=1,pageCompression=1)
    c.setAuthor('Brandon R. Dolan')
    c.setTitle('Paper II | '+name.replace('-',' ').capitalize())
    c.setCreator('Paper II / ReportLab')
def line(x,y,u,v,col=pale,w=.62,dash=None):
    c.saveState()
    if dash:c.setDash(dash)
    c.setStrokeColor(HexColor(col))
    c.setLineWidth(w)
    c.line(x,H-y,u,H-v)
    c.restoreState()
def box(x,y,w,h,col):
    c.setFillColor(HexColor(col))
    c.rect(x,H-y-h,w,h,stroke=0,fill=1)
def tx(x,y,s,sz=9,col=slate,b=False,align='l'):
    face='Helvetica-Bold' if b else 'Helvetica'
    width=stringWidth(s,face,sz)
    if align=='c':x-=width/2
    if align=='r':x-=width
    assert -.1<=x<=W-width+.1 and .69*sz<=y<=H-.16*sz,(path,x,y,s,width)
    for x0,x1,y0,sz0,t in labels:
        if abs(y-y0)<.82*max(sz,sz0) and min(x1,x+width)>max(x0,x)+.2:
            raise ValueError('Overlapping labels: '+s+' and '+t)
    labels.append((x,x+width,y,sz,s))
    c.setFillColor(HexColor(col))
    c.setFont(face,sz)
    c.drawString(x,H-y,s)
def dot(x,y,col,r=2.5,open=False):
    c.setLineWidth(1.05)
    c.setStrokeColor(HexColor(col))
    c.setFillColor(HexColor(white if open else col))
    c.circle(x,H-y,r,stroke=1,fill=1)
def curve(points,col,w,dash=None):
    c.saveState()
    c.setLineWidth(w)
    c.setLineJoin(1)
    c.setLineCap(1)
    if dash:c.setDash(dash)
    c.setStrokeColor(HexColor(col))
    p=c.beginPath()
    for i,(x,y) in enumerate(points):
        (p.moveTo if i==0 else p.lineTo)(x,H-y)
    c.drawPath(p)
    c.restoreState()
def end():
    c.showPage()
    c.save()
    print('figure',path.name,hashlib.sha256(path.read_bytes()).hexdigest())

rec={}
for l in inp('decision/record.out'):
    j,t,lo,hi=l.split()
    rec[int(j),int(t)]=(float(lo[1:-1])+float(hi[:-1]))/2
stop=36992
tt=list(range(0,stop+1,64))
assert len(tt)==579 and all((j,t) in rec for t in tt for j in (1,-1))
start('two-records',189)
xx=lambda t:30+375*t/stop
yy=lambda y:37+(-y-5)*8.28
tx(1,10,'Observed log amplitude',9.6,navy,True)
line(218,7,237,7,rust,1.55)
tx(242,10,'Higher initial V',9.1,rust,True)
line(342,7,361,7,teal,1.4,[4,2])
tx(366,10,'Lower initial V',9.1,teal,True)
for y in [-6,-9,-12,-15,-18]:
    line(30,yy(y),405,yy(y))
    tx(23,yy(y)+2.8,str(y),8.8,grey,align='r')
for t in range(0,36001,6000):
    line(xx(t),160,xx(t),164,grey)
    tx(xx(t),174,format(t,','),8.6,slate,align='c')
line(30,160,405,160,grey)
line(xx(10880),32,xx(10880),160,navy,1,[2,2])
tx(xx(10880),27,'10,880',9.8,navy,True,'c')
tx(xx(10880)+24,27,'Outcome guaranteed',9,navy)
for j,col,w,dash in [(1,rust,1.2,None),(-1,teal,1.35,[3.4,1.6])]:
    curve([(xx(t),yy(rec[j,t])) for t in tt],col,w,dash)
tx(410,yy(rec[1,stop])+3,'Equilibrium',8.7,rust,True)
tx(410,yy(-13),'Cycle',8.7,teal,True)
tx(217.5,186,'Elapsed model time',8.7,slate,align='c')
end()

start('first-sample',157)
tx(1,10,'Two candidate signals',10,navy,True)
tx(459,10,'Ratio expressed as percent excess',9,slate,False,'r')
tt1=[t for t in tt if 6528<=t<=10944]
xs=lambda t:32+415*(t-tt1[0])/(tt1[-1]-tt1[0])
gs={t:100*math.expm1(abs(rec[1,t]-rec[-1,t])) for t in tt1}
big=math.ceil(max(gs.values()))
assert big<=10
top=27;bot=123
ys=lambda v:bot-(bot-top)*v/big
for q in range(big+1):
    line(32,ys(q),448,ys(q),pale if q!=1 else gold,.72 if q!=1 else .96,None if q!=1 else [4,2])
    tx(25,ys(q)+3,str(q)+'%',8.65,slate if q!=1 else gold,q==1,'r')
for t in [6656,7616,8448,9216,10048,10880]:
    x=xs(t)
    tx(x,136,format(t,','),8.7,navy if t in [7616,9216,10880] else slate,t in [7616,9216,10880],'c')
    if t in [7616,9216,10880]:line(x,28,x,bot,grey,.72,[2,1.5])
for t in tt1:
    dot(xs(t),ys(gs[t]),teal if t not in (7616,9216,10880) else navy,1.2 if t not in (7616,9216,10880) else 2.2)
for t,s in [(7616,'First over 1%'),(9216,'Centered'),(10880,'All errors')]:
    tx(xs(t)+(6 if t!=10880 else -4),23,s,9,navy,True,'l' if t!=10880 else 'r')
tx(238,153,'Elapsed model time',8.8,slate,align='c')
end()

period=1587.2447552401964
edges=[r for r in rows('intervals') if r['n']=='6']
assert len(edges)==2
def mid(r,key):
    return (float(r[key+'_lo'])+float(r[key+'_hi']))/2
start('phase-bands',205)
tx(1,11,'One revolution',10,navy,True)
tx(459,11,'Ordered pair = higher V, lower V',9,slate,align='r')
X=lambda t:6+448*t/period
p,q=[X(mid(r,'response_zero')) for r in edges]
for a,b,tag,color in [(6,p,'e , A',rust),(p,q,'A , e',teal),(q,454,'e , A',rust)]:
    line(a,40,b,40,color,3)
    tx((a+b)/2,33,tag,9.3,color,True,'c')
for x,tag in [(6,'0'),(p,'41.1054%'),(q,'93.7599%'),(454,'100%')]:
    line(x,37,x,46,navy,1)
    tx(x if x!=q else x-1,57,tag,8.6,navy,False,('l' if x==6 else 'r' if x==454 else 'c' if x==p else 'r'))
for x in [p,q]:dot(x,40,navy,3.1)
line(0,69,460,69)
for k,row in enumerate(edges):
    left=0 if k==0 else 235
    z=mid(row,'response_zero')
    a=mid(row,'basin_left')
    b=mid(row,'basin_right')
    assert a<z<b
    width=b-a
    tx(left+1,84,('First' if k==0 else 'Second')+' interval',9.8,navy,True)
    tx(left+224,84,'Width '+format(width,'.7f'),8.9,slate,align='r')
    xpos=lambda s:left+112.5+98*(s-z)/width
    l=xpos(a);r=xpos(b);center=xpos(z)
    box(l,99,r-l,66,light)
    line(center,98,center,166,grey,.8,[2,2])
    tx(center,95,'Response zero',8.4,grey,align='c')
    t1,t2=(('e , A','A , e') if k==0 else ('A , e','e , A'))
    s1,s2=(('S , A','A , S') if k==0 else ('A , S','S , A'))
    col1,col2=(rust,teal) if k==0 else (teal,rust)
    line(left+2,133,l,133,col1,2.3)
    line(l,133,r,133,navy,2.3)
    line(r,133,left+223,133,col2,2.3)
    for x,t,col in [(left+28,t1,col1),(l+24,'A , A',navy),(left+197,t2,col2)]:
        tx(x,125,t,9.5,col,True,'c')
    dot(center,133,navy,2.3,True)
    for x,t,value in [(l,s1,a),(r,s2,b)]:
        dot(x,133,navy,3.2)
        tx(x,148,t,9.1,navy,True,'c')
        tx(x,160,format(value,'.6f'),8.4,slate,align='c')
    tx(center,181,'Zero at '+format(z,'.9f'),9,navy,True,'c')
line(230,76,230,186,pale,.7)
tx(230,201,'Local phase in model time. Each panel has its own scale.',8.9,slate,align='c')
end()

examples=[r for r in rows('decision_examples') if r['exponent']=='6' and r['sign']=='1' and r['m']=='2']
grid=[r for r in examples if '/128' in r['start']]
roots=[r for r in examples if r['start'].startswith('root')]
late=[r for r in rows('late_fraction') if r['exponent']=='6' and r['m']=='2']
assert len(grid)==128 and len(roots)==2 and len(late)==64
start('waits',235)
tx(0,10,'A    Selected launches',9.7,navy,True)
tx(248,10,'B    Whole phase circle',9.7,navy,True)
tx(0,24,'Time to decision, in turns',9,slate)
tx(248,24,'Fraction still waiting, logarithmic scale',9,slate)
line(234,0,234,223,pale)
X=lambda f:24+197*f
Y=lambda v:186-143*(v-4)/28
for k in [4,8,12,16,20,24,28,32]:
    tx(18,Y(k)+3,str(k),8.3,slate,align='r')
    line(24,Y(k),221,Y(k))
for k in [0,25,50,75,100]:
    tx(X(k/100),200,str(k)+'%',8.6,slate,align='c')
for r in grid+roots:
    x=X(mid(r,'phase')/period)
    lo,hi=[float(r['time_'+j])/period for j in ('lo','hi')]
    assert 4<lo<hi<32
    if r in roots:
        c.saveState()
        c.setStrokeColor(HexColor(rust))
        c.setLineWidth(.85)
        c.circle(x,H-Y((hi+lo)/2),4.15,stroke=1,fill=0)
        c.restoreState()
        line(x,Y(hi),x,Y(lo),rust,1.45)
        for h in [hi,lo]:line(x-2.2,Y(h),x+2.2,Y(h),rust,1.1)
    else:
        line(x,Y(hi),x,Y(lo),teal,1.25)
line(31,70,31,78,teal,1.4)
tx(37,77,'128 grid phases',8.5,teal,True)
dot(118,74,rust,3.6,True)
tx(126,77,'Response zeros',8.5,rust,True)
tx(123,219,'Launch phase',9,slate,align='c')
X=lambda n:284+172*(n-7)/24
Y=lambda v:43-143*math.log10(v)/6
for k,name in enumerate(['1','0.1','0.01','0.001','0.0001','0.00001','0.000001']):
    y=Y(10**(-k))
    tx(279,y+3,name,8.25,slate,align='r')
    line(284,y,456,y)
for n in (8,10,15,20,25,30):
    r=late[n-1]
    assert int(r['turns'])==n
    x=X(n)
    tx(x,200,str(n),8.6,slate,align='c')
    a,b=[Y(float(r['late_fraction_'+k])) for k in ['hi','lo']]
    line(x,a,x,b,navy,1.35)
    for y in [a,b]:line(x-3,y,x+3,y,navy,1)
tx(370,219,'Elapsed turns',9,slate,align='c')
end()
