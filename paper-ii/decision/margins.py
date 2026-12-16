"""Exact cross-checks for FINITE.md and UNIVERSAL.md. No floating decisions."""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import re

here=Path(__file__).resolve().parent
def load(n):return (here/(n+'.out')).read_text().splitlines()
def need(ok,reason):
    if not ok:raise ArithmeticError(reason)
def up(x,n=12):
    need(x>=0,'negative display')
    k=10**n
    y=-(-x*k//1)
    return f'{y//k}.{y%k:0{n}d}'
def ints(s,size):
    p=[(Q(x),Q(y)) for x,y in re.findall(r'\[(-?\d+\.\d+), (-?\d+\.\d+)\]',s)]
    need(len(p)==size and all(l<=u for l,u in p),s)
    return p
def ab(p):return max(abs(p[0]),abs(p[1]))
@lru_cache(None)
def exp(x):
    x=Q(x)
    if x<0:
        a,b=exp(-x)
        return 1/b,1/a
    need(x<=30,'exponential')
    v=t=Q(1)
    for n in range(1,71):
        t*=x/n
        v+=t
    return v,v+(x/71)*t/(1-x/72)
def lo(x):return exp(x)[0]
def hi(x):return exp(x)[1]

# Closed tolerances, with outward bounds on the logarithm.
def alt(n):
    return sum(((-1)**(k+1)*Q(1,k*100**k) for k in range(1,n+1)),Q(0))
small,large=Q('.009950330853167'),Q('.009950330853169')
need(small<alt(10)<alt(11)<large<Q('.009952'),'log')
for group,last,word in [('upper',(10880,9216),'at'),('lower',(10816,9152),'through')]:
    items=[x.split() for x in load(group) if x.startswith('PASS ')]
    need(len(items)==4 and {(int(a[2]),int(a[4][-1])) for a in items}=={(i,j) for i in (1,-1) for j in (1,2)},group)
    for a in items:
        need(a[1]==group and a[5]==word and int(a[6])==last[int(a[4][-1])-1],a)
print('PASS log bounds and four matched pairs of adjacent decision samples')

# All-time entry from the part of the window with low output.
uni=load('uniform')
u,s,early,late=ints(uni[0],4)
y,xi=ints(uni[1],2)
need(u[1]<Q('-12.75') and s[1]<Q('.014') and early[1]<Q('.008') and late[0]>Q('.030'),'true rates')
need(y[1]<Q('-15.1') and xi[0]>-22 and xi[1]<-12,'core bounds')
need(256*hi('-11.94')<Q('.0017'),'coarse D')
a=lo(Q(64,640)*Q('.986'))
rel=(hi(Q('.010')/640)-1)*(a+1)/(a-1)
need(1+rel<lo(Q('.21')/640) and 1-rel>hi(-Q('.21')/640),'anchor error')
need((2-Q('.938')*hi(Q(576,16384)))/Q('1.0017')-1>Q('.008')+Q('.42')/64,'v upper')
need(1-Q('1.02')*lo(-Q(576,16384))<Q('.030')-Q('.42')/64,'v lower')
need(Q('.98')/Q('1.0017')-1>-Q('.062'),'speed')
need(-22-Q('.21')-64*Q('.062')>-27 and -12+Q('.21')+64*Q('.062')<Q('-7.8'),'x')
need(-17-Q('.01')-64*Q('.016')>-19 and (-27+Q('17.01'))/640>-Q('.016'),'y')
need(hi('-7.8')<Q('.0007') and 256*hi('-14.29')<Q('.00025'),'low terms')
need(lo(Q('-12.71')/640)>Q('.975') and hi(Q('11.2')/640)<Q('1.025'),'W')
need(128*Q('1.062')<136 and 2*Q('1.025')-Q('.98')/Q('1.0017')<Q('1.12') and 2*Q('.975')>Q('1.062'),'field')
p,Qp=1/(1-lo('-.3')),1/(1-hi('-.3'))
q,Qq=p-1,Qp-1
k,K=Q('1.5')*p-5,Q('1.5')*Qp-5
h,H=Q('1.5')-K,Q('1.5')-k
w,W=h/Q('1.5'),H/Q('1.5')
need(0<k<K<Q('.8') and 0<h<H<Q('.8') and 0<w<W<1,'weights')
need((1-W)*p-W*Qq>0 and 1+2*(1-w)*Qq<Q('4.01') and Qp+Qq<Q('6.72'),'weight sums')
A,R,Y,a,c=map(Q,('.24','.12','.012','.046','.107'))
F=Q('.00025')*(R+136*Y)+Q('.0007')*A/128
J=R/128+Q('.0007')*A
E=Q('.8')*(F+Q('.75')*J)+Q('.025')*(a+Q('.8')*(R+F)+Y)
bounds=(a+Q('1.5')*(R+F),c+Q('1.5')*J,Q('.01')+Q('.8')*Q('1.025')*((R+F)/128+Q('1.12')*(A+Y)/640),
        Q('.0401')+E,2*(Q('.0672')+E)/Q('1.5'))
need(all(x<t for x,t in zip(bounds,(A,R,Y,a,c))),'supersolution')
center=a+(R+F)/4,c+J/4,Q('.010')+Q('1.025')*(a+(R+F)/4+Y)/20
need(all(x<t for x,t in zip(center,map(Q,('.078','.109','.015')))),'bridge')
print('PASS a priori supersolution',*(up(x) for x in bounds))
print('PASS transfer from the shifted center to 896',*(up(x) for x in center))

# Cone, derivatives, accumulated distortion and marks.
d0,dr=ints(load('displacement')[-1],2)
need(d0[1]<192 and 383<dr[0]<dr[1]<4359,'phase transfer')
need(1-Q('.403')*Q('1.009')>Q('.590') and 1-Q('.403')*Q('.989')<Q('.602'),'F')
g=load('growth')
need(len(g)==6 and [s[:10] for s in g[-3:]]==['second 1 1','second 1 2','second 2 2'],'growth rows')
for s,b in zip(g[-3:],('1.452','3.552','4.501')):
    need(ab(ints(s,3)[2])<Q(b),'Hessian '+s)
tu,tv=[ints(v,3)[2] for v in g[1:3]]
need(-Q('1.237')<tu[0]<=tu[1]<-Q('1.235') and ab(tv)<Q('.516'),'flight slopes')
Pmin,Pmax=Q('1587.24475'),Q('1587.24476')
s=Q('.0025')
low,high=Q('1.692'),Q('1.716')
need(Q('1.69974')-Q('2.796')*s>low and Q('1.70838')+Q('2.796')*s<high,'cone growth')
need(Q('.003956')+Q('.04671')*s<low*s and Q('.003956')*Q('1.70')+Q('.04671')<Q('.054'),'cone angle')
need(128*(Q('1.235')-Q('.516')*s)>220*(high-1) and 128*(Q('1.237')+Q('.516')*s)<230*(low-1),'clock sums')
pp=Q('1.673')
need(Q('.998991')/(1-Q('.403')*Q('.998991'))<pp,'normal')
a=(Q('1.452')+s*Q('3.552'))/(Q('1.70396')*(1-s*pp))
b=(Q('3.552')+s*Q('4.501'))/(Q('1.70396')*(1-s*pp))
need(Q('1.70')*a+b<Q('3.57') and (a+s*b)/2<Q('.434'),'relative growth')
C=Q('.000501')/Q('.946')
S=Q('3.57')*C+Q('.434')*Q('.0036')/(low-1)
need(S<Q('.00416') and (1-S)/(1+s*pp)>Q('.991') and 1/(1-S)/(1-s*pp)<Q('1.009'),'distortion')
need(Q('.0036')+Q('1.70')*Q('.000501')<Q('.0045') and Q('.000501')*Q('.054')+Q('.0036')*s<Q('.0005'),'tiles')
need(128*(Q('.000103')+(Q('1.33')+Q('.61')*s)*Q('.0036')/(low-1)+(Q('1.33')*Q('1.70')+Q('.61'))*C)<Q('1.2'),'clock drift')
print('PASS cone, flight clocks and relative growth sum <',up(S))

edges=list(map(Q,('.00102','.00113','.00131','.00141','.001752')))
need(Q('.00102')*Q('1.704')<edges[-1],'proxy upper')
need(Q('.000192')*high**3<edges[0] and Q('.000192')*high**4<2*edges[0],'first indices')
need(2*Q('1.009')*edges[0]*high<Q('.0036'),'bootstrap')
H3=Q('1.70')*Q('.000501')*Q('.054')**3
need(H3<Q('.00000014') and H3+Q('.000192')*high**3<edges[0] and H3+Q('.000192')*high**4<2*edges[0],'H index')
need(Q(".000341")+Q("1e-9")<edges[0],"initial mark, measured directly")
for n in [1,2]:
    need(Q('1.70')*Q('.000501')*Q('.054')**n+Q('.000192')*high**n<edges[0],'early H')
need((edges[0]+H3)*high+H3<edges[-1] and H3<Q('.009')*edges[0],'H proxy')
for j in [1,2]:
    need(Q('1.009')*edges[-1]*j/low**(j+3)<Q('.00026'),'window start')
need(Q('.00026')+Q('1.70')*Q('.000501')*Q('.054')<Q('.000342'),'mark u')
need(Q('.000501')*Q('.054')+Q('.00026')*s<Q('.000502'),'mark v')
base=[tuple(map(Q,row.split())) for row in ['.000493 .000029 .098','.000769 .000004 .184',
     '.001315 .000004 .315','.002255 .000006 .539','.003869 .000010 .923','.006639 .000017 1.583']]
d,V,clock=Q('.00026'),Q('.000501'),Q(0)
for n,(u,v,t) in enumerate(base):
    a,b=(Q('.000342'),Q('.000502')) if n==0 else (d+Q('1.70')*V,s*d+V)
    need(a+Q('1e-9')<Q('.006') and (n==0 or b+Q('1e-9')<Q('.0005')),'mark cone')
    clock+=128*(Q('1.33')*a+Q('.61')*b)
    d*=high
    V*=Q('.054')
    need(d+Q('1.70')*V<u and s*d+V<v and clock<t,('true stage box',n+1))
# The local fits and known true crossings must meet the same mark.
initial=ints(uni[2],3)
needed=Q('.0832')
for n,(_,_,clock) in enumerate(base):
    if n==0:
        sep=needed+sum(a*ab(x) for a,x in zip(map(Q,('18.8351','79.7513','2.516')),initial))
    else:
        a,b,t=base[n-1]
        sep=needed+t+Q('158.211')*a+Q('65.886')*b
    need(sep+clock<4,'same mark')
need(Q('.00065')*128==needed,'projection')
need(128*(Q('1.33')*Q('.006')+Q('.61')*Q('.0005'))+Pmax<1596,'time cap')
# True box x=-1, -4.32<H<-4.29, -8.95<y<-8.94, then stay in
# [-1.4,-.6] x [-4.4,-4.2] x [-9.1,-8.8] for at least four units either way.
need(Q('4.4')+hi('-.6')/128+32768*hi('-8.8')<10,'mark speed x')
need(1+Q('4.4')/128<Q('1.04') and hi('-.6')<1,'mark speed H')
need(128*(hi(Q('8.5')/640)-1)<2,'mark speed y')
need(Q(4,128)*10<Q('.4') and Q(4,128)*Q('1.04')<Q('.08') and Q(4,128)*2<Q('.14'),'mark barrier')
print('PASS both index rules, six true marks and crossing identity')

# Lower ambiguity certificate. Divide coordinates including the clock
# difference by j. The polygon with p=.000192 contains both cases.
panels={int(x.split()[1]):ints(x,3) for x in load('shadow') if x.startswith('panel ')}
need(sorted(panels)==list(range(-1592,1600,2)),'panel coverage')
a0,lag=Q('.000192'),Q('.224')
need(Pmax+Q('.014')+2*lag<1592,'initial past')
need(Q('.000103')*128<Q('.014'),'projection clock')
need(Q('.04')>Q('.0045') and Q('12.46')*128+1<1600,'full flights')
need(2*max(lag,230*Q('1.009')*edges[-1]-lag)<Q('.5'),'clock padding')
def bound(L,panel):
    u,v,t=panel
    corners=[(0,0),(a0,0),(L,220*(L-a0)),(L,230*L)]
    return max(abs(x*h+(m-lag)*r)+s*x*ab(v) for x,m in corners for h in u for r in t)
early=max(abs(x*U-lag*vel) for i,(u,_,t) in panels.items() if i<0
          for x in [0,a0] for U in u for vel in t)
need(early<small/2,'initial prefix')
print('PASS ambiguity for the initial segment',up(early))
stages=[1340,1220,1170,1070]
for stop,edge in zip([1598]+stages,edges):
    L=Q('1.009')*edge
    peak=max(bound(L,panels[i]) for i in range(0,stop+1,2))
    need(peak<small/2,('shadow',edge,peak))
    print('PASS ambiguity up to offset',stop,'normalized cap',up(L,9),'bound',up(peak))

# Only the smaller mark boxes of PHASE_PROOF and the first box of
# review/max/REVIEW are needed. The last observation uses a different
# index for each row and each measurement convention.
lines=[x for x in uni if x.startswith('limit ')]
limits={(int(x.split()[1]),int(x.split()[2])):ints(x,3) for x in lines}
need(len(lines)==len(limits)==8,'all limits')
cells=['1.02 to 1.13','1.13 to 1.31','1.31 to 1.41','1.41 to 1.752']
loTimes=[1335,1215,1165,1065]
hiTimes=[2850,2790,2725,1495]
widths=[]
for h,cell in enumerate(cells):
    need(loTimes[h]<stages[h]-Q('1.2'),'lower clock')
    for j,ends in [(1,[9152,9088,9024,7808]),(2,[10752,10688,10624,9344])]:
        end=ends[h]
        x,v,_=map(ab,limits[j,end])
        need(base[1][0]+x+Q('1e-9')<Q('.0015') and base[1][1]+v+Q('1e-9')<Q('.00025'),'section')
        U=(x+Q('1.70')*v)*high**(j+1)/(1-Q('1.70')*s)/j
        threshold=Q('.991')*edges[h]
        need(U<threshold,('decision',j,cell))
        need(end+32+Q('1.2')-(j+3)*Pmin<hiTimes[h],'upper clock')
        print('PASS decision',j,cell,'last index',end//64,'required',up(U),'available',up(threshold))
    widths.append(hiTimes[h]-loTimes[h])
need(max(widths)==1575<Pmin,'subperiod interval')
print('PASS maximum bracket width',max(widths),'below one revolution')

# Separate sufficient condition on six observations.
m,M=Q('-6.56'),Q('-6.50')
def Dlow(z):return 1+256*lo(z)
def Dup(z):return 1+256*hi(z)
L,U=Q('1.313'),Q('1.435')
eps=Q('.019')
h=64
A=hi(Q('0.1'))
d=(hi((M-m)/640)-1)/(lo(Q('.1'))-1)
need(d<1 and lo(eps/10)*(1-d)>1+A*d,'successive anchors')
need((A-1)*10<Q('1.06') and Q('1.1')*512/640*hi(Q('.055'))<Q('.94'),'excursions')
need(Dup(M)<2 and Dlow(m)*(1-eps)-Q(192,8192)>L and Dup(M)*(1+eps)+Q(192,8192)<U,'state')
C=Q('.94')
Hp=C*(1-L/Dup(M))/(1-C*L/4)
Hm=C*(U/Dlow(m)-1)/(1-C*U/4)
need(Hp<Q('.071') and Hm<Q('.076'),'heights')
w,q,j=Q('.657'),Q('.075'),Q('.601')
need(max(1-L/Dup(M+Q('.071')),U/Dlow(m-Q('.076'))-1)<q,'q')
eta=(M-m)/h
need(640*eta/(1-eta)<j and L*257/513>w and U<2,'entry')
r=w-Q('.501')*(1+q)
T=Q('.000062')*(1-w)/(w-Q('.501'))+Q('.00000025')
energy=(w*q*q/(2*(1-q)*r)+T*j+Q('.0001')+2*T*T/Q('.000061'))/Q('.00155')+Q('.504')*j*j+j*q/(4*r)
need(r>0 and energy<Q('11.673')<Q('16.8'),'energy')
lines={int(x.split()[1]):ints(x,1)[0] for x in load('record') if x.startswith('1 ')}
for t in range(36224,36545,64):
    a,b=lines[t]
    need(m+Q('.010')<a<=b<M-Q('.010'),'six-reading example')
print('PASS six-reading equilibrium criterion, upper energy quotient',up(energy))
