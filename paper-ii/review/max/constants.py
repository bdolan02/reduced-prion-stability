"""Scalar checks only. No solver, proof code or time-step streams are run."""
from fractions import Fraction as Q
from math import factorial

if not __debug__: raise RuntimeError("assertions required")

def lo(t,n=36):
    t=Q(t)
    assert t>=0
    return sum(t**i/factorial(i) for i in range(n+1))

def hi(t,n=36):
    t=Q(t)
    assert 0<=t<n+2
    return lo(t,n)+t**(n+1)/factorial(n+1)/(1-t/(n+2))

def times(B,z):
    return tuple(sum(x*y for x,y in zip(row,z)) for row in B)

def verify(B,u,v,tag):
    w=Q("1e-9")
    z=(Q(u)+w,Q(v)+w)
    for j in (1,2):
        z=times(B,z)
        a,b=(c+w for c in z)
        assert a<Q(".006") and b<Q(".0005")
        print("PASS",tag,"mark",j,"upper |u|",a,"upper |v|",b)

B=((Q("1.734"),Q("2.88")),(Q(".027"),Q(".084")))
B2=((Q("1.709"),Q("2.796")),(Q(".004"),Q(".047")))
verify(B,".0015",".00025","published bounds")
verify(B,".001",".0005","published bounds")
verify(B2,".0012",".0005","tight one-turn bounds")
assert Q("2.214")**2*Q(".008") == Q(".039214368")
assert Q("2.214")**2*Q(".008")+Q("1e-9") < Q(".04")

# Horizontal cone, monotonicity and secants of the confined graph.
assert Q("1.67")-Q("2.88")/6>1
assert Q(".027")*6+Q(".084")<Q(".25")
assert Q("1.704")*Q(".04")-Q(".013")>Q(".04")
assert Q(".002")+Q(".095")*Q(".09")**2/(1-Q(".3")*Q(".09"))<Q(1,512)+Q(".04")/16
assert Q("1.67")>6*Q(".027") and Q("2.69")>6*Q(".084")
def diff(r):
    return r*(Q("1.67")-Q(".027")*r)-(Q("2.88")+Q(".084")*r)
# diff concave, positive on [1.877,6]. Supremum G satisfies diff(G)<=0.
a,b=Q("1.418"),Q("1.877")
assert diff(b)>0 and diff(6)>0
assert (Q("2.69")-b*Q(".084"))/(Q("1.734")+b*Q(".027"))>a
assert Q(".90")<a/(1+Q(".403")*a)<b/(1+Q(".403")*b)<Q("1.07")
for u,v in [(".0015",".00025"),(".001",".0005"),(".0012",".0005")]:
    assert Q("1e-9")+b*(Q(v)+Q("1e-9"))<Q(u)
w=Q("1e-9")
assert diff(b)==Q(".001797517")
assert w+b*(Q(".0005")+w)==Q(".000938502877")<Q(".00094")
print("PASS global graph secants, full slice intercept < .00094")

def tight(r):
    return r*(Q("1.699")-Q(".004")*r)-(Q("2.796")+Q(".047")*r)
l,h=Q("1.646"),Q("1.6998")
assert Q(".000081834")<Q(".000082")<Q(".0005")
assert Q(".034")-Q(".004")*b>0
assert tight(h)==Q(".00051231984") and tight(b)>0
assert Q("2.768")+Q(".034")*l-(Q("1.709")+Q(".004")*l)*l==Q(".000112736")
assert w+h*(Q(".0005")+w)==Q(".0008499026998")<Q(".00085")
assert Q(".989")<l/(1+Q(".403")*l)<h/(1+Q(".403")*h)<Q("1.009")
print("PASS tight graph slopes 1.646 to 1.6998, physical slopes .989 to 1.009, intercept < .00085")

# Initial, terminal and energy bounds.
m=Q(1,128)
d=Q("4.35")
assert Q("4.304472026")+Q(".04")+m/lo(1)<d
assert Q("8.944704379")+Q(".403")*Q(".04")+Q(".004")<9
assert Q("8.944704379")-Q(".403")*Q(".04")-Q(".004")>8
assert d*d/(2*(1-m*d))<10<lo("2.9",4)-Q("3.9")
assert (5+m)**2/2+Q("1.1")<Q("21.5")
assert Q("21.5")>Q(79,8) and Q("21.5")-9>-Q("1.001")
assert 1+m*m/2<Q("1.001")
assert 3*Q("12.34")>37
assert 37-6>2*Q("12.46")
assert 37-33-Q(1,249)>0 and 8-Q(1,249)>0
assert Q(".01")/Q("2.49")==Q(1,249)
print("PASS initial state, bracket and transfer allowances")

# Elementary upper bounds used in CONTACT §§1,3–4 and in the graph of maxima.
g,h=Q(".00155"),Q(".0016")
assert g<Q(1,640)<h
assert lo("8.525")-Q("9.525")>5029 and hi(Q(273,32))<5100
assert 128*hi(37*h)<140 and 37>Q(273,32)+28
assert 126*m-1+1/lo("4.5")<0 and 32768/lo("4.5")<365
assert 1+256/lo("4.5")<lo(Q(11,8))
assert hi("5.5")<256 and lo("5.57")>257
assert Q("8.525")+Q("5.57")<Q("14.1")
assert hi(h*Q("14.1"))-1<Q("1.02")*h*Q("14.1")
assert Q(1,4)-Q(1,96)>Q("1.02")*h*Q("14.1")**2/2
assert lo(Q("1.39")/2)>2
assert 1-76*m-m*m>Q(".4") and Q(".4")-128*m**3>Q(".399")
assert Q(".9")*m*Q(".4")/(Q(".4")+77*m**3)>Q(".0069")>32768/lo("15.5")
assert lo("2.4")>10
assert g*Q("96.5")**2*(Q(1,2)+g*Q("96.5")/6)>76*m*11+52*m*Q(11,8)
# Phi(128) from the lower atanh series log 2.
loglo=2*sum(Q(1,3)**(2*i+1)/(2*i+1) for i in range(12))
assert (1-loglo)/m**2<5028
assert sum((76*m)**n/n for n in range(2,65))/m**2>5028
print("PASS peak, height, speed and stationary domain constants")


# Read the retained outputs only, and verify each strict decimal comparison.
from hashlib import sha256
from pathlib import Path
import re
here=Path(__file__).resolve().parent
import sys
public=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else here.parents[2]
phase=here.parents[1]
old=public/'witness-count/charts.txt'
new=phase/'results/charts.out'
record=(phase/'results/history.out').read_text()
assert ''.join(re.findall(r"^PASS ([0123NP]) - leaves ",record,re.M))=='0123NP'
assert 'PASS all six roots' in record and 'PASS maximum checks' in record
assert 'PASS original transcript SHA256 '+sha256(old.read_bytes()).hexdigest() in new.read_text()
def tile(path,pairs):
    text=path.read_text()
    if path==new:
        # The second, narrower tile is a distinct auxiliary calculation.
        assert text.count("S narrow tile,")==1
        text=text.split("S narrow tile,")[0]
    assert text.count("S tile 0\n")==1
    segment=text.split("S tile 0\n")[1].split("  P-1.704u")[0]
    for tag,(x,y) in pairs.items():
        match=re.findall(r"(?:^|\s)"+tag+r" \[([0-9.-]+), ([0-9.-]+)\]",segment)
        assert len(match)==1,(tag,segment)
        a,b=map(Q,match[0])
        assert Q(x)<a<=b<Q(y),(tag,x,a,b,y)
    print("PASS exact decimal rounding on",path.name,', '.join(pairs))
tile(old,{"Pu":("1.67","1.734"),"Pv":("-2.88","-2.69"),
          "Vu":("-.027",".027"),"Vv":("-.084",".084"),
          "V":("-.002",".002"),"T":("12.34","12.46")})
tile(new,{"Pu":("1.699","1.709"),"Pv":("-2.796","-2.768"),
          "Vu":("-.004",".004"),"Vv":(".034",".047"),
          "V":("-.000082",".000082"),"T":("12.34","12.46")})
shown=re.search(r"energy cap \[([0-9.]+), ([0-9.]+)\] x witness \[([0-9.]+), ([0-9.]+)\]",new.read_text())
a,b,c,d=map(Q,shown.groups())
assert a<=b<Q("21.5") and d>=c>Q("2.9")
print("PASS prefix display and six-root history labels")
