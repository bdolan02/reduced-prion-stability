"""Check the arithmetic and evidence used in Paper II with the standard library.

Run from anywhere, with assertions enabled. From paper-ii:
    python3 -I -B qa/check_paper.py
An optional argument selects another study directory, containing results/.
This checks reported bounds and implications. It does not integrate the ODE.
"""
from csv import DictReader
from math import factorial
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from subprocess import run, PIPE
import sys
import re

if not __debug__ or len(sys.argv) > 2:
    raise SystemExit(__doc__)

paper = Path(__file__).resolve().parents[1]
study = Path(sys.argv[1]).resolve() if len(sys.argv)==2 else paper
def lines(name):
    return (study / name).read_text(encoding="utf8").splitlines()

def boxes(s):
    return [tuple(map(F, m)) for m in re.findall(r"\[([-.0-9]+), ([-.0-9]+)\]", s)]

def inside(box, left, right):
    assert F(left) < box[0] <= box[1] < F(right), (box, left, right)

def sup(box):
    return max(map(abs, box))

def unique(rows, prefix):
    r, = [s for s in rows if s.startswith(prefix)]
    return r

def tab(name):
    return list(DictReader(lines("tables/" + name + ".csv")))

# These are separate checks of deductions from common flow enclosures.
for rel in ("reader/read_check", "analysis/rotation_audit",
            "numerical/check_decisions", "numerical/check_phase"):
    prefix = paper / "review" / rel
    cmd = [sys.executable, "-I", "-B", prefix.with_suffix(".py"), study]
    process = run(cmd, check=True, stdout=PIPE, cwd=prefix.parent)
    assert process.stdout == prefix.with_suffix(".out").read_bytes(), rel
    print("MATCH", rel, sha256(process.stdout).hexdigest(), flush=True)

# This older audit computes indices at the exact response zeros directly
# from the curvature bounds. It also checks all 2,080 time intervals.
audit = study / "review/max/examples/check.py"
data = run([sys.executable, "-I", "-B", audit], cwd=study, stdout=PIPE, check=True).stdout
assert b"PASS alternate curvature estimate" in data and b"PASS entire CSV count 2080" in data
print("PASS alternate root calculation and all example time endpoints")

for stem, n, nature in (("seed",600,"saddle"),("aseed",720,"attractor")):
    r = lines("results/"+stem+".out")
    assert r[0] == f"dimension 3 panels {n} order 56 radius 10^-46"
    assert r[-2:] == [nature, "PASS"]
    for k in range(1,4):
        assert boxes(unique(r, "row "+str(k)+" "))[0][1] < 1
    expected = {"seed":("1587.244755240196446150","1587.244755240196446151"),
                "aseed":("1839.867154668168440649","1839.867154668168440650")}
    assert boxes(unique(r,"period "))[0] == tuple(map(F,expected[stem]))
period = boxes(unique(lines("results/seed.out"),"period "))[0]
phase = lines("results/phase.out")
lam, nu = boxes(unique(phase, "Lambda "))
inside(lam,"1.70396","1.704")
inside(nu,"0.04054","0.04055")
slopes = boxes(unique(phase, "PASS signs +236 -264 derivative -11 +1 "))
inside(slopes[0],"-.41","-.35")
inside(slopes[1],"3.0","3.3")
offsets = boxes(unique(phase, "Return offsets "))
bounds = (".000340", ".000408", ".000490", ".000103")
assert len(offsets) == len(bounds)
for b,bound in zip(offsets, bounds):
    assert sup(b) < F(bound)
assert F(8900,128)*F("1e-6") < F(".000070")
print("PASS shooting summaries, period citations, signed cover and projection offsets")

# The three derivative inequalities are monotone on the required ranges.
assert F("1.586")-2*F(".027")*6 > 0
U=F("1.877")
assert F("1.586")*U-F(".027")*U**2 > F("2.88")
C=F("1.6998")
c=F("1.646")
assert F("1.652")-2*F(".004")*U > 0
assert F("1.652")*C-F(".004")*C**2 > F("2.796")
assert F("1.675")*c+F(".004")*c**2 < F("2.768")
s=F(".403")
assert F(".989") < c/(1+s*c) < C/(1+s*C) < F("1.009")
assert F(".590") < 1-s*F("1.009") < 1-s*F(".989") < F(".602")
h=F("1e-9")
assert (1+s*c)*(F(".0005")-h)>F(".0008")
assert U*(F(".0005")+h)+h < F(".00094")
charts = lines("results/charts.out")
pu,pv,vu,vv=boxes(charts[7])
for box,lo,hi in [(pu,"1.699","1.709"),(pv,"-2.796","-2.768"),(vu,"-.004",".004"),(vv,".034",".047")]:
    inside(box,lo,hi)
assert sup(boxes(charts[6])[1]) < F(".000082")
assert sup(vu)*F("1.70")+sup(vv) < F(".054")
for x,y in [(".001",".0005"),(".0015",".00025")]:
    a,b=F(x)+h,F(y)+h
    for _ in range(2):
        a,b=F("1.734")*a+F("2.88")*b,F(".027")*a+F(".084")*b
        assert a+h<F(".006") and b+h<F(".0005")
energy,xhit=boxes(charts[1])
assert energy[1] < F("20.936") and xhit[0] > F("2.9") and F("12.34")*3 > 37
assert F("4.35")**2/(2*(1-F("4.35")/128)) < 10
assert sum(F("2.9")**k / factorial(k) for k in range(7)) - 1 - F("2.9") > 10
history = lines("results/history.out")
assert [row.split()[1] for row in history[:6]]==list("0123NP")
assert "reverse endpoint time <33, barrier endpoint time <6" in history[-1]
print("PASS section slopes, secants, tight chart, three flights and six history domains")

# Use only the first pair of small patches, as specified in Certificate 9.
bends = lines("results/bends.out")
bends = bends[:bends.index("PASS both finite tangencies")]
patch = [boxes(x) for x in bends if x.startswith("Y ")]
signed = [boxes(x)[1] for x in bends if x.startswith("signed speed ")]
roots = [boxes(x) for x in phase if x.startswith("root panel ")]
assert len(roots) == len(signed) == len(patch) == 2
ranges = [("-.2781","-.2768","-.3803","-.3802","-3015","-3001",".004"),
          ("-.13642","-.13641","3.1727","3.1728","177.59","177.62",".00025")]
intervals = tab("intervals")
assert len(intervals)==8
edges = lines("results/edges.out")
for i in range(2):
    y,b2,angular=patch[i]
    a,b,c,d,e,f,g=ranges[i]
    inside(b2,a,b)
    inside(angular,c,d)
    inside(signed[i],e,f)
    assert sup(y)<F(".000006") and sup(roots[i][3])*F("1e-6")<F(".000066")
    assert max(abs(F(e)),abs(F(f)))*F("1e-6")<F(g)
    theta=roots[i][0]
    for n in range(6,10):
        row,=[x for x in intervals if int(x["band"])==i+1 and int(x["n"])==n]
        def pair(key):
            return tuple(F(row[key+"_"+end]) for end in ["lo","hi"])
        left,right=pair("basin_left"),pair("basin_right")
        assert left[1] < theta[0] < theta[1] < right[0] and pair("response_zero")==theta
        for j,sign in enumerate(("+-","-+")[i]):
            edge,m1,m2=boxes(unique(edges,f"band {i+1} n {n} sign {sign} "))
            assert edge == (left,right)[j] and min(m1[0],m2[0])>0
            scale = (1 if sign=="+" else -1)*10**n
            ratios=sorted([(edge[0]-theta[1])*scale,(edge[1]-theta[0])*scale])
            inside(ratios,e,f)
        if n==6:
            width=right[0]-left[1],right[1]-left[0]
            inside(width,*((".0060155839",".0060155843"),(".0003552109",".0003552113"))[i])
print("PASS both curvatures and directions, signed displacement ranges, all 16 edges and widths")

modes = lines("results/modes.out")
for name,roots_ in [("neutral",[30,311]),("unstable",[33,267]),("stable",[13,422])]:
    found=[x for x in modes if x.startswith("root "+name+" ")]
    assert [int(x.split()[2]) for x in found]==roots_
    assert abs(roots_[1]-roots_[0]-256)>1
    for x in found:
        slo,shi=boxes(x)[1]
        assert slo*shi>0
    assert unique(modes, "total "+name+" ").endswith("roots 2")
assert unique(modes,"alias first ")=="alias first 172..178 second 428..434"
growing,contracting=boxes(unique(modes,"alias candidates 11 "))
assert growing[0]>41 and contracting[0]>F(".026")
assert all(x<172 or 178<x<428 or x>434 for x in [210,480])
print("PASS six non-antipodal modal zeros, eleven phase pairs and two determinant bounds")

# For k<0, the right endpoint of Lambda^k uses the lower Lambda bound.
assert lam[1]**12 < 1000 and F(192,1)/lam[0]**10 < F("1.02")
assert lam[0]**-30 < F(".2")
assert F(".0107")*lam[0]**-30*lam[0]/(lam[0]-1)<F("1e-8")
assert F(".0107")*2*10**6/lam[0]**63*lam[0]/(lam[0]-1)<F("1e-9")
assert 507*16+5*512==10672
assert 507*16*32+5*512==262144
mean=lines("decision/mean.out")
lower,upper=map(F,re.findall(r"-\d+\.\d+",unique(mean,"all-gap mean offset ")))
inside((lower,upper),"-6.363","-5.417")
other=boxes(unique(lines("review/analytic/length/bounds.out"),"All-d bound "))[0]
inside(other,"-6.385","-5.404")
for left,right in [("-6.385","-5.404"),("-6.363","-5.417")]:
    assert max(abs(F(t)+F("5.90")) for t in [left,right]) < F(".5")
print("PASS phase weights, two estimates of the mean, half-turn and truncation bounds")

# Same trigger row for both signs. The exact width and printed width differ.
root2 = [r for r in tab("decision_examples") if
         (r["start"],r["exponent"],r["m"]) == ("root2","6","2")]
assert len(root2)==2 and {r["sign"] for r in root2} == {"1","-1"}
for r in root2:
    assert r["row_lo"]==r["row_hi"]=="2" and r["index"]=="29"
    assert 47344 < F(r["time_lo"]) < 47345 and 48919 < F(r["time_hi"]) < 48920
    assert (r["time_lo"],r["time_hi"])==("47344.142931","48919.142932")
assert 2790-1215==1575 and 48920-47344==1576
assert 9152-6016==49*64 and 10880-9216==26*64
print("PASS exact row 2 width, outward whole-unit rounding and sample counts")

print("PASS Paper II arithmetic checks")
