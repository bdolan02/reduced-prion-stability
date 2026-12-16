"""Elementary arithmetic supplement, 16 December 2026 JST.

Run python3 -I -B constants.py. No integration or file inputs.
Periods and mark intervals come from periodic-fold/disk.txt, central r=10.
All displayed decimals in assertions are rationals.
"""
from fractions import Fraction as F
from math import gcd

assert __debug__
P = (F("1587.24475524019644614681"), F("1587.24475524019644615375"))
T = (F("1839.86715466816844064559"), F("1839.86715466816844065254"))
ys = (F("-8.94470437900161517867"), F("-8.94470437900161517861"))
ya = (F("-10.08879699258467475198"), F("-10.08879699258467475192"))


def exp_bounds(x):
    """Closed Taylor bounds through order 64 and geometric tail, 0 <= x <= 11."""
    x = F(x)
    assert 0 <= x <= 11
    s = t = F(1)
    for j in range(1, 65):
        t *= x/j
        s += t
    return s, s + t*x/65/(1-x/66)


def lower(x):
    return exp_bounds(x)[0]


def upper(x):
    return exp_bounds(x)[1]


def K_lower(abs_y):
    return 32768/upper(abs_y)


def step_lower(abs_y):
    k = K_lower(abs_y)
    return k*(1-F(13,128))/(1+k/128)


def f_max(z):
    # If -z <= a <= z, this upper bounds the error
    # 128*(exp(a/640)-1) - a/5 by the Taylor remainder.
    return 64*upper(z/640)*(z/640)**2


def area(a, b, c, t):
    return a*t + b*t**2/2 + c*t**3/3


ul = (F(".532957374884"), F(".532957374885"))
lt = (F("2.302585092994"), F("2.302585092995"))
assert upper(ul[0]) < F("1.70396412517468359158")
assert lower(ul[1]) > F("1.70396412517469805683")
assert upper(lt[0]) < 10 < lower(lt[1])
assert F("2978.18330") < P[0]/ul[1] < P[1]/ul[0] < F("2978.18331")
assert F("6857.52047") < P[0]*lt[0]/ul[1] < P[1]*lt[1]/ul[0] < F("6857.52048")
print("PASS  natural-log and decimal slopes in (2978.18330,2978.18331) and (6857.52047,6857.52048)")
assert lower(".7") > 2 and lower("5.6") > 257
assert upper(4) < 128
assert K_lower("7.9") > 12
assert F("4.4") < lower("1.5") <= upper("1.5") < F("4.5")
assert F(12)*(F("4.4")-F("2.5"))/(1+F(12,128)*F("4.5")) > F(".21")*12**2/2
assert upper(F(12,640))/5 < F(".21")
print("PASS  y < -6.4 by the reverse integral bound on both return boxes")

assert step_lower("9.5") > F("2.1") and step_lower("10.25") > 1
assert f_max(F("8.5")) < F(".012")
assert f_max(F("3.5")) < F(".002")
D1 = area(F("8.5"), F("-6.4"), F(".55"), F(4))/5 + 4*F(".012")
D2 = area(F(".75"), F(-3), F(".55"), F("2.5"))/5 + F("2.5")*F(".002")
assert D1 < -1 and D2 < F("-.9")
assert ys[1] + D1 < F("-9.5")
for h in [F(2), F(4)]:
    for t in [F(0), F("2.5")]:
        assert -1-F("6.4")*h+F(".55")*h*h + (F("-5.3")+F("1.1")*h)*t <= F("-9.5")-3*t
assert P[0]/128 > F("6.5")
print("PASS  y < -10.25 somewhere on S, two integral bounds", D1, D2)

speed = F(".055")
assert upper(F(34,640)) < 1+speed
assert gcd(2375,2753) == 1
assert max(abs(2753*p-2375*t) for p in P for t in T) < F(".32")
assert T[1]/(2*2753) + F(".32") < 1
assert ys[0] - ya[1] - speed > 1
assert F("-10.25") - ya[0] + speed < F("-.1")
print("PASS  speed < .055, both opposite comparison signs within 2753 S turns")

# Consecutive Farey neighbors enclosing the entire period quotient.
a,b,c,d = 19206864941,22263787505,3502285175,4059701214
assert b*c-a*d == 1
assert F(a,b) < P[0]/T[1] <= P[1]/T[0] < F(c,d)
assert b+d == 26323488719 and 10**11*26*12/P[0] < b+d
assert F("2.67") - T[1]*speed/54 > F(".79")
assert F("8.31")/2 - P[1]*speed/26 > F(".79")
assert gcd(19,22)==1
assert max(abs(22*p-19*t) for p in P for t in T) + T[1]/44 < 81
assert F("-16.66") + F("10.089") + 81*speed < -2 and ya[0] > F("-10.089")
assert F("2.67") - F(".055") > F(".79")
print("PASS  tighter-chart margins for a 22-turn comparison and grids of step up to 10^11")
print("PASS  P/T has rational denominator at least", b+d, "if rational")
print("      The arbitrary-grid corollary additionally needs the stated cycle extrema.")


def det(rows):
    (a,b,c),(d,e,f),(g,h,i)=rows
    return a*(e*i-f*h)+b*(f*g-d*i)+c*(d*h-e*g)


def check_grid(rows, target):
    assert abs(det(rows)) == 1
    residual = F(0)
    for n,k,l in rows:
        residual += max(abs(1024*n-k*p) for p in P)
        residual += max(abs(1024*n-l*t) for t in T)
    residual /= 2
    assert residual < target
    count = sum(abs(n) for n,_,_ in rows)
    print("PASS  grid residual <",target,"across at most",count,"steps of size 1024")
    return residual


wide = check_grid([(30029,19373,16713), (93959,60617,52294),
                   (189792,122443,105631)], F("6.5"))
assert ys[0]-ya[1] - wide*speed > F(".78")

fine = check_grid([(113292516047,73089884877,63054300490),
                   (179565278503,115845300216,99939196545),
                   (288291888125,185989522073,160452287379)], F(".005"))
assert 2*fine*speed < F(".00055")
assert upper(".00099") < F("1.001")
print("PASS  grid visibility and finite-resolution near-equality margins")
