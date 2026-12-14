# A single integer proof for the earlier intervals

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

This is an alternative verification of the earlier global attraction theorem on the line in [the main proof](../THEOREM.md). The five earlier calculations covered the region between the small-exponent proof and $1/1250$. Here we check that region again using **one set of comparison rules**, new subdivisions and fixed-point arithmetic. The older trajectory covers are unnecessary on this route. The comparison at $y=-18$ below reduces the range of the initial boxes.

**Claim.** There is no nonempty compact invariant set of positive states disjoint from the equilibrium for
$$
 1/131328\ \le\ \gamma\ \le\ 1/1250 .
$$
Together with the [energy result](../../periodic-fold/ENERGY.md) this gives global asymptotic stability on $0<\gamma\le1/1250$. We use [Pierre Gabriel’s reduced equations](https://doi.org/10.3934/mbe.2015.12.789), the parameters and chart of [Taprooted’s example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453), and the compactness, energy and section results listed below.

## 1. Which bounds depend on the lower endpoint?

Use the notation, time direction and two surfaces of [the upper strip](../../upper-strip/EXTENSION.md). All of its upper estimates use only $\gamma\le.000829$. We make three changes.

* For $M=\max x$, use the first row of [the attracting neighborhood theorem](../../first-loss/TRAP.md) to get $257e^M>3.86$ and hence $M>-4.25$. On $\gamma\ge1/2500$ the second row gives $257e^M>95$, hence $M>-1$. The new negative range satisfies $f(-4.25)<4$. Thus the bounds on $f(M)$, the negative-$X$ test, and the argument that $M\le3$ allows any low-$y$ point to force an admissible contact all still apply.
* Discard the estimate $x>-160$ at an admissible contact, which used $\gamma\ge1/1250$. Replace it with the comparison in §§2–3. The exclusion of $H\le-52$ used only $K<284$, $X>-128$, the energy comparison and the crossing distance of at least 18. These bounds still hold.
* Use the actual lower endpoint $g>0$ in the integrated comparison (4) and the actual upper endpoint in (5). The upper coefficient 132, the ceiling $c=-79/16$ and all upper tube constants remain valid. The entire starting exponent interval enters every Taylor step.

Thus an obstruction must have either an admissible contact or a maximum with $-18\le y\le-5.5$. In using the first assertion about $M$, we retain the restriction $\gamma\ge1/131328$ even though the first computational interval starts slightly lower.

## 2. An increasing height forces a contradiction

Consider a point with $y=-18$, $H\ge B$ and $x\le-u$ where $u\ge18$. In reverse time put
$$
 d=y-x,\qquad \eta=\frac{e^{\gamma d}-1-\gamma d}{\gamma},\qquad T=y+\eta.
$$
The earlier coordinate identity gives $T'=(e^{\gamma d}-1)(128+X)/D$. At a maximum of $T$ on the invariant set, $d=0$. Thus $T\le\max y<c$ and, wherever $y\ge-18$, $0\le\eta<15$. Until $d$ goes to zero from above,
$$
 y'=128(1-e^{-\gamma d}),\qquad
 \frac{d\eta}{dy}=\frac{e^{\gamma d}(128+X)}{128+K}-1,\qquad
 X'>m X-1.
$$
At the initial point $X\ge B-1/1024$ and $\eta\ge g(u-18)^2/2$ for any $0<g\le\gamma$.

For $d\ge0$ we first bound $y'$ from below by $C\sqrt\eta$. At fixed $\eta$, $z=\gamma d$ is the nonnegative root of $e^z-1-z=\gamma\eta$, so the smallest speed occurs at the smallest allowed exponent $g$. At $g$ we have $z\le\sqrt{30g}\le z_*<1/6$. Since
$$
 1-e^{-z}\ge z(1-z/2),\qquad e^z-1-z\le\frac{z^2}{2(1-z/3)}
$$
by the Taylor bounds and a geometric majorant, we can use any $C>0$ satisfying
$$
 C^2\le128^2(1-z_*/2)^2\,2g(1-z_*/3).
$$

Take one height increment $\delta=1/16$ with initial bounds $X\ge X_i$, $\eta\ge e_i\ge0$ and $K\le K_b$ throughout. Choose $-128<L\le X_i<128$. While $X\ge L$ and $d>0$, $\eta$ dominates the line from $e_i$ of slope $(L-K_b)/(128+K_b)$. This follows by monotonicity in $X,K$. Take any lower bound $e_{i+1}>0$ on its value at the end. Then the line joining $e_i$ to $e_{i+1}$ lies below the first line. The time required is bounded by
$$
 t_i=\frac{2\delta}{C(\sqrt{e_i}+\sqrt{e_{i+1}})} .
$$
This is the integral of the reciprocal lower speed along the second line. At $d=0$ initially, $e_i=0$ forces $L>K_b$ by the positive endpoint test. Hence $d'=(X-K)/D>0$ there. The integral stays finite even at this initial zero.

Require
$$
 X_i-L\ \ge\ (1-L/128)t_i.
$$
If the strict exit $X<L$ threatened, integration of $X'>mL-1$ before the first contact with $L$ would preclude even equality at any positive time up to $t_i$. The line for $\eta$ precludes a first return to $d=0$ at positive height increment. The integral bound forces arrival at the endpoint, including when $e_i=0$ by integrating from positive increments and taking the limit. We can therefore restart with $X_{i+1}=L$. Reaching $c$ after all 209 increments contradicts $y<c$.

## 3. Exact exclusions at the contact

The [edge table](edges.hpp) specifies 16 closed exponent intervals by integer edges in units of $1/2560000$ in $\gamma$, or $1/64$ in $q=40000\gamma$. Use the lower endpoint of each interval for $g$. The [comparison checker](flight.py) verifies the following four implications separately in every interval.

1. $B$ equal to the listed upper bound on $H$, $u=18$, forces arrival at $c$.
2. For each of $B=-52,-8,9$, taking $u$ equal to its corresponding listed bound on $-x$ also forces arrival at $c$.

Consequently, only three contact rectangles are needed in each interval. Split $H$ at $-8$ and $9$, from $-52$ to the listed upper bound. In each part take $-u\le x\le-18$ for its own $u$. All redundant closed faces are included. There is no need to assume that the contact lies in an eventual periodic itinerary.

For reproducibility, the integer scales in the script are $S=2^{20}$ for $X,K,C$ and $U=2^{30}$ for $\eta$. For the upper $K_b$ at height $j/16$, the degree-64 positive Taylor sum for $e^{-j/16}$ is a lower bound on its denominator. The script rounds up $z_*$ and down $C$. If the stored integers for $L,K_b$ are $l,k$, the increment in the energy lower bound is
$$
 \left\lfloor\frac{(l-k)U}{16(128S+k)}\right\rfloor .
$$
The two square roots are rounded down on scale $U$. If their integer sum is $r$ and the stored speed constant is $b$, the time upper bound used is $SU/(8br)$. The search for a suitable $L$ uses a finite budget. Every step must pass the inequality after clearing its positive denominators. The output [flight.txt](flight.txt) records all 64 resulting bounds.

## 4. Remaining closed boxes

For maxima, the first twelve panels use edges $-4.25,-1,2,3,4,5,6.5,9$. The other four use $-1,1,2,3,4,5,6.5,9$. Each uses $-18\le y\le-5.5$. Combined with §3 this makes ten roots per panel.

[The checker](check.cpp) supplies these exact input domains to the [integer checker](../fixed/README.md), with the phase and stage for the two original surfaces. No mark or upper-threshold exemptions can be used. Decisions have exactly the meanings in [§4 of the upper-strip proof](../../upper-strip/EXTENSION.md). The lower peak bound $-4.25$ is accounted for by the universal value 4 in the integer height comparison. [The proposal generator](propose.py) is a temporary adaptation of the upper search. Arbitrary suggestions still have to pass every integer enclosure and sign test.

Run from the repository root with Python 3.9 or later and a C++20 compiler supporting signed 128-bit arithmetic.

~~~sh
python3 -I -B fold-threshold/earlier/verify.py --jobs 2
~~~

The [driver](verify.py) checks all 16 panels, including every contact tree independently of the maxima. The [transcript](cover.txt) has one line for each of the 160 roots in panel order. Each line uses a two-digit panel index followed by the one-digit root index. The first contact in each panel has index 7. After the independent contacts have been excluded, every possible maximum is excluded too. The small-exponent result covers the remaining positive exponents below this calculation. See the [reproduction instructions](../VERIFICATION.md) for the two routes through the entire theorem.

| Starting surfaces | Roots | Terminal boxes | Validated steps | Maximum depth |
|---|---:|---:|---:|---:|
| Contacts | 48 | 880,722 | 40,299,763 | 23 |
| Maxima | 112 | 846,726 | 80,165,278 | 29 |
| Total | 160 | 1,727,448 | 120,465,041 | 29 |

There are 4,597 transfers from maxima to the already excluded contacts and none in the opposite direction. The [proposal program](propose.py) requests extra subdivisions on five small portions of the contact surfaces. The integer checker validates those bisections and both children just as it does elsewhere. It accepts no proposed state bounds without deriving them.
