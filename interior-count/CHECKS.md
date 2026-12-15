# Verifying the whole-space count

[bdolan02](https://github.com/bdolan02) · Computer-assisted mathematics with OpenAI Codex (GPT-6)

The [proof](README.md) concerns [Gabriel's limiting equations](https://doi.org/10.3934/mbe.2015.12.789) at the example of [Taprooted](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) with varying exponent. This guide explains the implications of each finite calculation. The local maps and the long trajectory comparisons serve different purposes.

## 1. Domain list

There are $3+4+245\cdot3=742$ global domains. Every interval in the inputs is closed. The parameters remain constant throughout each trajectory.

* **N and P.** Use the [stationary domains](ESTIMATES.md#2-stationary-graph) in $(x,h,q)$.
* **B.** Use $s\in[0,1]$, $z_0\in[-1,1]$ and the same enlarged $q$ interval as N and P. Set $x=-1,\ H=sH_b(q),\ y=Y_b(H,q)+z_0/16$. This covers [the entire outer set](ESTIMATES.md#4-a-closed-outer-region), including its $H=0$ edge.
* **L1, L2, U1, U2.** Use $s\in[0,1],\ z_0,t\in[-1,1]$, and take $q$ affine in $t$, increasing from the lower to the upper endpoint of the selected end row in [§1](README.md#1-the-remaining-interval). The digit selects the type of domain below.
* **Middle.** Concatenate digit 0, 1 or 2 with the decimal index $i$ from 0 through 244 without padding. Thus 00, 10 and 20 use the first row. Use the same unit box as at the ends and map $t$ to $q$ using row $i$ of [rows.txt](rows.txt).

Use the [strip coordinates](README.md#3-the-comparisons-in-coordinates) and $x=-1$ in the last two groups. Domain type 0 uses $\xi=s,\ u=-r-sL$ on $D_-$. Type 1 uses $u=r+s(H_c-H_S-r)$ on $D_+$. In both cases use $H=H_S+u$, multiply the specified width by $z_0$ to get $z$ and solve the definition of $z$ for $y$. The [rational inequalities](geometry.py) ensure these parameterizations have the claimed range. Type 2 takes
$$
        H=\ell_0+(s-1/2)\cdot 5/2,\qquad
        y=Y(H)+.075z_0.
$$
By [the entrance bound](ESTIMATES.md#3-the-entrance-set), this includes the whole of $\mathcal W$. Only points of $\mathcal W$ are needed. Code S below permits the omission of a box proved disjoint from it.

## 2. Global terminal tests

An uppercase letter refers to the terminal code, independently of the input name. In the following table “transfer” means a point on the same complete orbit in the compact invariant set. It is reached by a finite number of signed time steps and, for section conclusions, the projection in §3. There is no requirement of a first return in this table.

| Code | Input | Necessary implication or exclusion |
|---|---|---|
| A–K | N, P | Contradiction, with the meanings and substitutions below |
| L | N, P | $C\le30$ at the starting box and transfer to $\mathcal W$ |
| M | N, P, B, 1, 2 | Transfer to $\mathcal B$, with $C\le30$ from N or P, strictly larger $H$ from B |
| N | 0, middle 2 | Transfer to $D_-$, with strictly smaller $\lvert u+g\rvert$ from 0 |
| O | N, P, 1, 2 | Transfer to $D_+$, with $C\le30$ from N or P, strictly larger $u$ from 1 |
| P | B, 0, 1, 2 | Transfer to $\mathcal E>30$ |
| Q | 0, middle 2 | Transfer to $R_A$ |
| R | 2 | Transfer to $R_S$ for a middle row, or $R$ for an end row |
| S | 2 | Starting box misses $\mathcal W$ |
| T | 2 | Transfer to $\mathcal W$ with strictly smaller $J$ |

**Stationary exclusions.** Apply the [earlier code table](../longer-recovery/VALIDATION.md#3-local-tests-on-the-stationary-surface) with the [present constants](ESTIMATES.md). A uses the lower energy bound. B contradicts the sign of $B$, the height ceiling or the height floor at the maximizer. C and I enter the equilibrium trap. D and K contradict the direct and cleared curvature inequalities. E, F and H give bounds or flight and speed contradictions, G exceeds the initial energy ceiling on the same trajectory, and J contradicts $y+C>-1.001$. The program may use a smaller peak cap $M_0$ only after checking $\mathcal E(M_0,0)>C$ for the energy with variables $(x,h)$. Its potential is increasing on the relevant positive range. As before, this justifies the selected height row only together with its checked power sum. For B as a terminal letter, the test $365B<A$ is valid without uniform positivity on the whole box since every actual stationary candidate requires $B>0$.

**Transfers from a maximum.** In L, M and O on N or P the energy cap uses the original box. M has no comparison of section heights in this case. For O from a stationary point, the verifier tests all applicable rows. For every middle row that could intersect the current $q$ box it substitutes $t=(2q-q_{\rm left}-q_{\rm right})/(q_{\rm right}-q_{\rm left})$ in the polynomials and tests the positive strip, with no comparison of heights. It skips a row only on strict disjointness of the outward intervals. If the lower endpoint reaches down to $133/4$ or less it tests the lower end chart. If the upper endpoint reaches $2717/32$ or more it tests the upper end chart. All evaluations use the **whole** input box. Where this extrapolates a polynomial outside a row, only the resulting inequalities on its intersection are used. Thus one may fix any applicable row at a join. This test uses the row data checked in §1. No assumption about the success of the local return map outside its row is needed.

**Strict comparisons.** In N on type 0 the checker encloses the difference and sum of the old and new translated coordinates $u+g$. Their product is the change of the square and is negative by opposite strict signs. For T, use
$$
 J=\max_{\varepsilon=\pm1,\ j\in\{0,-3\}}
          \big(\varepsilon z+j(u+g)/25\big).
$$
For each of the four *new* affine expressions at least one of the four *old* expressions strictly dominates it on the box. The old expression may depend on which new one is tested. This proves strict decrease of the maximum without any differentiability or sign assumption about the absolute value.

## 3. Projecting to the plane

Write $d$ for an upper bound on $|x+1|$ at the end of a sequence of signed steps. To certify a transfer to a section set the verifier requires
$$
 d<.01,\qquad -7<H<-.01,\qquad -11.7<y<-7.4,\qquad H<-2.1\text{ or }y>-9.4 .
$$
Pad $H$ by $d$ and $y$ by $2d$. Until reaching $x=-1$ while in this padded region, $-1.01<x<-.99$, $-7.01<H<0$ and $-11.72<y<-7.38$. Also either $H<-2.09$ or $K>32768e^{-9.42}>2.5$. By the [field equations](ESTIMATES.md#1-uniform-estimates) this implies
$$
              -\dot x>2,\qquad 0<\dot H<1.06,\qquad 0<\dot y<3 .
$$
For the first bound, $X<0$ and $K/(1+mK)>2$ in the second case. In the first case $K-X>2.09+K>2(1+mK)$. For the last bound use $x-y<10.73$ and $\gamma<.00214$. The [scalar program](bounds.py) checks the needed exponentials. If $d>0$, each point reaches $x=-1$ in the appropriate direction in time at most $d/2$, strictly before it could leave either padded interval. If $d=0$ it is already there. The checker enlarges both state coordinates by the full pad before evaluating the destination. The new $H$ is strictly negative.

These projections permit times of different signs at different starting points. Both the finite integrations and this last adjustment stay on the unique complete trajectory whenever the starting point is in the compact invariant set. This is all the [global argument](README.md#2-what-the-global-tests-must-show) uses.

## 4. Software and arithmetic

The [integer verifier](check.cpp) reconstructs the exact dyadic box at every leaf. Its three nonconstant input coefficients occupy slots 1, 2 and 10. Dyadic endpoints, midpoint tests, the grid $2^{-72}$, cubic models, multiplication truncation errors, reciprocals, exponential enclosures, the time series with degree-13 remainder and the strict tube tests are as in the [grid proof](../right-recovery/fixed/README.md). It uses [the stationary graph, signed times and logarithm enclosure](../longer-recovery/VALIDATION.md) with the bounds in [ESTIMATES](ESTIMATES.md). The actual exponent enclosure is required to lie strictly between $.000825$ and $.00214$. In particular
$$
             128\exp(1/4+84.5\cdot.00214)<204
$$
and every step still requires $\|\gamma(x-y)\|<1/4$ in the polynomial norm. The exact submitted signed durations are affine polynomials with coefficients on $2^{-59}$, with norm at most 4. A time split involves separate validated steps. The floating suggestions split near switches between tube widths. The margin for both N and P is $1/8$, compared with $1/1000$ in the other domains. In N an initial energy comparison on the single cell with path `bdbdbdadadcdabfbd` failed the integer test. The search now bisects that box once more in $x$ at $-17.8125$. The saved tree uses the strict increase in energy, code G, on both children. Section 6 gives a second proof on the original unsplit cell. Every terminal condition and integration step must pass the same integer tests.

Additional parameter coefficients of absolute value at most 100 use integers in billionths. A signed quotient truncating toward zero, with one extra unit of grid error, encloses the exact value. Its numerator has magnitude at most $10^{11}2^{72}<2^{109}$. The integer factors in the polynomial multiplication overload are at most 32,768 in absolute value. The largest dyadic endpoint numerator, $67897\cdot 2^{72}$, is below $2^{89}$. Positive integer divisors fit in signed 32 bits. All post-projection products use the same checked models. The positive inverse checks the entire denominator first and scales by successive powers of two until the center exceeds $1/2$. Its accepted result includes the inverse scaling. Before multiplication by two the scale is below the $2^{97}$ guard, leaving ample room before the signed limit. Sums, products and ratio and polynomial error bounds have the same size guards as in the earlier calculations. Each leaf takes at most 2,000 steps and each checked prefix at most five million leaves. Both the counts and the mass with denominator $2^{56}$ fit unsigned 64 bits. The [rational scalar checks](bounds.txt) for the global estimates in §§1–3 use 48 Taylor terms after the constant and the geometric tail beginning with term 49, with quotient at most $x/50$ on $0\le x\le10$.

[build.py](build.py) assembles the [pinned inputs](inputs.sha256). It changes only floating-point proposal code in the copied headers. [suggest.cpp](suggest.cpp) proposes a subdivision, times and conclusions. The arithmetic soundness of those suggestions is never assumed. [verify.py](verify.py) splits preorder strings into subtrees with at most 2,048 leaves. The digits 0, 1, 2 split along the three axes. In a path ab, cd and ef respectively denote the two children on those axes. Both siblings of the same split are needed to collapse a prefix to its parent. The driver requires a full prefix cover of each root. Inside every prefix the integer checker requires both children recursively, total mass $2^{56-d_0}$ at prefix depth $d_0$ and immediate end of input. The driver also checks both process statuses, the tree digests and the complete per-root histogram, depth and step transcript. Even a substituted successful subtree would have to cover the entire same prefix.

The separate first-return calculations use the inherited higher-order models with GMP. See [the two end charts](../fold-seams/README.md) and [the local calculation](local/CHARTS.md). Their derivative tests justify all the local implications and the first-return properties, which do not follow from the global terminal tests.

## 5. Reproduction

Use Python 3.9 or newer with assertions, C++20 with 64-bit long and signed and unsigned 128-bit integers, GMP and GMPXX. Set CXX and GMP_PREFIX where needed. For the search use IEEE binary64, no fast math, round-to-nearest, gradual underflow and no fused contraction. A different platform may generate different suggestions. The driver requires exact transcript agreement.

From the repository root run

~~~sh
python3 -I -B interior-count/verify_all.py
python3 -I -B interior-count/verify_all.py --stage all --jobs 2
~~~

The first command checks the manifests and scalar calculations. The full command also covers the preceding line theorem, the separate witness test, the 245 local charts, the two common end charts, all new global comparisons, the [period and inverse tests](../period-fibers/README.md) and the [profile calculations](../period-paths/README.md). It takes hours. See [verify_all.py](verify_all.py) for narrower stages. With the optional offline trees installed, add `--saved` to supply the proposed subdivisions. This retains the integer verifications. For direct replay of just the new covers, `verify.py` accepts the scopes `maxima`, `outer`, `ends` and `central`. Use `--guard` with a compatible compiler to request extra signed-overflow, shift and integer-division checks in the new global verifier and period tests.

[The complete transcript](cover.txt) has one line per domain. The 742 domains give 1,608 checked prefixes and 1,021,725 terminal boxes, with maximum depth 39. The integer verifier checks 114,692,265 time steps. The counts exclude the earlier calculations and the separate witness run.

| Domains | Terminal boxes | Time steps |
|---|---:|---:|
| N | 190,620 | 17,910,184 |
| P | 550,734 | 39,065,568 |
| B | 130,630 | 34,237,806 |
| Four end and 735 middle domains | 149,741 | 23,478,707 |

This supplies the evidence for the finite implications above. The mathematical proof also requires the deductions in this guide, [the analytic estimates](ESTIMATES.md) and [the main argument](README.md). No external human review or formal proof is asserted.

## 6. A direct check of one difficult box

This optional calculation explains the strict test on the cell split in §4. It uses no computed trajectory or proposed durations. The [rational checks](bounds.py) are short enough to reproduce separately. Use [the notation for a stationary maximum](ESTIMATES.md#2-stationary-graph) and write $u=-h$. The original unsplit box in $(x,u,q)$ is
$$
       [x_0,x_1]\times[77/64,385/256]\times[3787/64,2727/32],
       \qquad (x_0,x_1)=(-145/8,-35/2).
$$
We show the energy increases by more than $1/250$ by **reverse** scaled time $T=7/2$ from any stationary candidate in this whole box.

Use $s$ for reverse time, $t=1-e^x$ and $k=128\gamma\in[k_0,k_1]=[.18935,.2727]$. The equations give
$$
        u'=lt+mu,\qquad x'=(u-mt+K)/(1+mK),\qquad y'\le k(y-x),
$$
by $e^z\ge1+z$. Divide the initial $u$ interval into four equal closed slabs $[a,b]$ of width $77/1024$. Use the following constants in order of increasing $u$.

| Slab | $c$ | $I$ |
|---|---:|---:|
| 1 | 3.858 | .266 |
| 2 | 3.930 | .285 |
| 3 | 4.002 | .304 |
| 4 | 4.072 | .325 |

Initially $e^x<10^{-6}$, $B>.987$ and $K=A/B\le m(1+b^2)/.987\le32768e^{x_0+c}$, so $y(0)\le x_0+c$. Work up to $T$ or a first contact with $x=-5$ or $u=6$. Until then $t>.993$, $u$ increases, $1<u'<1.05$ and $u-m\le x'\le u+K$. In particular $u\le b+1.05s<6$, and for $d=a-m$,
$$
             x(s)\ge X(s)=x_0+ds+s^2/2.
$$

The solution of $Y'=k(Y-X)$ with $Y(0)=x_0+c$ is an upper bound for $y$, by the integrating factor. It equals
$$
 Y_k(s)=X(s)+ce^{ks}-\int_0^s e^{k(s-z)}(d+z)\,dz .
$$
It increases with $k$ for $0<s\le T$. Indeed divide $\partial_kY_k$ by $s e^{ks}$ to get $c-\int_0^s(1-z/s)e^{-kz}(d+z)\,dz$. The integral is bounded above by replacing $s$ with $T$ and using $e^{-kz}\le e^{-k_0 z}\le 1-.48z/T$ by convexity. Since $d<1.5$, this gives at most
$$
       1.5T(1/2-.48/6)+T^2(1/6-.48/12)<3.858 .
$$
For $k=k_1$ the Taylor coefficients $p_j$ of $Y_{k_1}$ are
$$
 p_0=x_0+c,\quad p_1=k_1 c,\quad p_2=k_1(p_1-d)/2,\quad
 p_3=k_1(2p_2-1)/6,\quad p_j=k_1p_{j-1}/j\quad(j\ge4).
$$
All coefficients from $p_2$ on are negative. The series converges everywhere by the formula for $Y_k$. Thus $P(s)=\sum_{j=0}^6p_js^j$ is a concave upper bound on $[0,T]$.

Take the tangent line to $P$ at the midpoint of each of four equal time intervals. If its endpoint values are $v_-,v_+$, the chord joining $32768e^{v_-}$ and $32768e^{v_+}$ bounds $K(s)$ from above throughout that interval. In each slab these eight numbers are below $.14$ and their sum times $T/8$ is below $I$. These checks use the degree 12 and 13 alternating bounds on $e^{v/16}$ for $-16\le v\le0$, raised to the sixteenth power. It follows that $x\le x_1+bT+21T^2/40+I<-5$, excluding the other contact. The comparisons therefore hold through $T$.

Finally $A\ge m(.93+u^2)$, $B\le1$ and $D=1+mK$. The reverse energy derivative is $(A-KB)/D$. Integrating with $u\ge a+s$ gives
$$
    \mathcal E(T)-\mathcal E(0)
       \ \ge\ \frac{m\big((.93+a^2)T+aT^2+T^3/3\big)}{1+.14m}-I>\frac1{250}.
$$
This contradicts maximality. The complete global replay still tests both smaller boxes by the original integer rules.
