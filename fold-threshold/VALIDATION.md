# Verification of the section and the two finite covers

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

This document supplies the arithmetic details of [the theorem](THEOREM.md). The [checker](verify.py) uses the inherited [cubic operations](../first-loss/peak.hpp), [contact comparison](../first-loss/exit_check.hpp) and [height and speed conditions](../upper-strip/dynamic.hpp) unchanged. The new sources are [cover.cpp](cover.cpp), [advance.hpp](advance.hpp), [mark.hpp](mark.hpp) and [descent.hpp](descent.hpp). Use [the reproduction instructions](VERIFICATION.md).

## 1. Domains

In both stages $q=40000\gamma\in[32.5,33.15625]$. The actual conclusion assumes $\gamma\le\gamma_f$. The enclosing interval extends a short distance above the fold and remains strictly below $.000829$ in $\gamma$. The first stage uses the [same ten starting rectangles](../upper-strip/VALIDATION.md). The second uses $x=-1$, $y=\ell(H)+t_0$, $-.75\le t_0\le.25$ and ten closed $H$ intervals with edges
$$
 -5.25,\ -4.625,\ -4.25,\ -4.125,\ -4,\ -3.875,\ -3.625,\ -3.375,\ -3.125,\ -2.875,\ -2.5.
$$
The section formula uses integer constants and charged division. The term $t_0$ denotes a coordinate, independent of elapsed time.

The dyadic lattice $2^{-44}\mathbb Z$ contains the root edges, all bisections through depth 38 and all leaf centers, since the finest initial denominator is 32. The magnitudes scaled by $2^{44}$ are less than $2^{53}$. The [Python parser](verify.py) reconstructs both children of each internal node using integers. The scaled volumes must be
$$
 \frac{21}{32}\left(\frac{77}{8}\frac{25}{2}+142\cdot180\right)
 =\frac{8628585}{512},\qquad
 \frac{21}{32}\frac{11}{4}=\frac{231}{128}.
$$
The checker tests the vertices of the roots by exact labels, the absence of gaps in the binary partition, decision types, counts, depths and weights. It compares every regenerated tree digest to the [transcript](cover.txt). Children share boundary faces. No conclusion about an open interval is obtained by dropping a face. Depth, step budget, step proposals, subdivision order and early refusals cannot close a box. Failure to certify any leaf stops verification.

## 2. Signed time and crossing enclosure

Use the [upper-interval propagation proof](../upper-strip/VALIDATION.md) with its IEEE binary64 assumptions, [first-exit bounds and positive coefficient recurrences](../lower-gap/VALIDATION.md). In the original step the affine time was positive. In this proof, for each individual starting point the duration $h$ may be any fixed signed value given by a polynomial of degree at most three on the input cube. Every term in the exact state recurrence uses this signed $h$. All absolute first-exit and Taylor bounds use an upper bound on $|h|$. The derivation in normalized time $0\le\theta\le1$ is unchanged. The same initial guards, size limits, order-13 remainder and inflation apply to the final proposed step, including any shortened step. A vanishingly small proposal may give the identity step with zero time. All starting points considered on $\mathcal K$ have entire orbits there.

A [crossing proposal](mark.hpp) uses up to three corrections based on $-(x+1)/x'$. The code retains only the polynomial part of each proposed **duration**. It retains all state errors and recalculates the whole enclosure for the selected time. No property of a Newton iteration is assumed. A candidate point must satisfy
$$
 |x+1|\le d<.07,\qquad -6<H<-2,\qquad -12.89<y<-7.11.
$$
In the larger box
$$
 -1.1\le x\le-.9,\qquad -6.5\le H\le-1.8,\qquad -13\le y\le-7
$$
the reverse field has $x'>1.8$, $|H'|<.8$, $|y'|<1.4$. Indeed $x'=(K-X)/D\ge-X$ here since $X>-128$. The last two bounds follow from (1) in [the proof](THEOREM.md) and [the rational tests](bounds.py). Follow the orbit in whichever direction reduces $|x+1|$. It reaches $x=-1$ within time $d/1.8$ since neither other coordinate can leave first. If $d=0$ use the point itself. Increasing the two radii and the time error by $d$ thus covers a true mark. This argument allows different times at different points of the input box.

For the central return decision only, we need strictly positive total reverse time less than 13.75. An upper bound accumulates the norms of the signed steps and a lower bound accumulates their lower endpoints. Additions are rounded outward with the next representable number. The projection changes these bounds by at most $d$ in either direction. Failed crossing proposals restore both bounds. The separate sum of central step coefficients in the search loop only guides where to try a crossing or stop. It cannot certify elapsed time.

## 3. Terminal decisions

The [proof of the two-surface tests](../upper-strip/EXTENSION.md) applies throughout this interval. The [exact checks](bounds.py) also verify the margins for the additional tests, the relation to the fold enclosure in [point.txt](../periodic-fold/point.txt), both slopes of the analytical drift and separation of marks.

| Code | Stage 0, contacts or maxima | Stage 1, marked points |
|---|---|---|
| 1 | Invalid maximum | Both branches give $Z>-31/8$ |
| 2 | Increase beyond the maximum or the contact energy bound | $x>95/32$ |
| 3–6, 8 | Height, integrated gain or speed comparison | Same tests with $M_0=95/32$ |
| 9 | Positive $x$ with $f(x)>Z_0$ at a contact start | Unused |
| 10 | $M\le3$ and $y<-18$ | $y<-18$ |
| 11 | Transfer from a maximum to the marked window | Central predecessor with validated time |
| 12 | Short rising-speed comparison | Strict decrease of the section scalar |
| 13 | Unused | Short rising-speed comparison |
| 14 | Unused | Above the certified upper bound on $q_f$ |

Code 7 is unused. In stage 0 a contact can never transfer to a marked point. Decisions 10 and 12 at maxima only apply when the upper bound on $M$ is at most 3. Decision 11 requires the entire upper edge of the maximum box at most $95/32$ and the projected mark strictly inside the window. Since $v\ge t_0-.00008$, it suffices to have $H-3.25t_0<-31/8-.00027$ or $H-5t_0<-31/8-.00041$. Both margins cover the graph and constant errors. The two nonpositive quadratic terms only help. The rising-speed test requires $x>2$, $y<-9.5$, $V_x>0$ and a positive lower bound for $x-M+V_x^2/52$ in stage 0 or $x-95/32+V_x^2/52$ in stage 1. Its proof uses the prior contact exclusion.

Stage 1 code 11 tests the projected point in $\mathcal W$ and also the stricter $-4.07999<H<-4.02001$, $|t_0|<.00791$, so $|v|<.008$. The lower scaled exponent is greater than $32.8125$ in $q$, implying $r>5.25$. The elapsed-time check above and the standing assumption $\gamma\le\gamma_f$ allow (4) in [the proof](THEOREM.md), including its equality case. Stage 1 code 14 is safe because the binary64 value of $33.15065$ is above $40000$ times the certified upper endpoint of $\gamma_f$. This test only discards boxes outside the theorem's hypotheses.

## 4. Direct scalar comparisons

Write $H,t_0,v$ for the starting values and $a,b,w$ for the projected mark's values in the same order. Both marks must lie in the closed window, with the second certified interior. Denote $T(v)=128\max(0,v-1/64)^2$. If the sign of $v-1/64$ straddles zero, the interval from zero to 128 times the upper endpoint squared encloses $T$. The program uses its inflated half-width and center. Otherwise zero or the polynomial applies. The charge $.000081$ bounds each of $v-t_0$ and $w-b$.

For $\Delta H=a-H$ and $\Delta v=w-v$ use
$$
 \big|\Delta v-(b-t_0)\big|\le\min(.00016,.011|\Delta H|).
$$
The first bound uses both point errors. The second uses the secants of the extended $Y$, subtracting the linear slope $.52$. The difference is zero on a common linear tail. The code uses buffered tail tests and upward margins $.000161$ and $.0111$.

Let $\alpha$ be a possible active input slope and choose either output slope $\beta$ from $13/4,5$. Since the output is the minimum over the two branches,
$$
 Z_{\rm new}-Z_{\rm old}
 \le \Delta H-6(w+v)\Delta v+T(v)-T(w)-\beta\Delta v+(\alpha-\beta)v .
$$
For **each** possible input slope the code requires a negative upper bound for at least one output slope. This includes both choices when the input sign is unresolved. Unlike subtracting two independent broad enclosures of the scalar, this test keeps the common terms in the difference. An accepted decision 12 gives another mark on the same orbit with strictly smaller scalar. No assumption about its being the nearest crossing enters the proof.

## 5. Reproduction totals

| Stage | Leaves | Step attempts | Maximum depth | Internal nodes |
|---|---:|---:|---:|---:|
| Outer | 22,183 | 3,692,412 | 27 | 22,173 |
| Marked | 5,109 | 1,537,385 | 37 | 5,099 |

These step counts are the main-loop counter, including the initial forward searches. Calls proposing the final small correction of a mark are outside that counter. Every accepted step in those calls is enclosed as in §2. No bound on actual recurrence times is inferred from the work count. A [second proof calculation](rescaled/README.md) changes the clock, the arithmetic implementation, the subdivisions and the sign checks.
