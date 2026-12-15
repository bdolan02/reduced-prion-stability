# All periodic orbits and all forward limits on the exponent line

[bdolan02](https://github.com/bdolan02) · Computer-assisted mathematics with OpenAI Codex (GPT-6)

[Gabriel](https://doi.org/10.3934/mbe.2015.12.789) gave the limiting equations. [Taprooted](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) supplied a periodic example, the chart and the earlier refutation of universal attraction. [147as001](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453#issuecomment-7670454282) gave numerical evidence for an attracting cycle coexisting with the attracting equilibrium. [The continued family](../fold-connection/README.md) gives two cycles between the folds. [The line theorem](../last-gap/README.md) locates precisely the failure of global attraction. [The witness count](../witness-count/README.md) also excludes other limit sets on a short interior interval. We now treat the entire interval between the previously counted end regions.

## The conclusion

In [the autonomous limiting equations](../last-gap/README.md#1-the-statement) fix
$$
 \lambda=\mu=M_p=1,\quad \delta=1/16384,\quad
 \tau=1/8192,\quad \omega=512,\quad p=0 .
$$
Use the open positive octant $\Omega$. Fix $\gamma>0$ along each solution. The positive equilibrium $e=(4202496/257,1,1/514)$ is locally exponentially stable. The two fold values [enclosed here](../right-recovery/window.txt) are approximately
$$
 \gamma_-\approx0.0008287658914376085,\qquad
 \gamma_+\approx0.0021304456012902455 .
$$
The definitions use the exact folds. Cycles are nonconstant periodic orbits counted up to phase and repetition. Approach to a cycle means convergence in distance.

| Range | Number of cycles | Possible limits of positive solutions | Compact global attractor |
|---|---:|---|---|
| $0<\gamma<\gamma_-$ or $\gamma>\gamma_+$ | 0 | $e$ | $\{e\}$ |
| $\gamma=\gamma_-$ or $\gamma=\gamma_+$ | 1 | $e$ or the fold cycle | A disk bounded by the fold cycle |
| $\gamma_-<\gamma<\gamma_+$ | 2 | $e$, an attracting cycle $A$ or a saddle cycle $S$ | A disk bounded by $A$ and containing $S$ |

At every strictly interior exponent the stable set of $S$ is a properly embedded smooth cylinder. It is the entire relative boundary of each attracting basin. One unstable branch goes to $A$ and the other to $e$. The attractor disk varies locally Lipschitz continuously in Hausdorff distance in the open region with two cycles. The table, basin description and this local continuity persist for the corresponding moving folds on all sufficiently close normalized parameter lines. We give no numerical perturbation radius.

The difficult assertion for the count is the following one about **whole trajectories**. At an interior exponent, if $\mathcal K$ is any nonempty compact invariant subset of $\Omega$ disjoint from $e$ and $A$, then $\mathcal K=S$. Invariance means invariance in both time directions. Counting fixed points of a local return map alone would not rule out a different cycle with several returns or an excursion leaving the chart and returning to the saddle.

## 1. The remaining interval

Write $q=40000\gamma$. We have the [lower count](../fold-threshold/TWO_CYCLES.md) through $q=67897/2048$ and the [upper count](../right-recovery/PAIR.md) from $q=10907/128$. They include the whole-trajectory assertion. Use these overlapping closed ranges for the rest.

| Range of $q$ | Local calculation | Comparison domains |
|---|---|---|
| $[67897/2048,133/4]$ | [Lower fold chart](../fold-seams/README.md) | L1, L2 |
| $[133/4,2717/32]$ | [245 pairs of rectangles](local/CHARTS.md) | 0, 1 and 2 for every row |
| $[2717/32,10907/128]$ | [Upper fold chart](../fold-seams/README.md) | U1, U2 |

At a shared endpoint choose either applicable row and use its data throughout the proof for that parameter. The [rational checks](geometry.py) verify the joins. The two fixed cycles supplied by any applicable local calculation agree once the global count is known, since their stability types distinguish them.

Use the [scaled chart and time](ESTIMATES.md). A mark has $x=-1,H<0$. Every mark is transverse, with $x$ decreasing. We use the following local facts.

* In a middle row the rectangle $R_A$ is in the basin of the attracting cycle. At the saddle the rectangle $R_S$ has an interior fixed mark $s_*$ of a first return. Every forward sequence remaining in $R_S$ converges uniformly geometrically to $s_*$. If an exit occurs, its coordinates satisfy $h_S<|u|<h_{\rm exit}$ and $|v|<v_{\rm exit}$. The unstable direction lies in a forward-invariant horizontal cone, with strict expansion and preservation of the sign of the first component of differences from $s_*$.
* At either end one rectangle $R$ contains **both** fixed marks in its interior. The [separating graph](../fold-seams/README.md#4-the-separating-graph) divides the rectangle into points tending to the attracting mark, points on the graph returning uniformly geometrically to the saddle mark and points eventually leaving the rectangle through its positive side. A first exit satisfies $.18<u<.197$ with absolute error below $.00022$ in the cubic chart of that proof.
* Every mentioned return is a first positive marked return. The durations are bounded away from zero and above by a common finite constant. Each cycle has one mark per least period. In particular the two fixed points represent different cycles.

## 2. What the global tests must show

For now assume only that $\mathcal K$ misses $e$. Put $C=\max_{\mathcal K}\mathcal E$ with the [energy of the maximum argument](ESTIMATES.md#2-stationary-graph). A **transfer** from a point of $\mathcal K$ reaches a point on the same orbit at some finite signed time, possibly zero. The resulting point is also in $\mathcal K$. We do not prescribe the order of crossings in a transfer. This differs from the first returns in §1.

The [stationary and outer tests](ESTIMATES.md) first give
$$
 C\le30,\qquad \mathcal K\cap(\mathcal W\cup\mathcal B\cup D_+)\ne\varnothing,\qquad
 \mathcal K\cap\mathcal B=\varnothing .
$$
Here $\mathcal W$ is the closed entrance set on the marked section. The outer set $\mathcal B$ lies on the same plane and includes its edge $H=0$. The cap on $C$ comes from the initial maximum and applies on the entire set.

We introduce closed strips $D_+$ in all rows and $D_-$ in the middle rows only. Section 3 gives their formulas and the [finite checks](CHECKS.md) verify these implications.

1. From $D_+$ transfer to $\mathcal B$, to $\mathcal E>30$, or back to $D_+$ with strictly **larger** $u$.
2. From $D_-$ transfer to $R_A$, to $\mathcal E>30$, or back to $D_-$ with strictly **smaller** $|u+g|$.
3. From $\mathcal W$ transfer to $\mathcal B$, to $\mathcal E>30$, to either available strip, to an applicable local rectangle, or back to $\mathcal W$ with strictly smaller
$$
                  J=|z|+.12\max(0,-u-g).
$$

Here $g$ and the corrected transverse coordinate $z$ are defined below. The function $J$ need not decrease along the flow or at each first return. Its purpose is to rule out every alternative at a minimum on a compact set. This avoids tracking a near-saddle orbit until one can decide its eventual destination.

**Order of use.** If $\mathcal K$ meets $D_+$, take the largest $u$ on the intersection. All three alternatives in 1 are impossible. Thus even allowing $A$ in the set, $\mathcal K$ misses $D_+$. With the outer exclusion this leaves $\mathcal K\cap\mathcal W\ne\varnothing$. The energy cap was obtained before using either exclusion.

Now impose the additional hypothesis that $\mathcal K$ misses $A$. It misses $R_A$ in a middle row by attraction and closedness. Minimizing $|u+g|$ on the intersection with $D_-$ excludes that strip by 2. Minimize $J$ on the nonempty compact intersection with $\mathcal W$. By 3 the only remaining alternative gives a mark in $R_S$ or $R$. Every such mark stays in its rectangle at all forward returns, since all possible first exits land in the excluded strips. In $R$ the option of tending to the attracting mark is impossible. Thus all these sequences converge to $s_*$ with uniform geometric bounds.

## 3. The comparisons in coordinates

In a middle row let $t\in[-1,1]$ be the affine parameter and let $H_A,y_A,k_A,H_S,y_S,k_S$ denote the moving center and slope data of [the two local rectangles](local/CHARTS.md#1-parameters-and-conclusion). Take
$$
 u=H-H_S,\quad v=y-y_S-k_S u,\quad g=H_S-H_A .
$$
For an end row use the [fold chart](../fold-seams/README.md#1-result). Write its coefficients as $H_0,Y_0,k_0,-a,b_0,c,d,e_0$ and parameter as $\delta_0$ in place of the letter $t$ used there. Take
$$
 H_S=H_0,\quad y_S=Y_0+b_0\delta_0+e_0\delta_0^2,\quad
 k_S=k_0+d\delta_0,\quad u=H-H_S,\quad v=y-y_S-k_Su,\quad g=.1 .
$$
In the end rows $H_S$ denotes the reference center of the common chart. In particular $g$ there is just an offset in the comparison. The cubic transverse coordinate of that local test is $v+a u^2-c u^3$.

For all rows define
$$
 z=v+\frac{a u^2}{1+b u},\qquad
 H_c=H_b(q)+.05 ,
$$
where $H_b$ is the [outer boundary function](ESTIMATES.md#4-a-closed-outer-region). For a middle row use the nine numbers on the matching line of [strips.txt](strips.txt), in units $10^{-9}$, in order
$$
       a_0,a_1,b_0',b_1',r,w_0,w_e,w_m,p_s .
$$
Here $a=a_0+a_1t,\ b=b_0'+b_1't$. For the lower and upper end rows respectively, set
$$
 (a,b,r,w_0,p_s)=(.143,.385,.178,.00044,.016),\qquad
 (.283,.385,.178,.00044,.042).
$$
The strip definitions are
$$
 \begin{aligned}
 D_+ &: \quad r\le u,\quad H\le H_c,\quad
        |z|\le w_0+p_s(u-r),\\
 D_- &: \quad u=-r-\xi L,\quad 0\le\xi\le1,\quad
        |z|\le w_0+\xi[w_e-w_0+(1-\xi)w_m],\\
 &\hspace{27mm} L=g+.33h_A-r ,
 \end{aligned}
$$
where $h_A$ is the horizontal half-width in $R_A$. The last two lines are used only in middle rows. The [geometric comparisons](geometry.txt) give $r>0,\ H_c<0,\ L>0$ where applicable. Widths are positive. The denominators $1+bu$ are above $3/20$ on $\mathcal W$ and both strips. All these sets are compact in the marked plane. Their coordinates give $X>-128$, so they are in the physical domain.

**Exit inclusions.** Write $\bar a,\bar b$ for upper bounds from the absolute first-degree coefficients and $E_1=h_{\rm exit}$. For a middle row $r<h_S<E_1$, $H_S+E_1<H_c$ and $E_1<r+L$. On either side,
$$
          |z|<v_{\rm exit}+\bar a E_1^2/(1-\bar b E_1).
$$
The positive width is at least $w_0$. On the negative side $0\le\xi\le D=(E_1-r)/L_{\min}<1$. The width is concave in $\xi$, so its minimum is bounded below by the smaller of its values at $0$ and $D$. In all 245 rows this smaller bound exceeds the displayed upper bound by more than $10^{-6}$.

For an end row an exit has $.18<u<.2$ and $H_S+.2<H_c$. The absolute difference between the cubic and rational transverse coordinates is at most
$$
               |c-ab|(.2)^3+ab^2(.2)^4
$$
by expansion of $1/(1+bu)$ with its last denominator at least one. Adding $.00022$ gives less than $.00044$, proving inclusion in $D_+$.

The [rational program](geometry.py) uses each center's constant coefficient plus or minus the sum of absolute remaining coefficients. It uses the monotone decrease of $H_b(q)$ and $\ell_0(q)$, checked by the signs of their derivatives on the enlarged parameter interval. For the denominator on $\mathcal W$ we use $H\ge\ell_0-1.25$. On $D_-$ we use $H\ge H_A-.33h_A$.

## 4. From compulsory visits to the entire trajectory

Let $\mathcal K$ miss both $e$ and $A$ and let $b$ be any point of it. Its alpha-limit is nonempty, compact and invariant, still missing both attractors. Apply §2 to this limit set. Its confined marks converge to the saddle mark, hence $s_*\in\alpha(b)$.

The actual orbit of $b$ therefore has marks in the rectangle at arbitrarily early times. Indeed, use a flow box at the transverse interior mark $s_*$ to adjust times tending to minus infinity by amounts tending to zero. Starting from each such mark, follow successive first returns through the last one at or before time zero. The number of returns tends to infinity because their durations are bounded above. They stay in the rectangle by §2 applied to $\mathcal K$ itself. The uniform convergence estimate forces the last marks to tend to $s_*$. The remaining time to $b$ is bounded. Take a subsequence on which it converges and use continuous dependence to obtain $b\in S$. Nonemptiness and invariance give $\mathcal K=S$.

An additional periodic orbit would be such a set. By [confinement](../right-recovery/ROBUSTNESS.md#1-confinement) every positive solution has compact closure in $\Omega$. Its omega-limit is a nonempty compact invariant set. If the set meets either sink then the solution converges in distance to that sink by local attraction. Otherwise the result just proved applies to the omega-limit. This proves the whole-trajectory assertion and the count. The earlier endpoint and exterior classifications in [the line theorem](../last-gap/README.md) now give the table for the entire line.

## 5. Basins, disks and nearby equations

For each strictly interior parameter the [basin argument and disk construction](../witness-count/README.md#4-geometry-of-the-two-basins-and-branches) use the following premises through their geometric steps. Positive solutions are forward precompact, compact invariant sets have a common interior bound, both sinks are hyperbolic, the saddle has positive transverse multipliers, and the only nonempty compact invariant set off the two sinks is the saddle. These hold here. The saddle stable surface is properly embedded. Its two collar sides belong to different basins. The unstable branches lie on opposite sides and approach different sinks. The [exit-circle construction](../witness-count/README.md#5-the-disk-of-states) gives an embedded topological disk with boundary $A$. This disk is a set of states at one fixed equation. The [parameter disk](../fold-connection/surface/README.md) instead contains periodic solutions at different parameter values.

For the additional sign information on the new rows, take a small point of the local unstable curve with positive $H$ displacement from the saddle mark. In the middle chart horizontal expansion forces an exit on the positive side. In an end chart the point is on the high side of the separating graph by the unstable cone and the strict graph slope bound. Thus in either case the orbit meets $D_+$. If its destination were $A$, its entire orbit closure would be compact invariant disjoint from $e$, with past limit $S$ and future limit $A$. This contradicts the exclusion of $D_+$ in §2, which only used absence of $e$. Hence the positive branch approaches $e$ and the opposite branch approaches $A$.

Write $\theta=(a,b,\beta,p)$ for the normalized rate parameters of [the line theorem](../last-gap/README.md), independent of the auxiliary strip coefficients. The [hyperbolic continuation argument](../witness-count/README.md#6-persistence) applies at each interior point. In particular, for nearby equations the two sink neighborhoods remain attracting. Compact invariant sets missing the sinks must be confined near the continued saddle by the common interior bound, compactness of complete orbits and the assertion at the reference parameter. Local isolation of the saddle gives the same assertion nearby. The [local Lipschitz proof](../witness-count/README.md#7-local-lipschitz-dependence-of-the-disks) then applies at every point of the open two-cycle region, with no uniform constant asserted near a fold.

At the two ends use [first-loss persistence](../fold-threshold/NEARBY.md), [recovery persistence](../right-recovery/ROBUSTNESS.md) and the [disk theorems at both ends](../right-recovery/BOTH_ENDS.md). These give neighborhoods of the two fold parameters with the three corresponding classifications. Choose smaller end intervals with closures in these neighborhoods and use the preceding hyperbolic argument on the remaining **compact** interior segment. A finite subcover gives a common relative neighborhood in $\theta$. Shrink it to keep both moving folds inside the chosen end intervals. The [previous uniform exterior result](../last-gap/README.md) handles the two unbounded or open outer ranges. This proves the persistence statement.

The [motion on the disk](DYNAMICS.md) gives an explicit topological model after a smooth positive change of time. In the original time, every recurrent, nonwandering or chain recurrent point is either the equilibrium or on one of the cycles. The same note identifies all invariant probability measures and time averages, and proves zero entropy on compact invariant sets.

**Profiles.** At the original rates let $p=P(\gamma)\ge0$ be uniformly sufficiently small on $(0,1/20]$, with any nonnegative values beyond. On the original closed fold interval define $p_f(\gamma)$ by [the continued fold](../fold-connection/README.md). Pointwise, use the two-cycle row of the table if $P(\gamma)<p_f(\gamma)$, the one-cycle row at equality and the zero-cycle row above. Outside the interval use the zero-cycle row. In fact the two moving endpoints are the local inverses of $p_f$ near the ends. On the remaining compact middle interval $p_f$ has positive minimum. This proves the rule there as well after decreasing the amplitude bound. For $\gamma>1/20$ use the [uniform exterior theorem](../right-recovery/REGION.md). The pointwise rule needs no regularity of the profile. It upgrades the interior count in [the sharp slope criterion](../last-gap/PROFILES.md) to exactly two, and counts the cycles even for profiles with disconnected failure sets.

## 6. Reproduction and limits

See [the computational guide](CHECKS.md) for the verification route and its precise dependence on earlier results. The conclusions are about a family of autonomous mathematical equations. They give no classification at arbitrary rates, no inference about experimental systems and no statement about a general time-dependent equation. This is a computer-assisted written proof. No independent human review, Lean formalization or award is claimed.
