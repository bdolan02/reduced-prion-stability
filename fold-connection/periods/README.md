# The shortest and longest cycles on the disk

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

Use [Gabriel's autonomous equations](https://doi.org/10.3934/mbe.2015.12.789) at the rates of [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). This is a statement about the [connected component](../surface/README.md) found by continuing the [two folds](../README.md). Periods refer to original time. All cycles are counted up to time shift.

![Loops in the gamma and least-period plane, with the loop through the earlier incidence fold enlarged](loops.svg)

## Theorem

The least periods on the disk fill one closed interval $[T_{\min},T_{\max}]$. Each endpoint occurs on **exactly one orbit** of the component. Both have $p=0$. The shortest cycle is a saddle and the longest attracts. They are away from both folds. The [rigorous enclosures](stationary.out) give

$$
\begin{aligned}
1484.0888910071375502832&<T_{\min}<1484.0888910071375502833,\\
1918.7438281616737735526&<T_{\max}<1918.7438281616737735527,\\
0.001007478516043778438644&<\gamma_{\min}<0.001007478516043778438645,\\
0.002047338263939422786390&<\gamma_{\max}<0.002047338263939422786391.
\end{aligned}
$$

Here $\gamma_{\min}$ and $\gamma_{\max}$ denote the locations of the period extrema. They differ from the endpoints of the $\gamma$ interval.

As the fixed height $p$ increases from zero to $p_m$, the interval of periods shrinks strictly at **both** ends to a single value at the peak. At each such height below the peak, every period strictly between the two limits occurs at two or more distinct values of $\gamma$.

## 1. Why it suffices to check the boundary

The [period comparison](../QUANTITATIVE.md) gives $T=128L$ with $L_H<-3/4$ throughout the marked surface. The function $T$ has no interior critical point on the disk. Thus its global extrema exist and both belong to the boundary $p=0$. Compactness and connectedness give the assertion about the closed interval.

More generally, in the [signed coordinates](../surface/README.md#4-global-coordinates-on-this-component) the closed subdisk $p\ge p_1$ has boundary the circle $p=p_1$ for $0\le p_1<p_m$. Its minimum and maximum periods occur on that circle. The circle is connected, so it supplies every intermediate period. Each subdisk of higher minimum height is strictly inside the preceding one, so both inequalities between the extrema are strict, including at the last point. The extrema depend continuously on $p_1$ by uniform continuity on the disk and radial rescaling of the circles. For an intermediate period, take the two arcs between a minimizing and a maximizing point on the same circle. Each arc contains a point at that period in its interior. Their $\gamma$ coordinates differ because $(\gamma,T)$ is injective on the disk.

## 2. Coarse location by exact polynomials

The first step is to locate *all possible* extremizers. The [calculation](range.py) uses the [693 surface predictors](../surface/tiles.txt), with the guaranteed errors on $s$ and $L$ both bounded by $10^{-8}$. In this section define four constants in original time units

$$
 A=1484.088885,\quad B=1484.088895,\qquad
 C=1918.743825,\quad E=1918.743835.
$$

We use $E$ for the fourth constant to keep $D$ for the shooting determinant. Let $I_-=(0.001007,0.001008)$ and $I_+=(0.002047,0.002048)$. Every point of the boundary satisfies

$$
 A<T<E,\qquad T\le B\ \Longrightarrow\ \gamma\in I_-,\qquad
 T\ge C\ \Longrightarrow\ \gamma\in I_+.
$$

To see what the [finite checks](range.out) prove, write the polynomial predictors in local coordinates as $\widehat L,\widehat s$. Discard a rectangle if the magnitude of the constant term of $\widehat s$ exceeds the sum of all other absolute coefficients plus the error. On the rest, for any integers $n,d$ with $d>0$,

$$
 |dL-(d\widehat L-n\widehat s)|\le(d+|n|)10^{-8}
 \quad\text{at }s=0 .
$$

Use the constant term plus and minus the sum of the remaining absolute coefficients and this error. Divide by $d$ and multiply by 128 to bound $T$. The first choice is $n=0,d=1$. For a tighter bound, choose $n/d$ to be the ratio of the linear $v$ coefficients of $\widehat L$ and $\widehat s$ when the latter is nonzero. This cancels the linear $v$ term. No derivative of a polynomial approximation is assumed to approximate a derivative of the solution.

If neither bound suffices, bisect the current rectangle, alternating axes. Substitute $(t\pm1)/2$ in the chosen coordinate. Since the total degree is at most eight, multiplying the common denominator, transformed coefficients and error numerator by $2^8$ permits exact integer calculations. The [program](range.py) starts with denominator $10^{17}$ and error numerator $10^9$. Time comparisons use millionths of a unit. At a leaf the strict inequalities are checked directly, including containment of the entire $\gamma$ interval in the required open window if the period comparison alone does not exclude a candidate. The 175 splits give 868 leaves. Of these 684 exclude zero height, 99 use the direct bound and 85 use the linear combination.

Finally the program exhibits a point with $T<B$ and another with $T>C$. On tile 84 at $r=6.44786$ and tile 673 at $r=13.10296$ it checks opposite signs of $s$ at two rational $v$ values on each tile. On the bracket, the polynomial value of $L$ at its midpoint plus and minus the free radius and the half-width times $\sum_{i,j}j|c_{ij}|$ encloses $L$, where $c_{ij}$ multiplies $u^iv^j$ in $\widehat L$. Continuity proves existence and the period bounds. Thus every minimizing point lies in $I_-$ and every maximizing point in $I_+$. Here and below, tiles use one-based row numbers.

## 3. One extremizer in each window

Retain the [shooting notation](../README.md#1-the-marked-equations), with columns $(a,b,c,d,e)$ of the closure $G$ in order $(H_0,y_0,L,s,r)$. At fixed $s=0$, put

$$
 K_T=\det[a,b,e],\qquad
 J_T=\det\frac{\partial(G,K_T)}{\partial(H_0,y_0,L,r)} .
$$

On a regular branch $D=\det[a,b,c]\ne0$, so $G=0$ determines $(H_0,y_0,L)$ smoothly in $r$. Cramer's rule and column replacement in $J_T$ give

$$
 L'=-K_T/D,\qquad K_T'=J_T/D,\qquad
 L''=-J_T/D^2\quad\text{when }K_T=0 .
$$

For the second identity replace the last column by the total derivative along the branch. Its first three entries vanish. The [implementation](stationary.hpp) differentiates the determinant $K_T$ one column at a time using the already verified second-derivative equations.

The [tile test](stationary.cpp) integrates mode 4 on the full free cube with degree eight, 180 panels and order 23. It uses the [same inclusion and remainder tests](../ARITHMETIC.md) as the surface calculation. On tile 84 it gives $D>0,\ J_T<0$. On tile 673 it gives $D<0,\ J_T>0$. The [rational edge tests](range.py) check opposite signs of $s$ at $v=-1,1$ over the whole corresponding window, including the endpoints. They evaluate the face at the midpoint in $u$ and bound variation by the half-width times $\sum_{i,j}i|c_{ij}|$ for the height coefficients, plus the entire free radius. Thus over $I_-$ tile 84 contains the saddle branch at zero height. Over $I_+$ tile 673 contains the attracting branch. For each fixed $r$ in these windows, uniqueness follows both from $S_H=-D/B_s$ on the relevant tile and the [two-cycle description](../surface/README.md) of the component.

Both windows are strictly inside the two zero-height crossings, and for any such $\gamma$ the saddle has shorter period. This forces all minimizers onto the first indicated branch and all maximizers onto the second. Each extremum must be stationary in $r$. On the first branch every stationary point has $L''>0$, so there can be at most one in the window. Indeed every zero of $L'$ crosses from negative to positive. On the second every stationary point has $L''<0$, and the argument reverses. Existence from §2 now proves uniqueness and nondegeneracy along the boundary at both extrema. No assertion about additional local extrema elsewhere on the boundary is required.

## 4. Sharp enclosures

For each [seed](seeds.txt), the point calculation applies the [mean derivative argument](../README.md#3-continuation-joins-and-uniqueness-in-the-verified-neighborhoods) to $(G,K_T)$ in the four unknowns $(H_0,y_0,L,r)$ with $s=0$ exact. The radius is $10^{-22}$, with 320 panels of order 42. The mean determinant excludes zero, and the four normalized corrections in [the output](stationary.out) are strictly below one. Thus both boxes contain stationary points.

The [attachment test](range.py) maps the whole $(r,H_0)$ projection of each box into the stated window and tile. For $r=(a+b+(b-a)u)/20000$ and $10^8H_0=c+du+ev$, the radius $\rho$ in both $r,H_0$ gives uncertainty at most $20000\rho/(b-a)$ in $u$ and $(10^8\rho+|d|\Delta u)/e$ in $v$. Here $a,b,c,d,e$ denote the five chart integers. For each remaining coordinate $y_0,L,s$ add the midpoint discrepancy, the coordinate uncertainty and the two polynomial variation bounds as in §§2–3. The result is strictly below the surface uniqueness radius. This puts the stationary points on the graph, so by §3 they identify the extrema. Converting by $\gamma=r/6400$ and $T=128L$ yields the stated bounds.

## 5. Reading the plot

The [sample script](samples.py) finds two disjoint mark brackets at each of 299 interior parameter pairs on three circles. At each end it checks strict signs after including the entire height error. It encloses $L$ over the bracket by the derivative bound for the predictor plus the certified error, splitting across tile edges if needed. For the earlier level $p_0$ the full earlier height uncertainty is included. The endpoint values come from the marked point boxes at $p=0,p_0$ and two additional crossings at $p=1/160$. For those crossings the script brackets the height on the fold graph and uses $0.27<L_f'(r)<0.46$ for the period variation in scaled time. The [sample intervals](periods.csv) store bounds in units of $10^{-15}$ for $\gamma$ and $10^{-7}$ for period. The [figure](loops.py) joins their midpoints for illustration only. The continuous theorem follows from the preceding proof.

Run the [full replay](../VERIFICATION.md) to include the dependencies. The scope named `periods` rechecks just the new calculations. This computer-assisted argument has no new Lean formalization or external peer review.
