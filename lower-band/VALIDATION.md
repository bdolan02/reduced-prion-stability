# Validation of the lower interval

This note specifies the finite calculation used in [the proof](LOWER.md). All mathematical decimal constants denote rationals. The [pinned inputs](inputs.sha256) include the earlier [arithmetic argument](../first-loss/ARITHMETIC.md), [cubic model operations](../first-loss/peak.hpp) and [energy comparison](../first-loss/exit_check.hpp). These headers are used unchanged. We spell out the changes to coverage, the Taylor remainder and the stopping tests.

## Closed boxes and stopping

[The program](cover.cpp) takes two one-digit arguments, the interval index $i=0,\ldots,6$ and the rectangle index $j=0,\ldots,7$. The scaled coordinate $40000\gamma$ ranges from $q=28-2i$ to $q+2$. These intervals cover $[16,30]$ with their shared faces.

| Indices | First coordinate | Second coordinate |
|---|---|---|
| 0–3, maxima | $[-1,2],[2,3],[3,4],[4,10]$ respectively | $[-18,-5.5]$ |
| 4–7, boundary | $[-258,-18]$ | $[-52,-20],[-20,-5],[-5,10],[10,128]$ respectively |

Each root starts with its full exponent interval. Hold $(s,t,w)\in[-1,1]^3$ fixed but arbitrary, using one variable per coordinate. In the maximum case the initial $H$ is a function of the first two coordinates. The scaled parameter is affine in $w$ and is divided by 40000 by a model operation. It stays fixed throughout a trajectory.

Each failed enclosure or inconclusive integration requests a split unless a fatal limit is reached. Both children are visited, including their common face. The starting centers and radii are multiples of $1/4$. After at most 38 bisections all centers, radii and endpoints have magnitude at most 258 and denominator dividing $2^{40}$, hence require at most 49 significant binary digits. The upper endpoint $u+dx$ of a maximum box is exact. Every successful leaf of depth $d$ contributes $2^{38-d}$ to its root. The required weight is $2^{38}$ for each of 56 roots. An unresolved leaf at depth 38, a failed weight check or exceeding $10^8$ attempted steps per root is fatal. All counters fit in 64 bits.

The step count, center time, radius limits and preferred split direction are heuristics. None can exclude a box. A positive reverse time may depend on all three variables. Exceeding the proposed maximum at any one such time suffices. Code 10 uses an exact upper bound on $M$ and a strict upper test on $y$. It applies only to the maximum rectangles. [The replay](verify.py) separately checks the labels, counts, eligibility of each transfer, process statuses and transcript bytes.

## Enclosing the reverse flow

Use the binary64 assumptions, cubic truncation, norm, reciprocal, exponential and force estimates of [the arithmetic argument](../first-loss/ARITHMETIC.md). In particular the force model requires $|\gamma(x-y)|<1/4$ initially in each step, enforced by a norm guard. Arithmetic must use round to nearest, ties to even, gradual underflow, no unsafe reassociation, no fused contraction and no excess precision.


[The stepper](advance.hpp) chooses an affine step $h=h(s,t,w)$ so that nearby points can advance at slightly different rates. The choice uses an approximate projection on the velocity. Only the resulting binary coefficients matter. The guards enforce $0<h\le h_s<.5$, where $h_s$ is the model norm and $h_s>10^{-10}$. Hold this step fixed while the normalized reverse time $\theta$ runs from 0 to 1. Summed center times only control the work budget.

Let $a,b,c$ be respectively the series for the normalized time derivatives of $x,H,y$. Power coefficients have no extra factorial in their evaluation. The recurrences follow from
$$
 \begin{aligned}
 (1+mK)a&=h(K-H+mE),& b&=h(mH-1+lE),& c&=-hG,\\
 E_\theta&=Ea,& K_\theta&=Kc,&G_\theta&=\gamma(128+G)(a-c).
 \end{aligned}
$$
A state coefficient of index $n>0$ equals the corresponding velocity coefficient of index $n-1$ divided by $n$. In solving for $a_n$ only the constant term $1+mK_0$ is inverted. The model loop forms velocity coefficients 0 through 11 and sums the state through degree 12. For each coordinate the Lagrange remainder is bounded by a uniform upper bound on the absolute velocity coefficient of index 12 at **any** intermediate point divided by 13.

### First-exit bounds

Use $E,K,G,H,D$ temporarily for initial norm bounds on $e^x,32768e^y,|G|,|H|,|K-H+me^x|$. Allow coordinate changes $r,R,.5$, where $R$ is the actual positive binary value chosen in the majorant. The following table supplies an exponential factor $F$ and an additive force increment $I$.

| Case | $r$ | $F$ | $I$ | guard on stored $a_0$ |
|---|---:|---:|---:|---:|
| General | .5 | 1.65 | .14 | $<.49$ |
| Upper $x<-7$ and $E<.01$ | 3 | 21 | .48 | $<2.99$ |

Before a first exit, the exponential is bounded by $FE$ and changes by at most $(F-1)E$. The force argument changes by at most $t=(r+.5)/1250$. Thus the force changes by at most $128e^{.25+t}t<I$. Integrating the $y$ equation gives $|\Delta y|\le h_s(G+I)$. Also $|\Delta y|\le.5$, hence $|\Delta K|\le dK=1.4K h_s(G+I)$ by $2(e^{.5}-1)<1.4$.

With the actual denominator at least one, bounds on the absolute normalized velocities at every such point are
$$
 a_0=h_s(D+dK+R+(F-1)mE),\qquad
 b_0=h_s(1+m(H+R)+FE),\qquad c_0=h_s(G+I).
$$
Besides the table guard require the stored $b_0<.99R$ and $c_0<.49$. With the rounding margins below, the three velocities are then strictly bounded by the permitted changes on a normalized interval of length one. Integration prevents a first exit. The reverse field is smooth on the closed box.

### Remainder and size

Initialize the positive auxiliary series at $FE,K+dK,G+I$. Use the same convolution identities with plus signs, replacing $a-c$ by $a+c$, $h$ by $h_s$, $\gamma$ by $1/1250$ and $l$ by 1. For $a_n$ the convolution with the nonconstant part of $K$ is added in absolute value and division by $1+mK_0$ is dropped. Thus the scalar loop majorizes the absolute coefficients needed by Taylor's theorem.

In the positive scalar recurrence every individual initial expression, auxiliary row or velocity row (including its convolution) costs fewer than 200 rounding factors per path. Literal conversions are included. Each block on its computed inputs is bounded above in exact arithmetic by $\lambda=1+10^{-11}$ times its stored result. Relative losses are below $3\cdot10^{-14}$. The small floors on each row cover absolute errors below $10^{-300}$, since subnormal losses only enter sums, divisions or scaling by numbers at most 1, apart from initial products with factors bounded by $2\cdot10^9$. The quantity $R$ itself is chosen freely. Starting with weights $P_0=Q_0=1$ for velocity and auxiliary rows, valid exponents of $\lambda$ are
$$
 Q_n=1+\max_{0\le j<n}(Q_{n-1-j}+P_j),\quad
 P_n=1+\max\{Q_n,P_{n-1},\max_{0\le j<n}(P_j+Q_{n-j})\}.
$$
For $n\ge1$ these give $Q_n=4n-1,\ P_n=4n+1$. Thus $\lambda^{49}<1.000001$. This justifies both the first-exit margins and the final factor $1.01$ plus $10^{-150}$ in the remainder.

### Size and decision tests

For a coarse overflow bound take $\mathcal N=\max(1,L)$, where $L$ is the coefficient mass plus remainder, or the absolute value for a scalar. A model product costs at most $3\mathcal N_1\mathcal N_2$, addition at most $1.001(\mathcal N_1+\mathcal N_2)$. The inverse used in the step has $\mathcal N<20$ by the geometric polynomial with argument norm below $.5$ and point factor at most 2. Initial auxiliary and velocity magnitudes are below $10^{10}$. In particular $FE$ is at most $1.65\cdot10^9$ in the first case and $.21$ in the second, $h_s(G+I)<.5$ with rounding slack and $K<10^9$. For the initial model $a_0$, $h_sD<3$ by the guard. The guards on the other input norms and $h_s<.5$ bound the remaining two initial model velocities directly. With $C=10^{24}$ the velocity rows have $\mathcal N\le10^{10}C^n$, and auxiliary rows for $n\ge1$ have $\mathcal N\le10^{22} C^{n-1}$. Indeed auxiliary convolutions have at most 12 products of inputs whose magnitudes multiply to at most $2.01\cdot10^{20}C^{n-1}$ including a possible difference. The force convolution has the additional 128 term followed by multiplication by the exponent model of norm below $.001$. The nonconstant denominator convolution in the velocity calculation is below $4\cdot10^{33} C^{n-1}$ before its factor $m$ and the reciprocal, which together cost at most $60m$. These estimates fit the induction and leave all intermediate magnitudes below $10^{301}$. Before the loops, incoming state norms are checked below $10^{50}$, exponentials have explicit range tests and all reciprocals have a constant term above $.5$. Failure of an enclosure test always causes subdivision or a fatal depth failure.

## Rounding in the escape comparison

[The barrier test](barrier.hpp) uses certified one-sided endpoints. The comparisons with $-4.75$, the four target levels and the stated upper bounds for $M,H$ use exactly representable thresholds. When $y_L<b$ the floating-point version of (4) in [the proof](LOWER.md) uses $20.1$ and $401$ in place of $20$ and $400$. The following absolute error bounds suffice.

* The guard restricts the magnitudes of $x_U,y_L,H_L$ to less than $10^4$. The differences $y_L-x_U$ and $a=b-y_L$ have errors below $3\cdot10^{-12}$ and $2\cdot10^{-12}$ respectively. Clipping by 240 cannot enlarge the error. On a successful test the gap is positive and the error of its square is below $10^{-8}$.
* We have $a<10007$, $J\le2$ and $L<30015$. The positive part is 1-Lipschitz. With $u=2^{-53}$, the rounding of $J$ costs at most $2u$, the rounding of $.01$ at most $.01u$. The propagated errors in $Ja$ are below $10^{-11}$, including its multiplication. Two additions at magnitude below 30015 contribute less than $7\cdot10^{-12}$. Thus the computed $L$ is within $3\cdot10^{-11}$ even in cancellation.
* The product $aL$ has absolute error below $5\cdot10^{-7}$ including the final rounding. Since $B_b\le150$ and $C\le42$, the computed right side with 401 has error below $.001$. Absolute errors from subnormal results are negligible under these bounded multipliers. Both margins are therefore strict.

All energy comparisons use the model bounds, including the comparison with the initial state on the same normalized box. No rounded center trajectory alone licenses an exclusion.

