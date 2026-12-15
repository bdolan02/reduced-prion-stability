# Checking the maximum calculation

[bdolan02](https://github.com/bdolan02) · Integer verification with OpenAI Codex (GPT-6)

This note describes the finite implication in [the maximum principle](README.md). The differential equations are due to [Gabriel](https://doi.org/10.3934/mbe.2015.12.789). We use the scaled chart from [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) and the [previous integer arithmetic](../right-recovery/fixed/README.md). The point of using only this stationary surface is that a single extreme value bounds the entire trajectory in both directions.

## 1. Reproduction and dependencies

From the repository root, with Python 3.9 or newer and a C++20 compiler supporting a signed 128-bit integer type, use

~~~sh
shasum -a 256 -c longer-recovery/inputs.sha256
python3 -I -B right-recovery/trap19.py --extended
python3 -I -B longer-recovery/identities.py
python3 -I -B longer-recovery/verify.py --jobs 2
~~~

The first calculation reproduces [the extended row](../right-recovery/extended.out). The second is a [short exact check](identities.txt) of the energy, curvature, scalar inequalities and rounding allowances. It uses polynomial identities over rational numbers, exponential bounds by Taylor expansion with a geometric tail, and positive terms of the series for $\log2$. The full driver builds in a temporary directory. Its default is one worker. Each worker also has a supply process which usually waits on the pipe. The time calculations use arbitrary integer proposals. The suggested partition and its digest can depend on compiler and platform.

[Seven inherited digests](inputs.sha256) bind the earlier headers. [build.py](build.py) modifies copies of two floating-point headers to accommodate the new interval and export timing and speed proposals. Neither is included by [the integer verifier](check.cpp), which uses the original grid, flow and rules headers unchanged. The floating-point code in [suggest.cpp](suggest.cpp) can be treated as an untrusted source of subdivisions, test choices, log centers, peak caps, speed levels and durations. The results rely on integer confirmation of every decision. When the proposed upper bound of $x$ lies just above a change of tube width, the supplier may split one duration into two. Each coefficient is split into two exact grid integers with the original sum. This avoids occasional rejections when a sharper integer bound on $x$ selects a wider tube with a larger estimate of the variation in $y$. Each shorter step must pass the same integer enclosure test. The numerical certificates for the exact fold itself are separate dependencies only when combining intervals.

## 2. Subdivision

The two starting boxes are precisely (8) of the [proof](README.md). They include all faces, in particular both copies of $h=0$ and both parameter endpoints. The parameter polynomial initially represents $q=40000\gamma$. The checker reconstructs the three independent affine polynomials on $[-1,1]^3$ with variable slots $1,2,10$. Their constant coefficients are midpoints. Every split replaces exactly one closed interval with its two closed halves. The exact midpoint must exist in the $2^{-72}$ grid. This is checked at every step. The maximum permitted depth is 56.

[verify.py](verify.py) requires two complete preorder trees. The bytes 0, 1 and 2 as ASCII digits denote splits along $x,h,q$ respectively. Uppercase letters A through K denote terminal boxes. The driver splits into subtrees of at most 2,048 terminal boxes and checks prefix coverage separately. Along a prefix the pairs of letters ab, cd and ef denote the lower and upper children of axes 0, 1 and 2 respectively. Both children of the same axis must be present to replace them by a parent, until only the empty path remains.

For each prefix the checker starts from the hard-coded root, applies the indicated bisections and requires both children at each internal vertex in its input. It also checks the total mass with weight $2^{56-d}$ at depth $d$, and requires the end of the stream immediately after the full subtree. The table, digest, depths, numbers and types of leaves, and numbers of propagated steps are compared on completion. Even a different valid tree fed through a pipe would still have to prove the entire closed prefix box.

## 3. Local tests on the stationary surface

Use the notation and numbering of [the main proof](README.md). All comparisons prove strict inequalities where required by the argument. The tests use the cubic models and outward error bounds of [the integer grid](../right-recovery/fixed/grid.hpp). The comparisons proving exclusion can be weaker than the corresponding strict analytical bounds. For example $B\le0$ contradicts $B>0$.

| Code | Contradiction or exclusion |
|---|---|
| A | The upper bound on $C$ is at most $79/8$, contradicting (4). |
| B | $B\le0$, or $365B<A$, or the reconstructed height is outside $[-15.5,-4.5]$. |
| C | The starting point enters the trap by (11). |
| D | The left side of (9) is strictly positive. |
| E | A bound or flight and speed test already gives a contradiction at the start. |
| F | A bound or flight and speed test gives a contradiction after propagation. |
| G | At the propagated point $\mathcal E-C>0$, using the same initial variables in both terms. |
| H | A propagated bound, flight or speed contradiction as for F. |
| I | The propagated point enters the trap by (11). |
| J | At the propagated point $y+C<-1.001$, contradicting (5). |
| K | The left side of (10) is strictly positive. |

The distinct codes F and H record different proposal paths. Both are checked by the same test. The sign of time is immaterial to the implication for a complete trajectory. A, B, C, D, E and K require zero steps. F through J require one to 2,000 steps.

For (9) and (10) the needed partial derivatives are
$$
 \begin{aligned}
 A_t&=m[m^2t^2+2(P+mh)t],& A_h&=m(mt^2+2h),\\
 B_t&=P+m^2t+mlh,& B_h&=mlt-2m^2h .
 \end{aligned}
$$
When division is required, both $A$ and $B$ must have strictly positive lower bounds. For a denominator $u$ with small center, scale by a power of two $d$ until the center of $du$ exceeds $1/2$ and use $1/u=d/(du)$. Each intermediate model must satisfy the size and reciprocal guards of the integer grid. To reconstruct $y$ take any proposed grid number $v\in[-20,0)$ and form
$$
 z=(A-32768e^vB)/(32768e^vB),\qquad
 y=v+z-z^2/2+z^3/3+\varepsilon .
$$
For model norm $a<.45$, the omitted terms satisfy $|\varepsilon|\le a^4/[4(1-a)]\le .46a^4$. The [exponential and reciprocal checks](../right-recovery/fixed/README.md) supply all operand enclosures.

## 4. Propagation and nonlocal tests

The [unchanged fixed-point solver](../right-recovery/fixed/flow.hpp) integrates (2) in reverse time, permitting signed durations. Each duration has four arbitrary coefficients at indices $0,1,2,10$ in units of $2^{-59}$ and norm at most 4. Those coefficients exactly specify the polynomial used. The solver encloses each flow endpoint by the same order-13 time remainder as in the [earlier analysis](../right-recovery/fixed/README.md). All intermediate enclosures, including the start of each step, must meet the solver's guards.

The actual $\gamma$ lies in (1) by construction. The integer division used in recovering it from $q$ must also yield an enclosure strictly inside $(.00213,.002501)$. At each step the norm of $\gamma(x-y)$ must be below $1/4$. With the largest log widths $84$ and $1/2$ the earlier derivative bound for the force remains valid since
$$
   128\exp(1/4+.002501\cdot84.5)<204 .
$$
The remainder at the start is at most $128e^{1/4}(1/4)^{13}/13!<2000000\cdot2^{-72}$. All other time recurrences, caps and guards are unchanged.

The peak cap $M_0\in[2,8.53125]$ must be the universal bound $8.53125$ or pass $U(M_0)>C$. The height test from [rules.hpp](../right-recovery/fixed/rules.hpp) verifies $\Phi(-L)>\min(5028,\max(4,e^{M_0}-1-M_0))$ with 64 positive terms. This suffices by (3) and [CONTACT §1](../right-recovery/CONTACT.md). In particular $X,H>-L$. Direct contradictions include $H>128$, $H\le-L$, $x>M_0$ and $y\ge-4.5$. The remaining tests use the earlier flight inequality and the two speed inequalities from CONTACT §§3–4. The alternate proposed levels must pass the same tests as the original ones. The condition $H\le126$ persists along the relevant rising flight, as required in that proof. The extended secant estimate in §1 of the main proof justifies the constant 140.

In (11) the checker first rounds the lower bound $w_1$ down and caps it at 1. It rounds both absolute values up, uses lower bounds for all positive denominators and upper bounds for numerators. Its extra positive ratio primitive computes $\lceil 2^{44}a/b\rceil\,2^{-44}$ for nonnegative stored integers $a<2^{82}$ and $0<b<2^{97}$. The numerator with the upward adjustment is less than $2^{126}+2^{97}<2^{127}$. The result is checked before rescaling to the grid. The scalar suggestions are signed 64-bit integers in units of $2^{-44}$. Their magnitudes after conversion are at most $2^{91}$. Each duration coefficient is at most $2^{76}$ in grid units before the norm check. The grid guards apply to all polynomial and scaled products. The additional fourth-power error uses a factor of 46 on a value at most one in real units. Depth, step and leaf limits keep the counters within 64 bits. The recursive mass check sums positive partition weights, with sum at most $2^{56}$.

Every exclusion contradicts a necessary condition on the same complete trajectory. The maximum is taken over the whole compact set. There is no assumption of a period or recurrence at the selected point.
