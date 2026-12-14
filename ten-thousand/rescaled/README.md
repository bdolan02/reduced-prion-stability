# A second calculation using a different time variable

This optional check establishes the same exclusions as the [primary calculation](../VERIFICATION.md). It uses the same analytical reduction, integer speed table and binary64 assumptions. It implements the flow, error bounds, subdivision and termination logic separately, with a different vector field along the same orbits. It uses neither the primary integrator nor previously accepted boxes. The same producing AI wrote both programs. Separate AI reviews contributed additional mathematical and arithmetic checks.

From this directory with Python 3.9 or later and a C++20 compiler, run

~~~sh
python3 -I -B verify.py --jobs 3
~~~

The default is one process. [The script](verify.py) works offline with assertions enabled. It uses a new temporary directory, checks the shared scalar inequalities with the actual [table](../levels.hpp), checks the constants below and compiles [recheck.cpp](recheck.cpp) with C++20, -O3, -Wall, -Wextra, -fno-fast-math and -ffp-contract=off. It requires exact agreement with the [second transcript](cover.txt).

## 1. Change of time

Keep the notation of [the proof](../EXTENSION.md). Let $s$ denote reverse scaled time. Introduce $\xi$ by $ds/d\xi=D=1+mK$. We have $1<D<1+284m$ on a putative minimal set. Thus both parametrizations trace the same trajectories with increasing time. A contradiction at any positive $\xi$ excludes the point.

Hold an affine step $h>0$ fixed while normalized time $\theta$ runs from 0 to 1 with $d\xi/d\theta=h$. Write $a=x_\theta$, $b=H_\theta$, $c=y_\theta$. The equations are now
$$
 a=h(K-H+mE),\quad b=h(v+mKv),\quad
 c=-h(G+mKG),\qquad v=mH-1+lE .
$$
The auxiliary variables obey
$$
 E_\theta=Ea,\qquad K_\theta=Kc,\qquad
 G_\theta=\gamma(128+G)(a-c).
$$
The explicit products replace the division by $D$ in the primary scheme. [The step routine](dynamics.hpp) forms velocity coefficients 0 through 12, using ordinary power series with coefficient $j$ equal to derivative $j$ divided by $j!$. The integral of a velocity coefficient of index $j$ contributes its value divided by $j+1$ to the state evaluated at $\theta=1$. This gives degree 13 in time, with a remainder bounded by a uniform majorant for the velocity coefficient of index 13 anywhere in the step divided by 14.

## 2. Tube and remainder

Temporarily denote initial upper bounds on $E,K,|G|,|H|,|K-H+mE|$ by $e,k,g,H_0,u$. Let $r$ be the norm bound on the chosen step. We require $h>0$ pointwise and $10^{-12}<r<.45$. Let $R$ be the positive stored radius for $H$. Allow changes of $q,R,.5$ in $x,H,y$ respectively. For $x$ initially bounded above by $-7$ with $e<.01$ use $(q,F,I)=(3,21.5,.145)$. Otherwise use $(.5,1.66,.041)$.

We have $e^q<F$ and $\gamma<1/4400$. At the initial point $|\gamma(x-y)|<.25$ by a guard. Thus the force increment is at most $128e^{.25+t}t<I$, where $t=(q+.5)/4400$. Within the proposed tube $D\le D_*=1+1.66mk$ follows directly from the half-unit margin in $y$. Put
$$
 C_0=rD_*(g+I),\quad \Delta K=1.41 k C_0,\quad
 A_0=r(u+\Delta K+R+m(F-1)e),\quad
 B_0=rD_*(1+m(H_0+R)+Fe).
$$
These bound the absolute velocities in order $c,a,b$. Indeed $|y-y(0)|\le C_0$ by integration and $2(e^{.5}-1)<1.41$. Thus the change in $K$ is at most $\Delta K$. The stored tests require $C_0<.485$, $B_0<.98R$ and $A_0<2.98$ or $A_0<.485$, respectively. The rounding bounds below preserve strict margins, so integration rules out a first exit.

For a majorant at any intermediate point, start with $Fe,k+\Delta K,g+I$ for $E,K,G$, and $1+m(H_0+R)+Fe$ for $v$. In the coefficient recurrence replace differences by sums, use $l\le1$, $h\le r$, $\gamma\le1/4400$ and the above velocity bounds at order zero. In particular for $n\ge1$ the bound on $v_n$ is $mB_{n-1}/n+E_n$, using the majorant coefficients on the right. Both products $Kv$ and $KG$ retain the full convolution through the current degree. Induction then bounds every absolute coefficient.

## 3. Arithmetic

Use the IEEE binary64 assumptions of the [primary validation](../VALIDATION.md), also for multiplication and the basic square-root operations in the step heuristic. The actual binary coefficients of $h$ define the step, checked before use. The precision of the heuristic does not enter the enclosure proof.

[Cubic arithmetic](cubic.hpp) stores the constant and all nonconstant monomials up to total degree 3 in three variables on $[-1,1]^3$, together with one nonnegative error radius. The ordered exponent triples are generated in increasing total degree. Each product coefficient uses exactly those pairs of triples adding to the desired degree vector. There are at most eight pairs for a coefficient. For degree masses $A_i,B_i$ and full masses $A,B$ (sum of absolute coefficients and radius), a valid discarded mass and input error bound is
$$
 A_3(B_1+B_2+B_3)+A_2(B_2+B_3)+A_1 B_3+r_A B+r_B A.
$$
The first three terms cover all products of degree at least four. The last two terms count $r_A r_B$ twice. This gives a conservative bound.

Write $u=2^{-53}$. Apart from the absolute subnormal terms, the error in a positive sum of at most 21 terms is bounded by $22u$ times the sum. Each rounding path in a retained product coefficient passes through at most eight operations. The error over all retained coefficients is at most $10uAB$. Expanding the nonnegative error formula as a sum, each summand involves fewer than 50 rounding operations including the two mass sums. The bound before rounding is at most $2AB$, so its loss is below $110uAB$. The added $2^{-44}AB=512uAB$ leaves ample slack after rounding. Addition, constant scaling and division by a positive integer use $2^{-47}=64u$ times the computed mass. These actions have one rounding per entry followed by the padding in the radius. Relative to the computed mass the total initial error is at most $2u$ times that mass apart from subnormal terms. The norm, radius, endpoint and radius-increase operations have the same or greater slack, including the allowance on the constant coefficient in the endpoint calculation. Floors near $10^{-235}$ cover the absolute losses, with fewer than 1000 elementary operations per cubic product. Subnormal losses inside the sums of nonnegative binary numbers are zero. A product uses $(2^{-44}A)B$ for its allowance. Each nonzero mass $A$ entering such a product is at least $10^{-236}$, either from the floor in a preceding operation or from a direct initialization. The direct inputs are constants, dyadic initial coordinates or a step model of norm exceeding $10^{-12}$. Thus the first scaling cannot underflow before multiplication by a large $B$. Any absolute losses in the coefficient products and the nonnegative mass products are only summed within that operation.

The scalar exponential routine uses a zero center with radius $2\cdot10^{-21}$ below $-48$. Otherwise it requires the input at most 12 and applies Horner evaluation through degree 18 at $1/128$ of the argument, then seven squarings. For $d=3/8$ an absolute error bound before squaring is
$$
 \left(2u(1+3d)+d^{19}/19!\right)e^d+10^{-300}.
$$
Indeed each term of order $i$ passes through at most $3i+1$ rounded operations. Sum their absolute bounds as an exponential series, as in [the earlier proof](../../first-loss/ARITHMETIC.md). Convert to relative error with $e^d$, then use 128 copies of this factor and 127 further rounding factors. The resulting error is below $10^{-12}$ relative, covered by $2\cdot10^{-12}$ times the stored value. A very negative interval can instead use a zero center with the scalar bound at its upper endpoint. Otherwise expansion in the nonconstant part, of norm $v<.95$, uses a cubic polynomial and a tail at most $ev^4/24<.12v^4$. The force series for $128(e^t-1)$ uses degree 14 and norm below $.25$, with tail at most $128e^{1/4}4^{-15}/15!<10^{-18}$.

For the nonnegative scalar majorants use the per-expression loss factor $\lambda=1+10^{-11}$. Each path across one initial expression, convolution row or velocity row has fewer than 250 basic operations including literal conversions, contributing less than $3\cdot10^{-14}$ in relative error. In each recurrence block a subnormal loss of at most $2^{-1074}$ per rounding is covered by the row floors near $10^{-235}$, even for the initial expressions whose products involve factors up to $10^8$. The stored $R$ is itself the chosen extent of the tube. For the three auxiliary bounds, the source term $v$ and the velocity bounds respectively, start with loss exponents $Q_0=V_0=P_0=1$. The bounds for $i\ge1$ can use
$$
 \begin{aligned}
 Q_i&=1+\max_{0\le j<i}(Q_j+P_{i-1-j}),\\
 V_i&=1+\max(P_{i-1},Q_i),\\
 P_i&=1+\max\{P_{i-1},Q_i,V_i,
          \max_{0\le j\le i}(Q_j+V_{i-j}),\max_{0\le j\le i}(Q_j+Q_{i-j})\}.
 \end{aligned}
$$
These follow by adding exponents in a product, taking the larger one in a sum and charging one per block. In particular $P_{13}=66$ and $\lambda^{66}<1.000001$. The guard gaps suffice for the tube proof. The remainder uses $1.02$ times the index-13 velocity majorant divided by 14 plus $10^{-130}$.

For size control the initial step quantities have sum below $10^8$. Nonconstant scalar rows are guarded at $10^{30}$ and model rows at $10^{35}$. Each new auxiliary row sums at most 13 products, with mass below $10^{75}$ even after the difference and exponent operations. Each new source has mass below $10^{76}$. A velocity row uses at most 13 of their products with additional constant scaling and step multiplication. All intermediates are below $10^{160}$ before rechecking the row. This uses that a model product has mass at most three times the product of the masses enlarged to at least one. A stricter incoming state guard of $10^{42}$ and the exponential argument guards handle the remaining operations. The energy comparisons outside the loop use only the starting coordinates and a current state passing these guards. The preparatory powers in the denominator-cleared estimate below involve only the initial $u$ and its fixed small scalings. Even with the general incoming state bound the powers of the trial variable have degree at most five, which keeps the intermediates below $10^{250}$.

## 4. Analytical tests in the new calculation

The analytic estimates of [Section 2](../EXTENSION.md) let us use $M\le8.53125$ and $y<-5.1875$. Both thresholds are dyadic and weaker than the proved bounds $8.525$ and $-5.2$. These estimates are needed here even though the primary calculation can omit them.

We replace the integrated gap estimate entirely. At a point where $x<y<Y$, suppose $T=y+\Psi_\gamma(y-x)>Y$. With $d=y-x>0$ in reverse scaled time we have $T'>0$. While $y<Y$ and $d>0$, the inequality $\Psi_\gamma(d)\ge T(0)-Y>0$ bounds $d$ away from zero. Hence $y'=128(1-e^{-\gamma d})$ has a positive lower bound. The orbit must reach $y=Y$ in finite reverse time with $x\le y$. The same conclusion is immediate if $y\ge Y$ already. On the approach any required bound $H\le h_0\le100$ persists by the boundary sign in [Section 3](../EXTENSION.md). Consequently the speed comparison at the target remains applicable.

Given binary endpoints $y_L>x_U$ and $y_L<Y$, let $d_0=y_L-x_U$, $g$ a positive lower bound on $\gamma$. It suffices to have
$$
 g d_0^2(1/2+g d_0/6)>Y-y_L .
$$
This follows from the positive series for $\Psi_\gamma(d)$ and monotonicity for positive arguments. The program rounds each nonnegative operation on the left toward zero by moving one binary64 value after rounding to nearest. It moves the positive difference on the right one value toward positive infinity. A zero lower intermediate remains a valid lower bound. Code 6 uses this comparison with a target from the [speed table](../levels.hpp). Code 8 uses $Y=-5.1875$, which contradicts the height bound. Neither needs the primary panel constants $C,J$ or the primitive cost table.

The boundary energy test is also evaluated differently. Put $u=B-me^A$, $D_0=1+mu>1/2$, $w=H-u$, $z=-mw$ and $W_0=A+1-e^A+u/500$. The lower bound for $\Phi(H)-Z_0$ from [the energy comparison](../../lower-band/LOWER.md), multiplied by $D_0^5$, is
$$
 W_0D_0^5+wuD_0^4+w^2\left(D_0^3/2+zD_0^2/3+z^2D_0/4+z^3/5\right).
$$
Strict positivity when $H<0$ suffices. No model reciprocal occurs. The remaining exit codes have the meanings in [the primary proof](../EXTENSION.md), with codes 1 and 4 using the tighter analytic bounds.

## 5. Covering the continuum

The four closed panels and nine closed rectangles are the same as in [the primary calculation](../VALIDATION.md). All endpoints are integers in units of $2^{-42}$. Each successful leaf contributes $2^{38-d}$ at depth $d$ to a required total of $2^{38}$ per root. Every subdivision checks that the midpoint is interior and the two sides have exactly equal lengths. Both children are visited, starting with the upper child. We additionally require the number of leaves to equal one plus the number of subdivisions. An unsuccessful enclosure earns no weight. Depth exhaustion or more than 90 million attempted steps in a root is fatal.

Each transcript row gives PASS, panel index, rectangle index, leaves, step attempts, greatest depth, number of splits and counts of codes 1 through 10 in order. The two cover algorithms need not form the same leaves. Each must cover all 36 roots on its own.

## 6. Recorded totals

All 36 starting regions were recomputed from scratch using the rescaled equations. Code 10 is a transfer to the separately excluded crossing surface. The boundary calculations use no such transfers.

| $40000\gamma$ | Roots | Accepted boxes | Step attempts | Greatest depth | Code 10 |
|---|---:|---:|---:|---:|---:|
| $[4,5]$ | 9 | 369,133 | 120,302,362 | 24 | 210 |
| $[5,6.25]$ | 9 | 321,336 | 98,514,085 | 22 | 258 |
| $[6.25,7.5]$ | 9 | 218,751 | 62,576,471 | 22 | 282 |
| $[7.5,8.875]$ | 9 | 182,942 | 49,411,444 | 22 | 318 |
| **All** | **36** | **1,092,162** | **330,804,362** | **24** | **1,068** |

The SHA-256 digest of the [ordered transcript](cover.txt) is baab6ccc6a55ec6117d5e935b7d54d0767ccc40b8241c4dc4f0a1fdbb1f76c8c. A fresh run with three workers took about 1,607 seconds elapsed. This computation and the primary one cover the same parameter set. The counts reflect two different subdivisions of that set and should be reported separately. Neither calculation has been formalized in Lean.
