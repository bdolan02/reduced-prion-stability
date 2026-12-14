# Finite cover and rounding bounds

This note completes the [mathematical proof](EXTENSION.md) with the validation details for the finite calculation. The two headers for cubic arithmetic and the energy comparison are pinned to [75c8d7b](https://github.com/bdolan02/reduced-prion-stability/commit/75c8d7b47d6b9ac8051b79439a10190b7fe99aa3) via [inputs.sha256](inputs.sha256). Use the IEEE binary64 assumptions and operation bounds of [ARITHMETIC.md](../first-loss/ARITHMETIC.md), including rounding to nearest with ties to even, gradual underflow, no reassociation, no fused contraction, no fast math and no excess precision. The [original](../lower-band/VALIDATION.md) and [extended](../lower-extension/VALIDATION.md) validation arguments give the step recurrence, derivative majorants and size bounds. We detail all changes relevant to correctness.

## 1. Parameter and rectangles

[cover.cpp](cover.cpp) takes two one-digit arguments. The first selects an interval in $40000\gamma$ between consecutive members of $(8.875,7.5,6.25,5,4)$ in that order. The last left endpoint is $4/40000=1/10000$. All endpoints and shared faces are included. The second index specifies the rectangle.

| Indices | First coordinate | Second coordinate |
|---|---|---|
| 0–3, maxima | $[-1,2],[2,3],[3,4],[4,10]$ respectively | $[-18,-5.5]$ |
| 4–7, boundary | $[-618,-18]$ | $[-52,-20],[-20,-5],[-5,10],[10,128]$ respectively |
| 8, maximum | $[-2,-1]$ | $[-18,-5.5]$ |

The union of the five maximum rectangles is $[-2,10]\times[-18,-5.5]$. The four other rectangles cover $[-618,-18]\times[-52,128]$. Every root starts with its full exponent interval. Each coordinate is affine in its own fixed normalized variable on $[-1,1]$. On a maximum box the model forms $H=K+me^x$ from the other coordinates. The scaled exponent is divided by 40000 by a model operation. One normalized triple specifies the same starting point and parameter at every step.

The starting centers and radii are integer multiples of $2^{-4}$. After at most 38 bisections all have denominator dividing $2^{42}$ and magnitude at most 618. Since $618\cdot2^{42}<2^{52}$, subdivision and endpoint formation in binary64 are exact, including the upper bound on $M$. Every failed or inconclusive enclosure requests a split unless the calculation terminates with an error. Both halves are visited, including their common face. A successful leaf at depth $d$ contributes $2^{38-d}$ units. The program requires $2^{38}$ units per root. The depth limit on an inconclusive leaf, the limit of $10^8$ attempted steps per root and a weight failure are fatal. The 64-bit counts cannot overflow at these limits.

The choice of split coordinate, the 6000-step loop, the center time cutoff of 100 and the radius limits affect only the amount of effort. For every successful leaf one of the mathematical exclusions must hold. We can use a different positive reverse time for each initial point. The proof never assumes that the center time is valid across the box.

## 2. Taylor bounds at the smaller exponents

[advance.hpp](advance.hpp) keeps the earlier method of degree 12 in time with a remainder of order 13. For a fixed affine step $h$ with $0<h\le h_s<.5$, write $a,b,c$ for the derivatives of $x,H,y$ on the normalized time interval $[0,1]$. The identities are
$$
 (1+mK)a=h(K-H+mE),\qquad b=h(mH-1+lE),\qquad c=-hG,
$$
$$
 E_\theta=Ea,\qquad K_\theta=Kc,\qquad G_\theta=\gamma(128+G)(a-c).
$$
Initial model operations, inversion and convolution formulas are unchanged. The scalar majorant now uses $1/4500$ for each new force coefficient, since $0<\gamma\le71/320000<1/4500$. In the model recurrence the exponent is its own interval variable.

For clarity, use $E,K,G,H,D$ temporarily as norm bounds on the initial $e^x,32768e^y,|G|,|H|,|K-H+me^x|$. Changes of $x,H,y$ before first exit are bounded by $r,R,.5$ with $R$ the stored positive value. Use the following constants.

| Case | $r$ | Exponential factor $F$ | Force increment $I$ | First guard on stored $a_0$ |
|---|---:|---:|---:|---:|
| General | .5 | 1.65 | .04 | $<.49$ |
| Upper $x<-7$ and $E<.01$ | 3 | 21 | .14 | $<2.99$ |

At the start of each step the force argument has absolute value below $.25$ by the model guard. It changes by at most $t=(r+.5)/4500$, so the force changes by at most $128e^{.25+t}t<I$. Also $e^r<F$, and $|\Delta K|\le dK=1.4K h_s(G+I)$ by integration of $y'$ and $2(e^{.5}-1)<1.4$. Thus the absolute normalized velocities anywhere before first exit are bounded by
$$
 a_0=h_s(D+dK+R+(F-1)mE),\quad b_0=h_s(1+m(H+R)+FE),\quad c_0=h_s(G+I).
$$
Besides the table guard require stored $b_0<.99R$ and $c_0<.49$. With the same rounding margins as before, integration prevents a first exit from the proposed tube. The affine step is chosen heuristically and then validated, with its binary coefficients defining its exact value.

The positive recurrence bounds velocity coefficients of index 12 anywhere in this tube. It uses $FE,K+dK,G+I$ as auxiliary initial bounds, replaces differences by sums, drops division by $1+mK$ and bounds $l$ by one. The first two series recurrences are unchanged. The positive force recurrence uses division by $4500n$ for $1\le n\le12$, an exactly representable positive integer divisor. The previous per-block loss factor $1+10^{-11}$ is unchanged, including literal conversions, the small additive floors and fewer than 200 operations per path. The largest accumulated exponent of this factor is 49, giving a total below $1.000001$. Upper size estimates in the earlier validation still apply since the initial bounds and force majorant have only decreased under the same guards. The initial value $A=-618$ does not change the size argument. All incoming states pass the same norm guards, and there is no extrapolation of the force polynomial if its argument guard fails. The code adds 1.01 times the stored index-12 velocity bound divided by 13 plus $10^{-150}$ for each coordinate. This suffices by Taylor's theorem on the normalized interval.

## 3. Comparisons and escape tests

For $H<0$ the lower comparison with $\Phi(H)$ uses [exit_check.hpp](../first-loss/exit_check.hpp), unchanged. The energy upper estimate uses the same polynomial as before. All five energy thresholds are exact integers checked in [bounds.py](bounds.py). While the range of $A$ is wider, $u_0\in[-52-me^{-18},128]$ is unchanged. The cutoff only enlarges the magnitude of the additive term $-A$ to at most 618. Every term of these comparisons that depends on the starting point uses the original normalized variables.

The row and column comparisons in [barrier.hpp](barrier.hpp) use half-integers and integers. A row or column beyond the table, and a cell with zero target entry, skip the corresponding speed test. The target $Y=n/16$ is exact. A call to the primitive bound table requires $-320\le n<-76$, hence its index is between 0 and 243 inclusive. The index 244 is also checked by the rational script. The signs of $y_L-Y$ and $x_U-y_L$ are determined by comparison of certified binary endpoints. The direct test $y_L\ge Y$ does not need the restriction $x_U\le y_L$.

For (1), the implementation uses $20.1$ and $401$ in place of $20$ and $400$. The magnitudes of $x_U,y_L,H_L$ are guarded below $10^4$. Here are conservative absolute error bounds, taking unit roundoff $u=2^{-53}$.

* The subtraction $y_L-x_U$ has error below $3\cdot10^{-12}$. The minimum with 600 is 1-Lipschitz. When the computed test passes, the clipped value is positive and the absolute error in its square is below $10^{-8}$.
* For the gap branch $0<a=Y-y_L<10000$ and the error in $a$ is below $2\cdot10^{-12}$. All values of $J$ are exactly representable, at most 8. The error of $Ja$ is below $3\cdot10^{-11}$ including the multiplication. At magnitude below 90001 each of the next two additions or subtractions costs less than $1.1\cdot10^{-11}$. The literal $.01$ contributes less than $2\cdot10^{-18}$. Applying positive parts cannot enlarge the errors. The computed $P=L(0)+L(a)$ therefore has error below $10^{-10}$ and magnitude below 100001.
* The error of $aP/2$ is below $10^{-6}$ including rounding. The remaining operations use $B_Y\le150$ and $C\le162$. Errors from adding $B_Y$, multiplying by $C$ and adding 401 are below $6\cdot10^{-8}$, $10^{-5}$ and $10^{-5}$ respectively before propagation. Together they give a total error below $.001$ on the right with 401. Subnormal absolute errors are negligible at these bounded scales. Hence every successful floating comparison implies (1).

All exponentials in the scalar checks use rational series bounds. The degree-96 sum for nonnegative $z\le50$ is a lower bound. The upper bound adds the first omitted term divided by $1-z/98$. Invert the two endpoints for negative arguments. The [replay](verify.py) checks all inputs, all nonzero comparison cells, each process exit, all labels and totals, and the complete transcript bytes.
