# Validating the finite cover

This note gives the arithmetic argument for [the global attraction proof](ATTRACTION.md). The [return calculation near the fold](passage/CHECKS.md) uses a separate verifier. All mathematical endpoints here are exact. Every heuristic choice in the cover is followed by a bound or affects only the subdivision order.

## Which points are checked

[cover.cpp](cover.cpp) has a fixed list of eight boxes. In the first four the coordinates are $(x,y,40000\gamma)$ and in the last four they are $(A,B,40000\gamma)$. Together they cover the two rectangles of the proof times $[30,32]$. All centers and radii are exact dyadics. Each unsuccessful check bisects one closed interval and visits **both** children. Magnitudes are at most 200, the starting endpoints are on the half-integer grid and the maximum depth is 38. Even the last centers and radii therefore have denominator dividing $2^{40}$ and need fewer than 53 significant bits. This also makes the upper bound $u+dx$ exact. Every successful leaf at depth $d$ adds $2^{38-d}$ units of weight to its own root. The required total per root is $2^{38}$. An unresolved leaf at depth 38 raises a fatal error. Counts and weights fit in unsigned 64-bit integers even at the depth and step limits.

On each box let $(s,t,w)\in[-1,1]^3$ be fixed but arbitrary. The initial state and the scaled parameter depend affinely on these variables before applying the graph formula for $H$ in the maximum case. Every chart evaluation, computed time and comparison on a leaf uses the **same** three variables. An earlier point outside the necessary inequalities at any one reverse time suffices. The time can depend on the starting point and parameter. No common return time is inferred.

## Cubic models

[peak.hpp](peak.hpp) encloses a real function by a polynomial of total degree at most three with an absolute remainder $r$. The coefficient order is
$$
 1,s,t,s^2,st,t^2,s^3,s^2t,st^2,t^3,
 w,sw,tw,w^2,s^2w,stw,t^2w,sw^2,tw^2,w^3 .
$$
Let $A_i$ denote the sum of absolute coefficients of degree $i$ and $L(A)=r_A+\sum_i A_i$. The range is bounded by the constant coefficient plus and minus the remaining mass. In a product the omitted coefficient mass is bounded by
$$
 A_3(B_1+B_2+B_3)+A_2(B_2+B_3)+A_1 B_3 .
$$
The product radius adds $r_A L(B)+r_B L(A)$ and a rounding allowance. The term $r_A r_B$ is included twice. Multiplication explicitly lists every coefficient through degree three. Addition, scalar multiplication and division by a positive integer use coefficientwise operations.

### Binary arithmetic

The build assumes IEEE 754 binary64, round to nearest with gradual underflow, no fast math, fused contraction, excess precision or reassociation. See [the reproduction instructions](VERIFICATION.md). The rounding error of a basic operation is at most $u=2^{-53}$ times the absolute exact result plus $2^{-1074}$. Use $\epsilon=2^{-46}=128u$, $\eta=2^{-49}=16u$ and the positive floor near $10^{-260}$. The compiler flags and these allowances are part of the proof. The code does not rely on the accuracy of a library exponential.

* Degree sums and the radius and norm sums have fewer than 20 additions along any path. A subnormal sum of nonnegative binary64 numbers is exact. The factors $1+\epsilon$ and the floor in the radius give upper bounds. The two endpoint operations cost at most $3u$ times the enlarged norm plus negligible underflow. The $\eta$ term covers these errors.
* For a sum, scalar product or integer division the sum of the absolute rounding errors in the coefficients and initial radius is at most $2u$ times the computed mass plus $42\cdot2^{-1074}$. This uses relative error measured after each operation and allows cancellation. The extra $\eta$ times the enlarged mass and the floor cover this and the radius addition.
* For multiplication let $F=L(A),G=L(B)$. The retained coefficients have at most one multiplication and seven additions per path. Their combined rounding error is below $10uFG+300\cdot2^{-1074}$. In the nonnegative radius expression before the allowance, each expanded summand passes through fewer than 40 rounding factors, counting both input sums, product and subsequent additions. The ideal total before the allowance is at most $2FG$, so its loss is below $82uFG+300\cdot2^{-1074}$. Initial degree sums contain no subtractions. Possible absolute errors from subnormal products are only added thereafter. The allowance $\epsilon FG$ retains at least $126uFG$ up to subnormal errors. Together with the floor it covers the stated losses.
* To inflate an existing radius the code first scales it by $1+\epsilon$. Each analytic addition below has slack for its own rounding, including its addition to the enlarged radius. The floor handles subnormal losses.

### Reciprocal and exponentials

For a reciprocal take the computed point $d=1/A_0^{\rm signed}$ and form the model $S=1-dA$. If its norm $v<1/2$, then the error in $1+S+S^2+S^3$ is at most $2v^4$ before multiplication by $d$. We add $2.01v^4$. This argument works for the actual binary choice of $d$.

For a scalar exponential below $-50$ use $0\pm2\cdot10^{-22}$. Otherwise the argument is in $[-50,12]$. Divide by 64, use the degree-20 Taylor polynomial in Horner form, then square six times. With $a=25/32$ the absolute error before squaring is at most
$$
 2u(1+3a)e^a+e^a a^{21}/21!+10^{-300}.
$$
In fact the degree-$k$ term passes through at most $3k+1$ roundings. Summing the absolute exponential series bounds their effect, and each Horner stage scales preceding absolute errors by at most $a/j$. Division by 64 is exact except near underflow. Divide the bound by $e^{-a}$ for relative error. After 64 copies and 63 squaring factors the relative error is below $3\cdot10^{-13}$. This fits the radius $4\cdot10^{-12}$ times the computed result.

For a model the code can use monotonicity and a bound at the upper endpoint for a very negative or wide argument with upper endpoint below $-10$. Otherwise expand about the constant coefficient, requiring the remaining norm $v<1$. The cubic tail is bounded by $ev^4/24<.126v^4$. For $G=128(e^q-1)$ with $q=\gamma(x-y)$ use degree 12 directly, requiring norm below $.25$. The tail is at most $128 e^{.25}(.25)^{13}/13!<4\cdot10^{-16}$ and the code adds $10^{-15}$. The checks in [bounds.py](bounds.py) use rational bounds on the series.

## A normalized Taylor step

[step.hpp](step.hpp) chooses an affine step $h=h(s,t,w)$ so that nearby points can advance at slightly different rates. The choice uses an approximate projection on the velocity. Only the resulting binary coefficients matter. The guards enforce $0<h\le h_s<.5$, where $h_s$ is the model norm and $h_s>10^{-10}$. Hold this step fixed while the normalized reverse time $\theta$ runs from 0 to 1. Summed center times only control the work budget.

Let $a,b,c$ be respectively the series for the normalized time derivatives of $x,H,y$. Power coefficients have no extra factorial in their evaluation. The recurrences follow from
$$
 \begin{aligned}
 (1+mK)a&=h(K-H+mE),& b&=h(mH-1+lE),& c&=-hG,\\
 E_\theta&=Ea,& K_\theta&=Kc,&G_\theta&=\gamma(128+G)(a-c).
 \end{aligned}
$$
A state coefficient of index $n>0$ equals the corresponding velocity coefficient of index $n-1$ divided by $n$. In solving for $a_n$ only the constant term $1+mK_0$ is inverted. The model loop forms velocity coefficients 0 through 11 and sums the state through degree 12. For each coordinate the Lagrange remainder is bounded by a uniform upper bound on the absolute velocity coefficient of index 12 at **any** intermediate point divided by 13.

### Enclosing the step and bounding the omitted coefficient

Use $E,K,G,H,D$ temporarily for upper bounds on the initial $e^x,32768e^y,|g(x-y)|,|H|,|K-H+me^x|$. Until a first exit allow changes $.5,R,.5$ in the three state coordinates, with $R$ the stored positive number in the majorant. Then $e^x$ stays below $1.65E$ and changes by at most $.65E$. The initial force argument has magnitude below $.25$ and changes by at most $1/1250$. The force therefore changes by at most $128e^{.25+1/1250}/1250<.14$. Integrating the $y$ equation gives $|\Delta y|\le h_s(G+.14)$. Consequently $K$ changes by at most $dK=1.4Kh_s(G+.14)$, since $2(e^{.5}-1)<1.4$.

In exact arithmetic upper bounds on the initial velocity coefficients at any such point are
$$
 a_0=h_s(D+dK+R+.65mE),\quad
 b_0=h_s(1+m(H+R)+1.65E),\quad c_0=h_s(G+.14).
$$
The denominator is at least 1. The stored bounds must be below $.49,.99R,.49$ respectively, leaving the rounding slack established below. Integration now prevents a first exit. The real field is smooth on the closed box.

Initialize the positive auxiliary series at $1.65E,K+dK,G+.14$. Use the same convolution identities with plus signs, replacing $a-c$ by $a+c$, $h$ by $h_s$, $\gamma$ by $1/1250$ and $l$ by 1. For $a_n$ the convolution with the nonconstant part of $K$ is added in absolute value and division by $1+mK_0$ is dropped. Thus the scalar loop majorizes the absolute coefficients needed by Taylor's theorem.

In the positive scalar recurrence every individual initial expression, auxiliary row or velocity row (including its convolution) costs fewer than 200 rounding factors per path. Literal conversions are included. Each block on its computed inputs is bounded above in exact arithmetic by $\lambda=1+10^{-11}$ times its stored result. Relative losses are below $3\cdot10^{-14}$. The small floors on each row cover absolute errors below $10^{-300}$, since subnormal losses only enter sums, divisions or scaling by numbers at most 1, apart from initial products with factors bounded by $2\cdot10^9$. The quantity $R$ itself is chosen freely. Starting with weights $P_0=Q_0=1$ for velocity and auxiliary rows, valid exponents of $\lambda$ are
$$
 Q_n=1+\max_{0\le j<n}(Q_{n-1-j}+P_j),\quad
 P_n=1+\max\{Q_n,P_{n-1},\max_{0\le j<n}(P_j+Q_{n-j})\}.
$$
For $n\ge1$ these give $Q_n=4n-1,\ P_n=4n+1$. Thus $\lambda^{49}<1.000001$. This justifies both the first-exit margins and the final factor $1.01$ plus $10^{-150}$ in the remainder.

### Size and decision tests

For a coarse overflow bound take $F=\max(1,L)$ or its scalar analogue. A model product costs at most $3F_1F_2$, addition at most $1.001(F_1+F_2)$. The inverse used in the step has $F<20$ by the geometric polynomial with argument norm below $.5$ and point factor at most 2. Initial auxiliary and velocity magnitudes are bounded by $10^{10}$ by the guards and the initial majorant. With $C=10^{24}$ the velocity rows have $F\le10^{10}C^n$, and auxiliary rows for $n\ge1$ have $F\le10^{22} C^{n-1}$. Indeed auxiliary convolutions have at most 12 products of inputs whose magnitudes multiply to at most $2.01\cdot10^{20}C^{n-1}$ including a possible difference. The force convolution has the additional 128 term followed by multiplication by the exponent model of norm below $.001$. The nonconstant denominator convolution in the velocity calculation is below $4\cdot10^{33} C^{n-1}$ before its factor $m$ and the reciprocal, which together cost at most $60m$. These estimates fit the induction and leave all intermediate magnitudes below $10^{301}$. Before the loops, incoming state norms are checked below $10^{50}$, exponentials have explicit range tests and all reciprocals have a constant term above $.5$. Failure of an enclosure test always causes subdivision or a fatal depth failure.

All energy and initial inequalities are model comparisons with strict endpoints. In [barrier.hpp](barrier.hpp) the calls use certified one-sided bounds. When the target level has not already been reached, the computed test uses $20.1$ and $401$ in place of $20$ and $400$ in (5). The case $y_L\ge b$ uses exact comparison. Otherwise $a>0$ and $H_L\le128$ by the preceding test or the boundary rectangle. A successful clipped-gap test implies the true gap exceeds 20. The clipping at 160 cannot amplify relative error, so the squared gap error is below $10^{-9}$. Success requires $a<256$, since otherwise even with $H_L=128$ the positive part exceeds 140 and the right side exceeds 800000, well beyond the maximal squared gap. For $0\le H_L\le128$, $a<256$ bounds the absolute error in the positive part by $10^{-12}$ including literal conversions and cancellation. The right side then has error below $10^{-7}$. For $H_L<0$ the terms inside the positive part have the same sign. With fewer than 20 relative factors and the computed right side below 25601, the same absolute bound applies. Possible subnormal losses remain negligible even under scaling by $10^{50}$. This proves the implication to (5). Tests of $M,H$ and the target levels use certified one-sided bounds and exactly representable thresholds.
