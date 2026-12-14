# Validating the interval calculation

This is the computational part of the [proof](EXTENSION.md). The analytic comparisons are necessary conditions on entire trajectories. It suffices to violate one such condition at one time, which may depend on the initial state and the exponent. Verification uses the source and the full computation. The printed counts and digests summarize that computation.

## 1. Closed domains and exact subdivision

The third coordinate is $q=131328\gamma$. Panel indices 0 to 8 cover consecutive pairs in the ordered list
$$
 1,\ 1.375,\ 1.875,\ 2.625,\ 3.625,\ 4.875,\ 6.5,\ 8,\ 10,\ 13.25 .
$$
Each panel is crossed with every row below. All intervals include both endpoints.

| Root indices | First coordinate | Second coordinate |
|---|---|---|
| 0 to 6, maxima | Consecutive intervals from $-4.25,-1,2,3,4,6,7.5,9$ | $[-18,-5.5]$ |
| 7 to 9, contacts | $[-1848,-18]$ | Consecutive intervals from $-52,-5,10,128$ |

On each box use three fixed variables in $[-1,1]$. Each coordinate is its center plus the corresponding variable times the radius. On the maximum surface the program forms the model for $H=32768e^y+me^x$. On the contact surface the variables describe $x=A,H=B$ and $y=-18$. The exponent is the model for $q$ divided by 131328, including an error radius for that division. The same variables persist through every convolution and comparison, including those involving the initial coordinates.

The initial centers and radii are multiples of $2^{-4}$. After at most 38 bisections the centers, radii and endpoints have denominator dividing $2^{42}$ and magnitude at most 1848. Since $1848\cdot 2^{42}<2^{53}$, the bisections and endpoint formation in [cover.cpp](cover.cpp) are exact. A failed guard or inconclusive trajectory calls for subdivision, with both closed halves visited. Failure at depth 38, over $10^8$ step attempts in a root, or an incorrect weight is fatal. A successful leaf at depth $d$ contributes $2^{38-d}$ of $2^{38}$ required units. The counts fit in 64 bits. The effort cutoffs, model spread and trial time control subdivision only.

Each run returns a line of counts and a preorder tree. Digits 0, 1, 2 specify a midpoint split by coordinate, lower child first. Letters A through J encode terminal reasons 1 through 10. The [replay program](verify.py) reconstructs all closed children in integer units of $2^{-42}$. It checks both faces at each split, stack exhaustion, maximum depth, admissible codes, weights, exact volumes, totals and the digest of each tree against [cover.txt](cover.txt). The two domains are counted separately. Their total volume in starting coordinates with scaled exponent is
$$
 (13.25-1)(13.25\cdot12.5+1830\cdot180)=129189725/32.
$$
Only maximum leaves with upper $x\le3$ can use code 10. No inference about a leaf follows from geometry alone.

## 2. Arithmetic and model propagation

Use IEEE 754 binary64 with round-to-nearest, ties to even, gradual underflow, no fused contraction, no excess precision, no reassociation and no fast math. The cubic operations, reciprocal and exponential enclosures and their rounding proofs are those of [the original arithmetic note](../first-loss/ARITHMETIC.md). The verifier checks [14 earlier inputs](inputs.sha256) from [07d4baa](https://github.com/bdolan02/reduced-prion-stability/commit/07d4baa5b54bc34b2058fdb3e3eab284ad21df27). It changes precisely the two occurrences of 40000 in [peak.hpp](../first-loss/peak.hpp) to 131328 in a fresh build copy. They specify the divisor and its accompanying comment. The [energy comparison](../first-loss/exit_check.hpp) is unchanged. Both integers are exactly representable. No arithmetic estimate depends on a binary approximation to $1/131328$.

A model is a polynomial of total degree at most 3 in the three normalized variables plus an absolute remainder. The sum of the absolute nonconstant coefficients and the radius bounds deviation from its constant term. In products, coefficients of degree above 3 enter the error bound, with additional terms for both input remainders and arithmetic error. A scalar exponential uses a degree-20 Horner polynomial after division by 64 and six squarings on $[-50,12)$, with radius $4\cdot10^{-12}$ times the computed value plus a floor. A smaller input uses $0\pm2\cdot10^{-22}$. Wide negative intervals may use the exponential at an upper endpoint as the whole radius. Otherwise the model expansion requires nonconstant mass including error below 1. The force $G$ uses a degree-12 series in an argument of norm below $.25$. The [scalar script](bounds.py) rechecks the relevant exponential constants by positive series with geometric upper tails and by reciprocal bounds on negative arguments.

For each point of a box the binary coefficients of an affine time step $h$ define its exact value. We require a strictly positive lower endpoint and a model norm $10^{-10}<h_s<4$. On normalized reverse time $0\le\theta\le1$, $ds/d\theta=h$ is fixed for that point. Use $a,b,c$ for the respective derivatives of $x,H,y$. The identities used by [advance.hpp](advance.hpp) are
$$
 (1+mK)a=h(K-H+mE),\qquad b=h(mH-1+lE),\qquad c=-hG,
$$
$$
 E_\theta=Ea,\qquad K_\theta=Kc,\qquad
 G_\theta=\gamma(128+G)(a-c).
$$
A coefficient of index $i$ is the derivative of order $i$ divided by $i!$. The state coefficient of positive index $i$ is the velocity coefficient of index $i-1$ divided by $i$. The products above use ordinary convolution. Only the constant coefficient in time of $1+mK$ is inverted, by a residual series with norm guard below $1/2$. The program obtains velocity coefficients 0 through 11, giving degree 12 for the state. The order-13 remainder is bounded by an absolute bound for velocity coefficient 12 at **every** intermediate point, divided by 13.

## 3. A variable enclosure for each step

Use the initial model norms $E_0,K_0,G_0,H_0,N_0$ for $E,K,|G|,|H|,|K-H+mE|$. Each must be less than $10^9$. Allow respective changes $r,R,.5$ in $x,H,y$, where $R$ is a chosen positive stored number. The first applicable row gives an upper bound $P$ both for $e^x$ and for its absolute change. In a deep row use the initial upper endpoint of $x$ plus $r$. The true starting exponential may be much smaller than its numerical upper enclosure. The new bound applies directly to the real exponential anywhere in this proposed tube.

| Upper endpoint of $x$ at most | $r$ | $P$ |
|---|---:|---:|
| $-166$ | 84 | $10^{-35}$ |
| $-94$ | 38 | $10^{-24}$ |
| $-50$ | 17 | $5\cdot10^{-15}$ |
| $-27$ | 9 | $2\cdot10^{-8}$ |
| $-15$ | 5 | $5\cdot10^{-5}$ |
| $-7$ | 3 | $.019$ |
| Otherwise | $.5$ | $1.65E_0$ |

Use $a_+$ from the upper exponent endpoint. The force argument initially has absolute value below $.25$. Its change is bounded by $a_+(r+.5)$. Since $128 e^{.25+.000102\cdot84.5}<170$, the force changes by at most $I=170a_+(r+.5)$. Integrating the $y$ equation and using $2(e^{.5}-1)<1.4$ gives $|\Delta K|\le k_*=1.4K_0 h_s(G_0+I)$. Thus the following bound the absolute velocities before any first exit.
$$
 A_0=h_s(N_0+k_*+R+mP),\quad
 B_0=h_s(1+m(H_0+R)+P),\quad C_0=h_s(G_0+I).
$$
The program checks stored $A_0<.99r$, $B_0<.99R$ and $C_0<.49$. The error allowances below preserve strict comparison with $r,R,.5$. Integration prevents first exit, and the real field is smooth on the closed tube.

The scalar auxiliary rows begin with $P,K_0+k_*,G_0+I$ as absolute bounds at any intermediate point. Denote these series by $e_i,k_i,u_i$ respectively, with the index here indicating the power coefficient. For $i\ge1$ the new bounds are
$$
 \begin{aligned}
 e_i&=\frac1i\sum_{j<i}e_{i-1-j}A_j,\qquad
 k_i=\frac1i\sum_{j<i}k_{i-1-j}C_j,\\
 u_i&=\frac{a_+}i\sum_{j<i}(A_j+C_j)
                  (u_{i-1-j}+128\,\mathbf1_{j=i-1}),\\
 A_i&=h_s(k_i+B_{i-1}/i+me_i)+m\sum_{j<i}A_j k_{i-j},\\
 B_i&=h_s(mB_{i-1}/i+e_i),\qquad C_i=h_s u_i .
 \end{aligned}
$$
These recurrences follow by dropping the denominator $1+mK\ge1$, using $l\le1$ and replacing differences by sums. The step may be halved and checked again until the supplied remainders are small. No step is used without all guards on its final size.

### Rounding and size control

The positive recurrence uses the same error argument as [the earlier validation](../first-loss/ARITHMETIC.md). Write $\lambda=1+10^{-11}$. Each initial expression, auxiliary row or velocity row, including the entire convolution within a row, has fewer than 200 rounding factors per path. Counting literal conversions, the sum of relative losses in one such block is below $3\cdot10^{-14}$. All these expressions are nonnegative. Bound the exact block on the stored inputs by $\lambda$ times the stored result. Floors near $10^{-260}$ cover absolute subnormal losses. In the initial expressions such errors can be amplified by at most a constant times $10^{10}$, and within a later row they enter additions, division, scaling by at most 4 or multiplication by the small exponent. The unpadded initial force bound exceeds $.001$ since $a_+>7\cdot10^{-6}$. The stored $R$ is a free choice and is used consistently.

With loss exponents $P_0=Q_0=1$ for initial velocity and auxiliary rows, valid powers of $\lambda$ are given by
$$
 Q_i=1+\max_{j<i}(Q_{i-1-j}+P_j),\qquad
 P_i=1+\max\{Q_i,P_{i-1},\max_{j<i}(P_j+Q_{i-j})\}.
$$
They account for both factors of each product. The greatest through row 12 is 49, so the accumulated factor is below $1.000001$. This covers the first-exit comparisons, including rounding the guards, and the final remainder allowances of 1.01 times the stored velocity bounds divided by 13 plus $10^{-150}$.

To exclude overflow, incoming model norms are below $10^{50}$, exponential and reciprocal operations have the stated guards, and the step and initial norm bounds apply before the coefficient loops. The heuristic projection uses a denominator at least 1. The initial scalar rows are smaller than $10^{23}$ even before first-exit guards. The initial model velocity masses are below $10^{13}$, since the guarded reciprocal has mass below 20. Every later completed row is checked below $10^{32}$ in the scalar routine and $10^{34}$ in the model routine. Using masses enlarged to at least one, a model product costs at most three times the product and addition at most 1.001 times the sum. Thus even before checking a new row its auxiliary convolutions are below $10^{75}$, and intermediate velocity expressions including the denominator convolution and reciprocal are below $10^{120}$. The trial state in the energy inequality has degree at most five with an incoming bound $10^{50}$ and an initial reciprocal of bounded mass, keeping intermediate magnitudes below $10^{280}$. The elementary comparisons below use magnitudes below $10^4$ for the projected state values after the immediate height checks. No numerical value from a failed guard is a reason for exclusion.

## 4. Dynamic comparisons

The primary [tests](dynamic.hpp) choose levels at each box or state. No mathematical inference uses the assumed accuracy of the library logarithm or square root. The binary proposals must pass the following checks. For nonnegative arithmetic, down means one binary64 neighbor towards zero, up means one towards positive infinity, after rounding to nearest. A zero lower bound stays zero. The positively signed differences are checked by comparing the operands. This gives one-sided bounds even at underflow. Products by powers of two below are exact at the indicated scales.

**Maximum.** At a maximum start use the smaller of 8.53125 and the exact upper endpoint, raised to at least 2 for the comparisons. Code 10 uses the bound before that last change. At a contact the model upper bound $U_0$ on $Z_0$ uses the polynomial of [Section 5](EXTENSION.md). Starting from $M\le z=8.53125$, we have $e^M\le U_0+1+z$. To replace $z$ by a smaller proposal $b\ge2$ the lower enclosure of $e^b$ must exceed this right side rounded up after both additions. Thus $M<b$. The calculation can stop with any of these valid upper bounds $M_0$.

**Heights.** For $c$ and $t$ in (4) use the code's ceiling and the downward value of $c+5.545-10^{-7}$. The buffer exceeds the absolute rounding and conversion errors, each below $10^{-14}$. The checks give $0<t<.24$ and $t<c+\log256$. Their right side rounds upwards and uses binary constants strictly larger than 2.06 and $5.55>\log257$. The left square rounds down. Thus the accepted $c$ satisfies (4). To bound negative $X$, round $M_0$ up to $2+i/2$. For each program row $i$ the [exact script](bounds.py) checks
$$
 \sum_{j=2}^{64}\frac{128^2}{j}(L/128)^j
   >\min\{5028,\max(f(-4.25),f(2+i/2))\}.
$$
The positive series on the left is below $\Phi(-L)$. Both last rows use $L=76$. Convexity and (3) establish the claimed bound for all $M$ in that row or below.

**Reaching a level.** In (5) the starting gap $d_0=y_L-x_U$ and the positive operations forming its cubic lower bound round down. An early refusal can only omit this test. A proposed upper bound $p$ for $\log(1+256e^Y)$ must have $0<p<1$ and a lower enclosure of $e^p$ above the upper enclosure of $1+256e^Y$. Otherwise use $105/128$, proved sufficient for $Y\le-5.3125$. The remaining products and sums on the right round up. Here $z=L/128$ and $1-z$ are exact dyadics.

**Speed.** Use $h$ equal to an upper endpoint of $H$ and require $h\le126$. Only $-20\le b<Y<c$ is considered. Check $k>h$ first. Use lower bounds for $k-h$ and $Y-b$ and upper bounds for $D_b$ and $M_0-b$. After squaring, the first comparison uses an upper bound for $2le^{M_0}$ on the right and the second a lower bound for it on the left. In the latter comparison the constant stored as 1.3901 is strictly above 1.39. The final strict comparisons imply (6). A sentinel value indicating failure can never act as a target.

The direct energy and extremum comparisons are strict endpoint tests of correlated cubic models, except for exact dyadic coordinate cutoffs and inequalities known to be strict on the invariant set. Every code is justified in [Section 5](EXTENSION.md). The alternative [time variable calculation](rescaled/README.md) supplies a second implementation with its own error bounds and subdivision.
