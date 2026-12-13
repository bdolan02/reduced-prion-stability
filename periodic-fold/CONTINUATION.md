# A connected pair of periodic branches

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematics with OpenAI Codex (GPT-6)

Fix $\lambda=\mu=M_p=1$, $\delta=1/16384$, $\tau=1/8192$, $\omega=512$, $p=0$ in [Gabriel's reduced equations](https://arxiv.org/abs/1406.1807). The periodic example and the scaled coordinates are due to [Taprooted](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453).

**Theorem.** Let $\gamma_f$ be the [certified fold](PROOF.md). For **every**
$$
 \gamma_f < \gamma\le 1/640
$$
there are at least two distinct positive periodic solutions up to time shift. One is orbitally asymptotically stable and the other is a saddle. Both are hyperbolic. These branches join at the fold, where there is a positive periodic solution with a simple transverse multiplier $+1$. They lie on a single smooth curve of marked periodic solutions with exactly one turning point on the portion between the two certified endpoints at $1/640$. The attracting orbit there agrees with the [earlier uniform-tube orbit](ROW00.md).

The equilibrium is locally asymptotically stable for every positive $\gamma$. Thus global attraction fails everywhere on $[\gamma_f,1/640]$. Combine the [first-loss theorem](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/witness-line/TRANSITION.md) with the [new energy bound](ENERGY.md) to get
$$
 \boxed{1/131328 < \gamma_*\le\gamma_f<0.000828765891437608503155.}
$$
The lower inequality is strict because the least failing parameter exists and attraction holds at the lower endpoint. The upper inequality permits equality with the fold. A different family of periodic solutions or a different compact invariant set could cause an earlier loss. This proof gives neither a global classification of invariant sets nor biological observations.

## 1. Three parameterizations

Use $q=(H_0,y_0,L,r)$, $r=6400\gamma$, the section $x=-1,H<0$, and the fixed-time equation $G(q)=0$ from [PROOF.md](PROOF.md). All facts about orbits refer to the unique marked crossing during one circuit. The [data](segments.txt) give the following three groups.

| Group | Independent coordinate | Closed range | Segments | Unknowns |
|---|---|---:|---:|---|
| stable | $r$ | $[6,10]$ | 45 | $H_0,y_0,L$ |
| saddle | $r$ | $[5.5,10]$ | 66 | $H_0,y_0,L$ |
| turn | $H_0$ | $[-4.86,-3.72]$ | 63 | $y_0,L,r$ |

Each row after its label gives four polynomials in order of $q$, each with seven integer coefficients in ascending powers divided by $10^{15}$. Write $\bar q(s)$ for this vector on $-1\le s\le1$. The independent coordinate is affine and strictly increasing. At each $s$, keep that coordinate fixed and take the closed maximum-norm cube of radius $\rho$ about the other three entries. Use $\rho=10^{-7}$ except on the turn rows contained in $[-4.18,-3.92]$, where $\rho=10^{-8}$.

The [checker](chain.cpp) verifies the following statements.

* Within a group every adjacent pair has identical endpoint vectors, checked as integers. The independent coordinate runs between the specified endpoints.
* On every segment, the shooting residual along $\bar q(s)$ and the three-column derivative in the free variables throughout the cubes satisfy the row contraction test of [PROOF.md](PROOF.md), with a common preconditioner for that whole segment. The largest row bound over all segments is below $0.934$. Positivity, orientation and single marked crossing are checked as in that proof. See the [full output](chain.txt).
* In the stable group, the point boxes for [left](seeds/left.txt), [stable](seeds/stable.txt) and [start](seeds/start.txt) are contained in the corresponding cubes at $r=6,8,10$. In the saddle group, the boxes for [right](seeds/right.txt), [saddle](seeds/saddle.txt) and [return](seeds/return.txt) are contained at $r=5.5,8,10$. In the turn group, the boxes for left, [fold](seeds/fold.txt) and right are contained at their respective $H_0$ values. For the last test, invert the affine independent coordinate on the whole $H_0$ interval of each point box and check the three other coordinates by interval Horner evaluation. The two additional point tests at $6$ and $5.5$ use exactly the regular-cycle method of [PROOF.md](PROOF.md). See [all seven tests](point.txt).

For each fixed $s$ the contraction gives a unique zero in the cube, strictly interior in the free variables. The implicit function theorem applies since the free derivative is nonsingular. The solutions vary smoothly locally, including across seams, since at each seam the smaller cube is contained in the larger cube with the same center. At the changes of parameterization both groups contain the same proven point solution. Each group parametrizes all nearby zeros there by the implicit function theorem. This identifies a single curve, using just the portion of the turn group from left to right. The fold box lies strictly between these two boxes in $H_0$. Its certified point belongs to the curve.

## 2. Turning and stability

Write the four columns of $G'$ as $a,b,c,d$, $D=\det[a,b,c]$, $B_0=\det[b,c,d]$ and $R=(G,D)$ as in the point proof. The turn group has $B_0<0$ throughout. The identities
$$
 \frac{dr}{dH_0}=-D/B_0,\qquad
 \frac{dD}{dH_0}=-\det R'/B_0
$$
hold along the entire graph, by the column replacement used in the point proof. For $H_0\le-4.08$ the checker gives $D<0$, and for $H_0\ge-4.02$ it gives $D>0$ on the outer segments. On the three segments between these cutoffs it gives $1.41<\det R'<3.13$. Therefore $D$ increases strictly there and vanishes exactly once. That zero is the independently located fold with $H_0\in(-4.05,-4.04)$. The left and right junctions have $H_0$ in $(-4.85,-4.84)$ and $(-3.73,-3.72)$ respectively, from their seeds and radii.

For $P$ the two-dimensional return derivative let $p(z)=z^2-\operatorname{tr}(P)z+\det P$. The checks give $\det P<1$ and $p(-1)>0$ everywhere. Also $p(1)>0$ on the stable group and $p(1)<0$ on the saddle group. On the turn graph $p(1)=D/c_x$ with $c_x<0$, giving the same respective signs before and after the fold. If $p(1)>0$, complex conjugate roots have squared modulus $\det P<1$, and real roots must both be in $(-1,1)$ by the two endpoint signs and the determinant bound. If $p(1)<0$, one real root is in $(-1,1)$ and one exceeds $1$. Thus the designated solutions are hyperbolic with the stated types. For each parameter above the fold in the stated range the two orbits are distinct by stability type.

Starting with the stable endpoint at $r=10$, the curve runs to $6$, then in increasing $H_0$ to the fold with strictly decreasing $r$. It continues in increasing $H_0$ from the fold to the right junction at $r=5.5$ with strictly increasing $r$, and then follows the saddle group to $10$. This proves the stated coverage and excludes further turns **on this path**. It also rules out repetition of a marked orbit on the path, since $r$ is strictly monotone on either side and the two sides have different stability.

## 3. Enclosing the whole parameter interval

The calculation in [models.hpp](models.hpp) uses Taylor models in $s$ to retain dependence between the coordinates. A model represents
$$
 \left|f(s)-2^{-80}\sum_{i=0}^6 c_i s^i\right|\le2^{-80}e,\qquad |s|\le1,
$$
where the $c_i$ are signed integers and $e\ge0$. Its range is obtained by keeping the constant term and adding a symmetric error for the remaining absolute coefficients and $e$. Converting from an interval rounds outwards. Converting the input polynomial adds all coefficient rounding errors to $e$. Enlarging a free variable adds a symmetric interval containing $[-\rho,\rho]$.

Addition and negation act directly. Division by a positive integer rounds coefficients toward zero and adds eight grid units to the truncated error quotient for seven coefficients and the error itself. For a product, write $N_a,N_b$ for the sums of absolute coefficients in integer units. Each coefficient product divided by $2^{80}$ is rounded down. Keep terms through degree six, sum the absolute rounded products above that degree into the error, and add 49 grid units for all products. The input errors cost at most
$$
 2^{-80}[e_a(N_b+e_b)+N_a e_b]
$$
in integer units. Each of the two terms is rounded down with one unit added. This works even for arbitrary dependencies of the errors on $s$.

For $1/b$, let $t$ enclose the reciprocal of its constant coefficient in real units. Check $|1-bt|\le1/16$ by the model norm. Use $t\sum_{j=0}^{20}(1-bt)^j$, with one grid unit added to the error of the sum before multiplication by $t$, since $(1/16)^{21}(16/15)<2^{-80}$. For an exponential split off the constant and check that the remaining variation is at most $1/2$. Enclose the exponential of the constant with [interval.hpp](interval.hpp), use degree 21 for the varying part and add one grid unit before multiplying, since $2(1/2)^{22}/22!<2^{-80}$.

Model operations check $N+e<2^{99}$. To multiply signed inputs $a,b$ of this size, split $a=2^{40}A+a_l$, $b=2^{40}B+b_l$ with $0\le a_l,b_l<2^{40}$. The exact floor of $ab/2^{80}$ is
$$
 AB+\left\lfloor (a_l B+b_l A+\lfloor a_l b_l/2^{40}\rfloor)/2^{40}\right\rfloor.
$$
C++20 signed right shifts implement these floors. The high parts have magnitude at most $2^{59}$. Cross terms fit below $2^{101}$ in magnitude and the whole product below $2^{119}$. The sum of absolute rounded coefficient products is at most $2^{-80}N_a N_b+49$ and the analogous error products fit the same signed 128-bit storage. Even 51 terms individually bounded by $2^{119}$ fit. Additions and conversions have the same input checks or smaller elementary bounds. Integer endpoint sums use seven terms of magnitude at most $50\cdot10^{15}$.

## 4. Time integration

Use the same flow recurrences, derivative rules and panel inclusion as for the point proof. There are 175 time panels per circuit. For each panel, the degree 18 sum is computed with parameter models, including the dependence of the panel length $L/175$ on $s$. The order 19 coefficient is enclosed on the full real interval panel box including all needed derivatives and added as an interval error. This is the same componentwise Taylor theorem, pointwise for every allowed parameter. No sampling assumption on $s$ is made. The models for partial derivatives propagate sensitivities at fixed time. The separate $L$ column comes from the endpoint velocity.

The center run needs only the values and encloses $G(\bar q(s))$ after subtracting the initial data as models. The enlarged run encloses the free derivative matrix. For the turn group, compute $D,B_0$ and, on the central three segments, $\det R'$ with the parameter dependence retained through the determinant calculation. The endpoints of the resulting intervals give the sign checks in Section 2. The solver used to propose the polynomials is absent from the proof checks. See [reproduction instructions](VERIFICATION.md).
