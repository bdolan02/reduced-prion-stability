# What the interval checks prove

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

The [mathematical argument](README.md) uses fixed-time shooting in the scaled coordinates of [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) for [Gabriel's equations](https://arxiv.org/abs/1406.1807). Here we specify the finite certificates. The search that generated predictors is outside the proof. Each predictor is treated as an arbitrary rational input. All acceptance tests use integers and outward enclosures.

## 1. Two independent variables and four free unknowns

The [jets](jets.hpp) use the input order $(H_0,y_0,L,s,r)$ with $s=640p$, $r=6400\gamma$. The time variable in the flow is $\sigma$. The independent parameters of a polynomial model and the initial-data derivatives carried by a jet are separate. In particular a model may vary along an entire arc of trial shots while the jet entries give partial derivatives at each shot.

For the arc the independent parameter is $u\in[-1,1]$ with $r$ affine in $u$. The free coordinates are $(H_0,y_0,L,s)$. For a [surface tile](surface/README.md) the independent parameters are $(u,v)\in[-1,1]^2$ with $(r,H_0)$ affine. The free coordinates are $(y_0,L,s)$. A free cube is a closed maximum-norm ball centered at the corresponding predictor value for each independent parameter.

The initial state is $(-1,H_0,y_0)$. At fixed time the implementation carries the following entries.

| Mode | Entries |
|---:|---|
| 0 | value |
| 2 | value and first derivatives in $H_0,y_0$ |
| 3 | value and first derivatives in $H_0,y_0,s$ |
| 4 | value and first derivatives in $H_0,y_0,s,r$, then ten symmetric second derivatives |

An order-two entry is the true derivative, including both product terms on the diagonal. For zero-based indices $i\le j$ of the four state and parameter directions, the position is $5+j(j+1)/2+i$. The initial parameter derivatives of $p,\gamma$ are $1/640,1/6400$ respectively. The elementary product, exponential and reciprocal rules follow by differentiating $xy$, $e^x$ and $x(1/x)=1$ twice.

Integrate to $L$ using the value of the time step, with **no jet derivative of $L$**. The time column of $G'$ at the end is the vector field $F$. The time mixed second derivatives are the first derivatives of the final field and $G_{LL}=F_zF$. The latter is evaluated by seeding one derivative with the vector field and making the parameters constant in that direction. Subtraction of the initial state contributes to $G$ and its first derivatives only. Finally $D=\det[G_H,G_y,G_L]$ is differentiated by replacing one column at a time, so only second derivatives of $G$ are needed.

## 2. The time integrator

On each panel take a normalized time $t\in[0,1]$ and $d=L/N$ for $N$ panels. Write $E=e^x$, $K=32768e^{y+p(x-y)}$, $W=e^{\gamma(x-y)}$, and use $X,Y$ for the derivatives of $x,y$ with respect to $t$. The recurrence in [step](jets.hpp) uses ordinary power-series coefficients of

$$
\begin{aligned}
 (1+mK)X&=d(H-mE-K), &Y&=128d(W-1),\\
 \partial_t H&=d(1-mH-E+E/16384),\\
 \partial_t E&=EX,&
 \partial_t K&=K(Y+p(X-Y)),&
 \partial_t W&=W\gamma(X-Y).
\end{aligned}
$$

At order $i$, move the $K_j X_{i-j}$ terms for $1\le j\le i$ to the right side of the first equation and divide by $1+mK_0$. The coefficients of the three exponential derivatives use convolution. Divide each derivative coefficient by $i+1$ to get the next state or exponential coefficient. The formulas act on entire jets, with fixed parameter entries in time.

The [enclosure code](enclose.hpp) first obtains an interval box for all jet components on a panel. Given the initial enclosure $A$ and upper bound $d_+$ on the step, it requires

$$
 A+[0,d_+]F_{\rm jet}(B)\ \subset\ \operatorname{int} B .
$$

This is a strict test on every component with the parameter ranges included. A first exit would contradict this inclusion by integration. Local existence and continuation hold because the field is smooth on a neighborhood of the compact box. Padding and iteration propose boxes only. A missed inclusion, invalid exponential range or failed reciprocal aborts the check.

For order $n$ the new enclosure is the sum through order $n-1$ from the initial model, plus the interval degree-$n$ coefficient evaluated over the whole box with the entire step range. Taylor's theorem component by component justifies the remainder at time one. The derivative of order $n$ divided by $n!$ at an intermediate state is exactly the coefficient for a series based at that state, by autonomy. The same argument covers the variational equations. At each panel boundary the state and jet enclosure is carried forward. Exponential values are recomputed.

The state checks are $-32<x<4$, $-12<H<12$, $-30<y<0$. The first panel lies in $H<0$. There is an initial block with $H<0$, then a middle block excluding simultaneous $x=-1,H\le0$, and a final block entirely in $H<0$. The code ends the initial block at the first panel whose upper $H$ bound is nonnegative. It begins the final block at the first possible marked crossing from then on and requires that panel and every subsequent one to have strictly negative upper $H$ bound. Both changes of block are required. Since $x'<0$ for $H<0$, a closed shot has only its initial and final marks. This proves transversality and least period for the exact solutions selected by the other tests.

## 3. Arithmetic

The [six pinned inputs](prior.sha256) include two earlier seeds and the four headers of the previous periodic-fold calculation. The current integration uses the new field and jets above. The earlier headers supply the interval and polynomial scalar operations, printing and checks. The [build driver](verify.py) copies the headers to an empty temporary directory. For the one-variable continuation only, it replaces the polynomial degree constant 6 by 10 in that copy.

### Fixed-grid intervals

[interval.hpp](../periodic-fold/interval.hpp) stores integer endpoints with common denominator $2^{224}$ using GMP. Integer floor and ceiling division give outward bounds for products, quotients and decimal inputs. Reciprocation requires exclusion of zero. Exponentiation is monotone. For each endpoint in $[-32,32]$ the degree-60 exponential series at one sixty-fourth of the input has absolute tail bounded by

$$
 2(1/2)^{61}/61!<2^{-256}.
$$

The implementation adds one interval unit in either direction and squares six times. Reported interval endpoints in decimal are rounded outwards by integer arithmetic.

### Parameter models

In [models.hpp](../periodic-fold/models.hpp) and [bivar.hpp](surface/bivar.hpp) the meaning is a polynomial in the independent variables plus a uniform signed error of magnitude at most $e$, with coefficients and error on the grid $2^{-80}$. The sum of absolute coefficients bounds the polynomial on the unit interval or square. To bound its range keep the constant term and add and subtract all other absolute coefficients and the error. For the bivariate case index $d(d+1)/2+j$ stores the coefficient of $u^{d-j}v^j$.

Addition and subtraction are exact on the grid with errors added. For multiplication, retain the convolution through the working degree. Bound omitted monomials by absolute values, charge one grid unit per retained scalar product rounded down, and include

$$
 e_A(\|B\|_1+e_B)+e_B\|A\|_1
$$

in real units. The one-variable implementation charges for all pairs and uses the absolute values of the rounded omitted terms. The two-variable implementation instead groups terms by total degree. For each degree $d$ in $A$ it charges its absolute mass times the mass above degree $K-d$ in $B$, rounded up by an extra unit. There are $\binom{K+4}4$ retained pairs. Two further units cover the two rounded error products. Division by a positive integer rounds coefficients towards zero and charges for every coefficient and the error bound. Truncation of a bivariate model from degree ten to eight adds all omitted absolute coefficients to its error.

Write $b=2^{40}$ temporarily. For signed integers $a=Ab+a_0$, $c=Cb+c_0$ with low parts in $[0,b)$, the scalar product is computed as

$$
 \left\lfloor ac/b^2\right\rfloor
 =AC+\left\lfloor(a_0 C+c_0 A+\lfloor a_0c_0/b\rfloor)/b\right\rfloor .
$$

The build uses C++20 arithmetic right shift and a signed 128-bit integer type. The model guard enforces absolute coefficient sum plus error below $2^{99}$ before use as a factor. Each high part has absolute value at most $2^{59}$, so the high product is at most $2^{118}$ and the middle sum has magnitude below $2^{101}$. Even a sum of absolute retained and omitted products is bounded by the product of the norms divided by $2^{80}$ plus the rounding counts. This uses the norm of the whole vector, not the maximum entry multiplied by the number of pairs. Thus the product accumulation and the error terms together are below $2^{119}$ before the next guard. Additions, midpoint conversion, face restriction and sign changes fit as well. The input bounds, 64-bit long checks and guards precede uses where the range matters. Intermediate integer intervals outside the polynomial arithmetic use arbitrary precision.

For a reciprocal, take a model $t$ enclosing the reciprocal of the constant coefficient, require the norm plus error of $\Delta=1-bt$ to be at most $1/16$ in real units, and evaluate $t\sum_{i=0}^{20}\Delta^i$. The geometric tail inside the sum is below $2^{-80}$ and is charged before multiplication by $t$. For an exponential, split off the constant and require norm plus error of the remainder at most $1/2$. Use degree 21 and charge one unit for the tail since $2(1/2)^{22}/22!<2^{-80}$. These checks include rounding and propagation of the prior errors.

## 4. Point tests

[anchors.cpp](anchors.cpp) uses 320 panels, order 42 and mode 4 on both the rational center and the full cube. The fifth equation in [special.hpp](special.hpp) is one of $s=0$, $r=10$, $B_r=0$, $s=s_0$, or $r B_r+s B_s=0$. Here $s_0=640p_0$ is supplied as the interval from the earlier endpoint test. The separate [power test](POWER.md) explains the last equation.

Let $F$ now denote the five residuals. Outward Gaussian elimination on a midpoint matrix encloses a fixed preconditioner $C$. At center $c$ and radius $\rho$ the test is, row by row,

$$
 |(CF(c))_i|/\rho+\sum_j\sup |(I-CF'(\mathrm{cube}))_{ij}|<1 .
$$

The map $q\mapsto q-CF(q)$ is a strict contraction into the cube. The norm bound also makes $CF'$ invertible, so $C$ is nonsingular and a fixed point is a zero. For the second crossing at $s_0$ the same bounds work for every value of the uncertain level. Cubes at the original two endpoints, the maximum and the maximum of $p/\gamma$ have radius $10^{-26}$. The other point at height $s_0$ and the right endpoint use $10^{-22}$. A coordinate known by an exact defining equation is replaced only after the test passes.

## 5. Parameterized tests

The matrix at the predictor and a point matrix elsewhere need not have invertible averages merely because each is invertible. For a bound on an actual mean matrix, fix the independent parameter(s). Every entry of the derivative across the free cube lies in the entry's polynomial value plus a uniform interval. This interval is convex. The average of that entry on **any** chord at the same parameter therefore belongs to exactly the same enclosure. Polynomial arithmetic applied to these entry models bounds the determinant of every mean matrix, and the determinants with one column replaced by the center residual. Cramer's rule gives the correction used by the [existence and uniqueness argument](README.md#3-continuation-joins-and-uniqueness-in-the-verified-neighborhoods). The center residual is computed separately from the cube derivative.

### One-dimensional continuation

A [row](curve.txt) has endpoints $a,b$ in units $10^{-4}$ of $r$ and four groups of seven coefficients with common denominator $10^{17}$ in ascending powers of $u$. Thus $r=(a+b+(b-a)u)/20000$. Groups are $H_0,y_0,L,s$. The [extension](descending.txt) uses the same format.

| Portion | Rows | Panels | Order | Working degree | Free radius |
|---|---:|---:|---:|---:|---:|
| $5.3\le r\le10$ | 48 | 184 | 24 | 10 | $8\cdot10^{-11}$ |
| $10\le r\le13.7$ | 37 | 192 | 25 | 10 | $4\cdot10^{-10}$ |

The center uses mode 2 to compute $G,D$. The free cube uses mode 4 for all derivatives. [curve.cpp](curve.cpp) checks the correction, both fold signs, the transverse multiplier, the normal speed and the derivative inequalities. Cramer's rule on $R_q$ gives the tangent. The second derivative uses the projected Hessian from [§4 of the proof](README.md#4-the-projected-maximum). The signs at $r=6.3$ used in [the power result](POWER.md) come from distinct closed rows on each side.

[joins.py](joins.py) verifies the prescribed mesh, exact equality of the four predictor components at every face, and point inclusion. For an uncertain input $u_0\pm\epsilon$ in the unit interval it adds $\epsilon\sum_i i|c_i|$ to the central discrepancy, as well as the coordinate uncertainty in the point box.

### Surface tests

Each [tile row](surface/tiles.txt) begins with a flag, followed by $a,b,c,d,e$ and three groups of 45 coefficients of total degree at most eight, scaled by $10^{17}$ as above. Here $r$ has the previous affine form and $H_0=(c+du+ev)/10^8$. The groups are $y_0,L,s$. Bit 1 flags the lower outer edge and bit 2 the upper edge. The [cap](surface/cap.txt) omits the flag and checks both edges.

| Portion | Panels | Order | Center mode and degree | Cube mode and degree | Radius |
|---|---:|---:|---|---|---:|
| Cap | 184 | 24 | 0 and 8 | 4 and 8 | $4\cdot10^{-10}$ |
| Full tiling | 180 | 23 | 0 and 10 | 3 and 8 | $10^{-8}$ |

In the tiling the center residual is enclosed at degree ten then truncated outwards to eight for Cramer's rule. If the cube test cannot exclude $D=0$, the derivative test runs mode 4 on the smaller cube from the correction bound, again at degree eight. This verifies $J<0$ wherever needed. The [tile checker](surface/tiles.cpp) evaluates a flagged edge by fixing $v=\pm1$, collecting terms of equal $u$ power, and applying interval Horner evaluation on 64 closed subintervals. The model error remains included.

For the [period and marked-state comparisons](QUANTITATIVE.md), use $Y=-\det[G_H,G_L,G_s]$ and $N=\det[G_y,G_H,G_s]$. Both the cap and the full tiling require positive lower endpoints for $4Y-B_s$, $5B_s-4Y$, $4N-3B_s$ and $3B_s-2N$. These tests use the derivative model over the original free cube. The fixed-parameter derivative statements follow by division by $B_s>0$. As with the sign check for $D-2H_0$, failure of any one of these tests prevents the PASS line.

The [seam checker](surface/links.py) uses integer or rational arithmetic. On a horizontal seam it substitutes $v=1$ and $v=-1$ in adjacent predictors and bounds the difference by its coefficient norm. At a vertical seam it substitutes $u=1$ and $u=-1$, then reparametrizes the common $h$ interval affinely onto $[-1,1]$ in each face, allowing a point overlap. Clearing powers of the interval widths makes the binomial expansions exact. The largest component of the difference must be strictly below half the free radius. Every seam is covered, including faces divided differently on the two sides. At the $r=10$ anchor only $v$ is uncertain. The sum of absolute $v$ derivative coefficients supplies its Lipschitz bound.

### Scalar consequences

[geometry.py](geometry.py) evaluates four fold heights, bounds the projected area by integrating rational polynomials and verifies the two width estimates by squaring. It reads the outward endpoint data in [anchors.out](anchors.out) and [right.out](right.out) and assumes the uniform free radii. Like the [integer-power checks](powers.py), it requires the curve replay for the analytical bounds on its inputs. The area calculation uses the nonnegative portion of the extended curve only.

## 6. Evidence boundary

The [alternative point calculation](alternate/README.md) independently changes the time parameter and arithmetic. It tests selected points. The interval covering of entire arcs and surfaces relies on the methods above. Rebuilding the same code tests reproducibility. Neither those builds nor the independent point calculation are a formalization of the global mathematical deductions.
