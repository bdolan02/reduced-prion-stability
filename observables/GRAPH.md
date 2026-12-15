# Checking the sensitivities by a stationary point of the closing graph

[bdolan02](https://github.com/bdolan02) · Independent implementation by a separate OpenAI Codex (GPT-6) reviewer

This calculation checks the derivatives in the [local inverse theorem](README.md). Both implementations rely on the same two certified periodic orbits, exact fold conditions and marked-section identifications. Here a three-variable implicit graph replaces the differentiated four-equation solve. The model is due to [Gabriel](https://doi.org/10.3934/mbe.2015.12.789). We credit [Taprooted](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) for the example and scaled coordinates and [147as001](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453#issuecomment-7670454282) for earlier numerical work.

## 1. An alternative graph

Use $x,X,y$ and scaled time $\mu t/128$ as in [the definition of the observables](README.md#1-data-and-unknowns). With $R=e^{(1-p)y+px}$ and $P=(1+X/128)\cdot257/[513(1-\beta+257\beta R)]$, the equations are
$$
 x'=128(P-1),\qquad
 X'=(513A+B)/257-A(1+X/128)-B e^xP,\qquad
 y'=128(e^{(r/6400)(x-y)}-1).
$$
These follow by using $H=X+Be^x/128$ in the [first sensitivity proof](../fold-threshold/SENSITIVITY.md), or directly from the normalized equations.

At the section $x=-1$ write $u=X(0)$ and $v=y(0)$. Define $G$ by subtracting the initial state from the terminal state in these coordinates, with scaled terminal time $L$. The [interval calculation](graph.txt) gives a nonsingular $C=[G_v,G_L,G_r]$ at both folds. Hence for fixed parameter vector $\theta=(A,B,\beta,p)$, solve $G=0$ locally for $(v,L,r)$ as functions of $u$ and $\theta$. Let $b$ be the last row of $C^{-1}$.

Let $w$ be the total tangent of this graph in $u$, and $z$ its total tangent in a coordinate $\theta_j$ with $u$ fixed. Their $(v,L,r)$ parts are $-C^{-1}G_u$ and $-C^{-1}G_{\theta_j}$ respectively. Along this graph
$$
 D=\det[G_u,G_v,G_L]=-\det(C)\,r_u .
$$
Thus $r_u=0$ at the certified fold, an exact identity. The translation $u=H-Be^{-1}/128$ on the section preserves the fold condition. In the closing residual its counterpart adds $B(e^{x(L)}-e^{-1})/128$ to the second entry, a change whose derivative in the three residuals has determinant one.

Differentiate $G=0$ twice along the graph. The Hessian in the next display is that of the full residual in independent variables, including time.
$$
 r_{uu}=-b\,G''[w,w],\qquad
 r_{u\theta_j}=-b\,G''[w,z],\qquad
 \frac{du_f}{d\theta_j}=-\frac{r_{u\theta_j}}{r_{uu}} .
$$
The lower and upper $r_{uu}$ have opposite strict signs. In the order $(u,v,L,r)$ the augmented determinant is $\det(C)^2 r_{uu}$, by adding the graph correction to its first column and expanding along that column. The derivative along the moving fold is $z+w\,du_f/d\theta_j$. Translate the first marked coordinate back to $H$ for comparison by adding $e^{-1}/128$ to its $B$ derivative. Compare $r/6400,128L,H,v$ with the earlier four quantities at each fold.

## 2. Independent arithmetic and time stepping

[nonshear.cpp](nonshear.cpp) uses GMP integer centers and nonnegative integer radii, both in units of $2^{-252}$. With centers $a,b$ and radii $s,t$ in grid units, a product before rescaling has error at most $|a|t+|b|s+st$. After truncating the rescaled center and error, two extra units cover both roundings. The same allowance applies to division by a positive integer. A reciprocal takes directed endpoint quotients, checking separation from zero. For exponentials the absolute argument is bounded by 32. Divide by 128, sum through degree 48, add a unit to the radius and square seven times. The initial tail is at most $2(1/4)^{49}/49!<2^{-252}$.

The coefficient algebra keeps the value and seven directions $u,v,r,A,B,\beta,p$, with all 13 second-degree monomials containing $u$ or $v$. Dropped monomials form an ideal. Ordinary Taylor coefficients are doubled on extracting repeated second derivatives. Reciprocal and exponential are finite series in the nilpotent part after the constant term has been handled separately. The time series are in elapsed scaled time. Series division yields $P$, multiplication gives $e^xP$ and the exponential recurrences follow from the chain rule. A strict first-exit inclusion for all $3\cdot21$ components encloses the flow in each of 400 panels. Horner evaluation of the series through degree 37 with the degree-38 coefficient taken on the tube encloses the remainder.

At the endpoint the next two time coefficients give the field and one half its derivative along the field. These supply all mixed time entries of $G''$ and $G_{LL}$. The first argument $w$ in both Hessian contractions has nonzero directions only among $u,v,L$, since $r_u=0$. No missing second-degree monomial is needed. [graph.py](graph.py) reads integer centers and radii, checks enclosure of both full seed cubes of radius $10^{-22}$, and performs the remaining operations with rational intervals rounded outward to 82 decimal places. It verifies consistency with the printed augmented determinants, the two sets of 32 derivatives and the two earlier threshold calculations.

The independent enclosure for the determinant in unscaled rows $(\gamma_-,\gamma_+,\mu T_-,\mu T_+)$ is
$$
 [0.2915869365353902698,\ 0.2915869383588429351].
$$
This checks the new differential calculation. The proof of the individual minor bounds is in the [primary calculation](README.md#5-finite-checks-and-passage-to-neighborhoods). Agreement of enclosures alone would not establish existence of the orbits or the global classification.

## 3. Reproduction

Use Python 3.9 or later, a C++20 compiler and GMP with its C++ interface. From the repository root run

~~~sh
python3 -I -B observables/graph.py
~~~

Use the same GMP prefix option as in the [primary check](README.md#6-reproduction-and-scope) if needed. The script checks five input hashes and creates a temporary build. Compare the standard output with [graph.txt](graph.txt). Counts on the diagnostic stream are separate.
