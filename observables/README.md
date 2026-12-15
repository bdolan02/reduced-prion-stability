# What can two folds determine?

[bdolan02](https://github.com/bdolan02) · Mathematical research with OpenAI Codex (GPT-6)

With either four-parameter convention specified in advance, two boundary locations locally identify **any two** normalized parameters when the other two are known. Add both calibrated periods and they identify all four. The two locations and one marked state coordinate from each cycle also suffice without any periods. If the convention itself is unknown, the choice of data matters. The results concern exact quantities of [Gabriel's autonomous limiting ODE](https://doi.org/10.3934/mbe.2015.12.789) near the parameter line of [Taprooted's counterexample](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453).

## 1. Data and unknowns

Use the [normalized parameters](../right-recovery/ROBUSTNESS.md)
$$
 A=16384\,\delta/\mu,\qquad B=8404992\,Q_*/V_*,\qquad
 \beta=\frac{\omega M_pQ_*}{1+\omega M_pQ_*}.
$$
The reference is $(A,B,\beta)=(1,1,256/513)$ and $p=0$. Consider the following choices of a sweep in $\gamma$ with the other quantities fixed.

* **Fixed incidence exponent** gives unknowns $(A,B,\beta,p)$.
* **Fixed power of $W$** gives $(A,B,\beta,\kappa)$, where $p=\kappa\gamma$.
* **Affine dependence** gives $(A,B,\beta,p_0,\kappa)$, where $p=p_0+\kappa\gamma$.

The exponents and coefficients here are nonnegative and small. Only the autonomous equation at each parameter value is used. The sweep does not vary a parameter during integration.

Let $-$ and $+$ index the lower and upper crossings in the [first interval of failure of global attraction](../right-recovery/WINDOW.md). At each crossing use $\gamma_\pm$, the least period $T_\pm$ in the original time, and a mark on its unique cycle. Write
$$
 \alpha_0=257/513,\quad n=V/V_*,\quad Y=W^{1/\gamma}Q/Q_*,\quad Z=Q/Q_*,
 \qquad x=\log(Y/257),\quad X=128(n/\alpha_0-1),\quad y=\log(Z/257).
$$
The mark is at $x=-1,\ X<-1$. This criterion is independent of the fitted values $A,B,\beta$. The [disk continuation](../fold-connection/ROBUSTNESS.md) counts exactly one mark per circuit using $X+e^x/128<0$ at $x=-1$. Our inequality implies that condition. Conversely the two [lower](../periodic-fold/seeds/fold.txt) and [upper](../right-recovery/right.txt) marks satisfy $X<-1$ strictly, since at the reference $X=H-e^{-1}/128$ and $H<-4$. This persists near both endpoints by continuity. The [augmented shooting proof](../fold-threshold/SENSITIVITY.md) uses the convenient variable $H=X+Be^x/128$. Its change of coordinates preserves the mark and period.

Define $r=6400\gamma$, $L=\mu T/128$. We use either one of two ordered lists of dimensionless outputs.

| Information | Row labels in the calculation | Ordered list |
|---|---|---|
| Time scale known | l u s t c d e f | $r_-,r_+,L_-,L_+,X_-,X_+,y_-,y_+$ |
| Time scale cancels | l u q c d e f | $r_-,r_+,T_+/T_-,X_-,X_+,y_-,y_+$ |

The second list uses one common unknown conversion of time. Both lists assume the normalization of states is available and the two folds have been distinguished and marked. Dropping a row from a list means its value need not be used in the inverse map. Locating the marks themselves can require additional information.

## 2. Local recovery theorem

On a sufficiently small relative neighborhood of the reference, with either list, the following hold.

1. In either four-parameter family, any $k$ rows locally determine any $k$ unknown coordinates, with the remaining coordinates fixed, for every $1\le k\le4$. The corresponding maps have smooth local inverses on their images.
2. In the five-parameter affine family, **any five rows** locally determine all five coordinates. The same $k$-row rule as in item 1 holds for $k\le5$ with one exact exception. If both $p_0,\kappa$ are unknown and every selected row is from the same endpoint then identification fails. The ratio row uses both endpoints. Five rows always distinguish the two conventions except at their intersection. The fixed-$p$ case has $\kappa=0$ and the fixed-power case has $p_0=0$.
3. For every indicated square selection there is a strict bound $D$ such that for any two parameter vectors in a common sufficiently small rectangle, agreeing in all coordinates held fixed,
$$
 \|\theta_1-\theta_2\|_\infty
 \le D\,\|F(\theta_1)-F(\theta_2)\|_\infty.                         \tag{1}
$$
Here $F$ contains just the selected rows in the units above. The following constants work simultaneously for **all** choices of the stated size. In the affine family only the nonsingular selections in item 2 are included.

| Sweep and time information | $k=1$ | $k=2$ | $k=3$ | $k=4$ | $k=5$ |
|---|---:|---:|---:|---:|---:|
| Fixed $p$, known scale | 21 | 220 | 1609 | 330 | |
| Fixed $p$, ratio | 10 | 222 | 2027 | 10518 | |
| Fixed $\kappa$, known scale | 21 | 2620 | 454 | 431 | |
| Fixed $\kappa$, ratio | 31 | 2620 | 5129 | 1218 | |
| Affine, known scale | 21 | 2620 | 16572 | 3192 | 315 |
| Affine, ratio | 31 | 2620 | 9296 | 10518 | 6219 |

In particular the location, calibrated period and two marked coordinates from **one** endpoint identify all four unknowns within either specified four-parameter family. The [rational output](minors.txt) includes sharper constants for specific choices. For example, using $r_-,r_+,y_-,y_+$ the constants are 7 for fixed $p$ and 69 for fixed $\kappa$. The full calibrated pair of periods with the same two locations gives 330 and 175 respectively. The bounds depend on units. No explicit radius of validity or optimality is claimed.

**What the numbers imply.** Fix one of the four-parameter families in advance. If two vectors in that same family agree on any four calibrated rows, they coincide locally. In particular even two arbitrary erroneous entries can be tolerated for exact uniqueness. Two candidates each fitting at least six of the eight entries must fit at least four common entries. More generally, from $n$ rows with $j$ missing and up to $h$ errors per candidate, there are at least $n-j-2h$ common fitted rows. For candidates in one specified family, when the common fitted rows include a nonsingular square selection covering all unknowns, an error of at most $\eta$ in each fitted entry gives a separation of at most $2D\eta$ by (1). Errors here refer to entries in a chosen output list, after normalization and formation of any ratio.

**Limits.** With an unknown common time scale, just the two locations and the ratio give only three constraints. The rank is three. Near an interior point in either four-parameter family, fixing these three values leaves a smooth curve, with any one coordinate serving as local parameter. At the reference the curve can be parametrized by the nonnegative fourth coordinate on one side. If that coordinate is known, the other three are locally determined. Even the full normalized data do not determine the original dimensional rates separately. For instance, holding $\mu$ fixed and changing the common units of $V_*,Q_*$ can preserve $A,B,\beta$. These are mathematical statements about local identifiability. They give no reconstruction method from an arbitrary time series.

### Which four measurements distinguish the two conventions?

With three unknown rate and saturation coordinates, the answer depends on orientation. For any four selected rows let $J_p,J_\kappa$ denote their Jacobians at the reference in the two four-parameter families, with the variable exponent last. Both have the same first three columns, denoted by $M$. We compare nonnegative exponents.

* **Same determinant sign.** These rows can agree for two different conventions with arbitrarily small positive fourth coordinates. In particular this happens for the two locations and the two calibrated periods (l u s t).
* **Opposite determinant signs.** These rows locally determine the coordinates and distinguish the two conventions unless both exponents are zero. This happens for 12 of the 70 calibrated choices and 16 of the 35 choices in the ratio list. The two locations with $X_-,X_+$ (l u c d) work. So do the two locations, the period ratio and any one of the four state coordinates.

For the first claim, use smooth extensions to signed exponents. Start with fixed-$p$ data at the reference rates and $p=t$. Solve for the coordinates in the fixed-power family by its local inverse. Cramer's rule gives $\kappa'(0)=\det J_p/\det J_\kappa>0$. Thus the second solution is admissible for small $t>0$ and the two paths are distinct.

For the second claim encode the choice by a signed coordinate $t=p$ for $t\ge0$ and $t=-\kappa$ for $t\le0$. The two output maps fit continuously at zero. The reference one-sided Jacobians $J_p=[M,v_p]$ and $[M,-v_\kappa]$ have determinants of the same sign. Every convex combination has determinant equal to the same combination of the two determinants. Its inverse is a convex combination of the two inverses with weights proportional to the mixing weights times the absolute determinants, since every cofactor is affine in the last column as well. Therefore the larger of the two strict bounds works throughout this compact segment of matrices and in a neighborhood of it. Integrating the piecewise derivative along a parameter segment gives (1) in the signed coordinates. If a segment lies in $t=0$ use either side. The [orientation list](minors.txt) gives all the distinguishing choices with their bounds.

## 3. Why the same global boundaries are being differentiated

Write $\xi=(A,B,\beta)$ and denote the two fixed-$p$ functions by $\Gamma_i(\xi,p)$ for $i=-,+$. The [window theorem](../right-recovery/WINDOW.md) identifies them with the simple fold solutions. They and their periods and marks extend smoothly to both signs of $p$ near zero. On $0<\gamma\le171/80000$, take $p_0,\kappa$ small enough to stay in the common neighborhood. Then
$$
 \gamma-\Gamma_i(\xi,p_0+\kappa\gamma)
$$
has derivative $1-\kappa\,\partial_p\Gamma_i>0$ uniformly, by the derivative bound on a compact parameter neighborhood. Its unique zero $g_i$ is given smoothly by the implicit function theorem and the ordering persists. The sign test at each $\gamma$ proves the same closed interval of failure on this range. Only this short range is needed to interpret the data here. The [full classification](../last-gap/README.md) separately addresses all larger exponents.

For **any** one-fold quantity $F_i$ on the fixed-$p$ family the corresponding output in the affine family is
$$
 F_i(\xi,p_0+\kappa g_i(\xi,p_0,\kappa)).
$$
At $p_0=\kappa=0$ the first four columns are unchanged and the $\kappa$ column is $g_i\,\partial_p F_i$. The factor is specific to that endpoint. For the period ratio, form the two period derivatives first and then differentiate the quotient. Multiplying the ratio derivative by a single endpoint would be incorrect.

This also explains the precise obstruction for the affine family. Fix $\xi$ and one crossing $g_i$ of a given affine path. Change $(p_0,\kappa)$ while keeping $p_0+\kappa g_i$ unchanged. The same $g_i$ still solves the unique crossing equation, and the whole marked orbit at that endpoint is unchanged. There are distinct such admissible pairs in every relative neighborhood of the reference, even though the value zero alone forces both coefficients to vanish. Thus rows from a single endpoint cannot give local injectivity on a neighborhood in these two unknowns.

## 4. Validating the differential

Use [the field and chart in the first derivative proof](../fold-threshold/SENSITIVITY.md#2-a-common-chart-for-all-derivatives). Use scaled time $\mu t/128$. From $z(0)=(-1,H,y)$ define, at fixed $\xi,p$,
$$
 q=(H,y,L,r),\qquad G=z(L)-z(0),\qquad
 D_0=\det[G_H,G_y,G_L],\qquad R=(G,D_0).
$$
Each zero uses the [original lower cube](../periodic-fold/PROOF.md) or the [upper cube](../right-recovery/CENTRAL.md) of radius $10^{-22}$ in the four free variables. In the upper seed, the extra entry for $640p$ is fixed to zero. These earlier proofs establish existence, uniqueness, transversality and the least period. For a parameter $\zeta$ in $(A,B,\beta,p)$, the required derivative is
$$
                 q_\zeta=-R_q^{-1} R_\zeta.                       \tag{2}
$$
The fourth component divided by 6400 gives the threshold derivative. The third component multiplied by 128 gives the derivative of $\mu T$. The first two give $H,y$ derivatives. For the $X$ data subtract $e^{-1}/128$ from the $B$ derivative of $H$ at either mark, since $x=-1$ there.

[periods.cpp](periods.cpp) encloses $R_q$ by the [earlier integer interval Taylor calculation](../periodic-fold/PROOF.md#2-validated-flow). For $R_\zeta$ it integrates the same field with the three directions $H,y,\zeta$ at fixed $L,r$, taking partial derivatives before inserting the step size. Initial $H,y$ are independent of $\zeta$ in this chart. Jet slots after the value are $H,y,\zeta,HH,Hy,H\zeta,yy,y\zeta,\zeta\zeta$, with ordinary derivatives. For $a=G_H,b=G_y,c=G_L$ this gives
$$
 (D_0)_\zeta=\det[a_\zeta,b,c]+\det[a,b_\zeta,c]+\det[a,b,c_\zeta].
$$
Here $c$ is the field at the endpoint, so $c_\zeta$ includes both its explicit dependence on $\zeta$ and its endpoint variation.

To see the recurrence directly, let $s$ be time within a panel divided by its length $h$, $U=x_s$, $V=y_s$, $E=e^x$, $K=65664\beta e^{y+p(x-y)}$, $O=128(256-513\beta)/257$, and $W=e^{(r/6400)(x-y)}$. Here $W$ is the original state. With series subscripts denoting powers of $s$ and $[i=0]$ the constant term indicator, use
$$
\begin{aligned}
 (1+(O+K_0)/128)U_i
 &=h(H_i-BE_i/128-K_i-O[i=0])-\sum_{j=1}^iK_j U_{i-j}/128,\\
 (i+1)H_{i+1}&=h\big((256A+B)[i=0]/257-AH_i/128-B(1-A/16384)E_i\big),\\
 V_i&=128h(W_i-[i=0]).
\end{aligned}
$$
Integrate $U,V$ and use $E_s=EU,\ K_s=K(V+p(U-V)),\ W_s=W(r/6400)(U-V)$. These identities hold also in the jet algebra. A strict box inclusion for the extended system over $[0,\sup h]$ gives a tube by first exit. Sum through degree $N-1$ at the start and add the degree $N$ coefficient evaluated on the tube, enclosing the integral remainder componentwise. Arithmetic uses the [same outward grid](../periodic-fold/interval.hpp) with 224 fractional bits. The determinant of $R_q$ excludes zero at each fold and Cramer's rule encloses (2). As consistency checks the program compares the first columns to the original calculation and separately recovers the $r$ column by the directional method.

The [transcript](periods.txt) uses 288 panels of order 40 and 320 panels of order 42. [minors.py](minors.py) checks overlap of all 32 derivatives between runs and checks the threshold derivatives against the two earlier calculations at each endpoint. The first run alone, rounded outward as printed, is used for the matrix tests. For example the Jacobian of $(\gamma_-,\gamma_+,\mu T_-,\mu T_+)$ in the fixed-$p$ convention has determinant in $(0.2915869320,0.2915869428)$. The corresponding fixed-power enclosure is $(0.00054485275,0.00054485278)$.

## 5. Finite checks and passage to neighborhoods

For the $B$ correction the alternating sums through degrees 31 and 32 enclose $e^{-1}$. The two seed periods and $r$ values are widened by $10^{-21}$ in $L,r$ before conversion. The script uses rational intervals on the rounded derivative data. For each five-column matrix it tests all square minors in increasing row and column order, enumerating the row choices first and then the column choices lexicographically by index. The columns are $A,B,\beta,p_0,\kappa$, labeled A B S p k. There are $\sum_{k=1}^5\binom8k\binom5k=1286$ tests with both periods and 791 with the ratio. The one-endpoint exceptions in §3 account for 42 and 12 structural zeros respectively. In these minors the last two selected columns are proportional, and the interval must contain zero. All remaining 1,244 and 779 intervals exclude zero. The four-column tests are subfamilies obtained by omitting the last or penultimate column. This proves the stated ranks at the reference.

For each square selection $J$, the cofactor bound for $\|J^{-1}\|_\infty$ is the largest **column** sum of absolute cofactor bounds divided by a positive lower bound for $|\det J|$. The empty determinant is one. The program takes the floor and adds one for a strict bound. For any two sufficiently close parameter points in a small convex rectangle, average the selected derivative along their segment in the unknown coordinates. The average is as close to the reference matrix as desired by continuity. Nonsingularity and the strict integer bound for its inverse therefore persist, simultaneously for the finite family. The fundamental theorem of calculus gives (1). Smooth local inversion follows from the inverse function theorem with the other coordinates as parameters. This argument uses the smooth extensions at zero and then restricts to the admissible domain.

## 6. Reproduction and scope

From the companion repository root with Python 3.9 or later, a C++20 compiler and GMP with its C++ interface, run

~~~sh
shasum -a 256 -c observables/inputs.sha256
python3 -I -B observables/verify.py
~~~

Pass the option `--gmp-prefix` followed by the GMP prefix if necessary. The [driver](verify.py) uses a temporary build and checks both text outputs byte for byte. The [input list](inputs.sha256) pins the header files, seed data and earlier derivative transcripts. It does not replay the global exclusion theorems.

The [second calculation](GRAPH.md) checks the 32 derivatives by a different projection in different coordinates. It has a separate implementation of the arithmetic and the flow.

The general idea of using bifurcations for parameter constraints appears, for example, in [Szep, Dalchau and Csikász-Nagy (2021)](https://papers.nips.cc/paper_files/paper/2021/hash/2c6ae45a3e88aee548c0714fad7f8269-Abstract.html). The contribution here is the model-specific local inverse theorem for these two folds and its interval proof. The proof is computer-assisted. We make no inference about experimental data, practical parameter estimation, formal verification in Lean or independent human review.
