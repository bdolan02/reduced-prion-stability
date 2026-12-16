# Why there are exactly two phase intervals

[Paper II](../Paper-II.pdf) · [Supplement](README.md) · [Proof map](GUIDE.md) · [Verification](VERIFICATION.md)

## 1. Statement

Use the exact saddle center and the two signed launches of [the experiment](HYPOTHESES.md). For **each** $`0<d\le10^{-6}`$, each sign $`j`$ gives exactly two phases $`\theta_{i,j}(d)`$ on the stable surface $`\Sigma`$. All four phases are distinct and strictly inside one marked period. On one marked revolution the classification is

| Position, in increasing original time | Higher $`V`$ approaches | Lower $`V`$ approaches |
|---|---|---|
| $`[0,\theta_{1,+})`$ | $`e`$ | $`A`$ |
| $`\theta_{1,+}`$ | $`S`$ | $`A`$ |
| $`(\theta_{1,+},\theta_{1,-})`$ | $`A`$ | $`A`$ |
| $`\theta_{1,-}`$ | $`A`$ | $`S`$ |
| $`(\theta_{1,-},\theta_{2,-})`$ | $`A`$ | $`e`$ |
| $`\theta_{2,-}`$ | $`A`$ | $`S`$ |
| $`(\theta_{2,-},\theta_{2,+})`$ | $`A`$ | $`A`$ |
| $`\theta_{2,+}`$ | $`S`$ | $`A`$ |
| $`(\theta_{2,+},P)`$ | $`e`$ | $`A`$ |

Here $`e`$ is the equilibrium, $`A`$ the attracting cycle and $`S`$ the saddle cycle. No other cases occur. Each of the two narrow intervals contains exactly one zero $`\theta_i`$ of the linear response to $`V`$. The following bounds use original time relative to the mark.

| $`i`$ | $`\theta_i`$ to 12 decimal places | $`\theta_i/P`$ to 12 places | Leading signed shift $`k_i`$ | Enclosure of $`(\theta_{i,j}-\theta_i)/(jd)`$ |
|---|---:|---:|---:|---:|
| 1 | 652.443882460502 | 0.411054363422 | $`-3007.792065934\ldots`$ | $`(-3015,-3001)`$ |
| 2 | 1488.199725798107 | 0.937599397248 | $`177.605559982`$ (rounded) | $`(177.59,177.62)`$ |

Both intervals widen strictly with $`d`$. Their widths are $`2|k_i|d+O(d^3)`$ and their midpoints are $`\theta_i+O(d^2)`$. The zeros are generally different from the midpoints. At $`d=10^{-6}`$ the total fraction of the period they occupy is in $`[4.01374451594,4.01374491917]\cdot10^{-6}`$. Endpoints make no difference to phase length.

## 2. The local section really determines the global outcome

We require a **specified** range around the saddle. Local invariant manifold theory alone only gives an unspecified neighborhood. Here and in the programs all return derivatives and vector fields use scaled time. Put

```math
 u=H+4.304472026,\qquad v=y+8.944704379-.403u
```

on $`x=-1,H<0`$. The [published return proof](../witness-count/README.md) is a dependency. Its full saddle box $`R_S`$ has radii $`.04,.004`$. We use the following stronger local fact.

**Section lemma.** In $`|u|\le.001, |v|\le.0005`$, the only points on $`\Sigma`$ are the points confined to $`R_S`$ at all marked returns. They form a smooth graph $`u=c(v)`$. Above it in $`u`$ the outcome is $`e`$, below it the outcome is $`A`$. The graph is equivalently $`H=h(y)`$ near the saddle with $`.989<h'<1.009`$ on $`|y-y_s|\le.0008`$.

Here is the argument. [The detailed half-orbit proof](review/max/REVIEW.md) is part of this proof, including its endpoint and barrier checks. The following summary identifies the places where the public result needs supplementing.

1. On any horizontal slice the two faces force opposite exits. A touch of a face forces a strict exit on the next mark, so the sets of either exit type are relatively open. Connectedness gives a confined point. The published derivative cone for $`|\Delta u|\ge6|\Delta v|`$ preserves horizontal sign and expands the horizontal difference by at least $`1.19`$. Thus there is only one confined point per slice and the two sides have opposite exit signs. Confinement gives convergence to $`S`$. The negative exit is in $`D_-`$, in the basin of $`A`$.
2. A positive exit goes to $`D_+`$. The augmented [history check](history.py) proves every strip transfer advances the orbit by more than $`8-1/249`$ in scaled time after final projection. Finitely many transfer cells with strict positive increments of $`u`$ give a uniform positive increment when returning to $`D_+`$. A finite forward segment must therefore reach energy greater than $`43/2`$. The [published energy](../longer-recovery/README.md) is $`\mathcal E=(H-m)^2/2-(1-E)-x-m^2(1-E)^2/2`$.

3. A start in the stated box has its first three flight starts in $`|u|\le.006, |v|\le.0005`$. Use the published absolute derivative rows $`(1.734,2.88),(.027,.084)`$ through the first two returns, including $`10^{-9}`$ per coordinate for the fixed-point offset. The [tight chart](charts.py) keeps all three flights below $`43/2`$ and witnesses $`x>2.9`$ during the first. It also bounds $`S`$ itself. The stepwise upper bound starts from the energy of the correlated Taylor model and integrates $`KB/D`$ as an upper bound on $`\mathcal E'`$ using the nonnegative damping in the published identity (6). On the terminal slab $`-1.1<x<-.9,\ -5<H<-3`$ give the cap directly.
4. If the escaping point were on $`\Sigma`$, its closed forward orbit would consist of the half-orbit and $`S`$. Energy would attain an interior maximum above the cap after three flights, at scaled time $`>37`$. The initial endpoint bounds $`x=-1,H<0,X=H-mE>-4.35,-9<y<-8`$ justify the maximum estimates for this half-orbit. In particular the bound on the negative minimum of $`X`$ at the initial time uses $`\Phi(X(0))<10<e^{2.9}-1-2.9`$, where $`\Phi(X)=X/m-\log(1+mX)/m^2`$. The [finite-history checks](results/history.out) keep every reverse endpoint of the maximum test within 33 units and every barrier endpoint within 6. A further reverse flight requiring $`x<y`$ cannot pass the second mark, where $`x>y`$. A reverse speed comparison requiring increasing reverse $`x`$ cannot pass a point of positive forward $`x'`$ in the first flight. Such a point exists by the $`x`$ witness. These facts replace infinite backward continuation in the barrier argument. The stationary cover then either contradicts maximality or a bound, forces $`C\le43/2`$, or reaches an attracting basin at a positive time. Each contradicts the premise. The detailed code-by-code exclusions are in §3 of the half-orbit proof.
5. Positive secants of $`c`$ follow from the cone and negative $`P_v`$ for the first return component $`P`$. With $`G`$ the supremum of the absolute secants, $`G\le6`$ and $`(1.67-.027G)G\le2.88+.084G`$ imply $`G<1.877`$. Hence all $`|v|\le.0005`$ confined marks have $`|u|<.00094`$. The positive side in the smaller rectangle is connected through its right face, misses $`\Sigma`$ by step 4 and meets the positive local unstable branch in the basin of $`e`$. It lies entirely in that basin. This reasoning makes no basin claim for arbitrary points of $`D_+`$.
6. The tight return tile maps the restricted graph back into itself. Its signed derivative bounds give $`1.646<\Delta c/\Delta v<1.6998`$ by the infimum and supremum tests in §4 of the detailed proof. The smooth embedded separator from Paper I meets the section transversely because $`x'\ne0`$. These secants give a smooth graph with $`h'=c'/(1+.403c')`$. The graph spans $`|y-y_s|\le.0008`$ since $`(1+.403\cdot1.646)(.0005-10^{-9})>.0008`$. When evaluating $`H-h(y)`$ at a point of our box, its sign equals the sign of $`u-c(v)`$ by strict increase of $`y`$ along the graph and the definition of $`v`$. Equivalently $`H-h(y)`$ increases along a fixed-$`v`$ fiber wherever defined since $`1-.403h'>0`$.

The section lemma is stronger than the existence of a separating surface. It rules out another sheet in the small rectangle reached by the experiment.

## 3. A signed test at every starting phase

For $`a=\theta/128\in[0,L]`$ let $`\Pi`$ be the short signed projection to $`x=-1`$ near $`s`$ and put

```math
 Z(a,\varepsilon)=\Pi\Phi_{L-a}(z(a)+\varepsilon e_H),\qquad
 F(a,\varepsilon)=Z_H-h(Z_y).
```

Here $`Z_H`$ denotes the $`H`$ coordinate, and $`Z_y`$ the $`y`$ coordinate. The projection may use a small negative correction to the fixed duration. It selects the nearby crossing. A crossing of a different index is unnecessary. The detector is zero at the central orbit. The two representatives of the phase seam can differ by one return, with the same basin label.

Write $`J=D\Phi_L(s)`$ and $`f=f(s)`$ temporarily. Project the $`H,y`$ rows of $`J`$ along the flow, restricting inputs to the $`H,y`$ columns. Denote this two by two matrix by $`M`$ and its smaller eigenvalue by $`\nu`$. Its stable tangent gives

```math
 q=h'(y_s)=M_{12}/(\nu-M_{11}),\qquad
 n=\big(-(f_H-qf_y)/f_x,\ 1,\ -q\big).
```

Thus the normal response is

```math
 \alpha(a)=F_\varepsilon(a,0)=nD\Phi_{L-a}(z(a))e_H,\qquad
 \alpha'(a)=m\alpha(a)-nD\Phi_{L-a}(z(a))e_x/D(z(a)).
```

The last equation follows by differentiating the flow composition or the adjoint equation. A positive scalar converts $`\alpha`$ to the response to a change in $`V`$.

For nonzero signed change $`\varepsilon=jV_a d/128`$ use $`l`$ for the derivative row of the detector with respect to the shifted initial state at fixed duration. Since $`f(z+\varepsilon e_H)-f(z)=\varepsilon(e_x/D-me_H)`$ and $`D\Phi_t f=f\circ\Phi_t`$, the exact total derivative at fixed $`j,d`$ satisfies

```math
 \frac{1}{\varepsilon}\frac{d}{da}F(a,\varepsilon(a))
 =-l_x/D + \left(m+V_a'/V_a\right)l_H.                         \tag{1}
```

The derivative acts on $`F`$ before the division. At $`\varepsilon=0`$ the derivative of the linear response has no $`V_a'/V_a`$ term. On the two short arcs we also use the limit of (1), the derivative of $`V_a\alpha`$ divided by $`V_a`$.

### How the calculation covers the gaps between mesh points

[phase.cpp](phase.cpp) uses the fixed-point dyadic interval type of the public code. The [seed replay](results/seed.out) certifies the shooting root at radius $`10^{-46}`$, using 600 panels of order 56. The seed lies inside the earlier uniqueness box, so it identifies the same marked cycle. A replay residual intersecting zero by itself would not give existence. The flow is divided into $`N=512`$ equal scaled subintervals. At each left node a fresh identity jet, a Picard tube and a Taylor step of order 44 enclose the reference state and the local Jacobian $`A_i`$. Set $`T_{k,i}=A_{k-1}\cdots A_i`$ with $`T_{i,i}=I`$. Products with unperturbed factors retain cancellations.

Let $`C_i`$ enclose the derivative from **any** shifted launch in panel $`i`$ to node $`i+1`$, with all subdurations in $`[0,L/N]`$. This uses a tube of the full reference panel, enlarged by $`|\varepsilon|\le\ell=.000070`$ in $`H`$, then a separate short-time variational enclosure. The checked $`7500<V_a<8900`$ makes $`\ell`$ sufficient. Radii for earlier launches at node $`k`$ and local Jacobian errors $`E_j`$ satisfy the following recursion. Absolute values, maxima and inequalities here are componentwise.

```math
 r_k=\ell\max_{i<k}|T_{k,i+1}C_i e_H|
       +\sum_{j<k}|T_{k,j+1}| E_j r_j,\qquad r_0=0 .
```

At node $`j`$ compute $`E_j`$ bounding the difference between any Jacobian in $`z_j+[-r_j,r_j]`$ and $`A_j`$. Indeed a displaced state propagates as $`A_j\Delta z_j`$ plus a remainder bounded by $`E_jr_j`$ by integrating its derivative along the segment. Variation of constants proves the induction. The initial launch is already included in $`C_i`$, which explains $`r_0=0`$.

From the terminal state box, a two-sided Picard enclosure gives a unique projection in $`|\Delta\sigma|<.00030`$ with $`x'<0`$. The projected coordinate gradients are the rows $`H,y`$ of the fixed-time derivative at the hit minus $`(f_i/f_x)`$ times its $`x`$ row. Applying them to the terminal radii gives absolute offsets from $`s`$ less than $`.000340,.000408,.000490`$ in $`H,y,v`$. The fixed-point offsets are less than $`10^{-9}`$ in $`u,v`$. The section lemma and its slope bound apply to every intermediate displacement as well. The compact flight tubes and positivity of the original solutions justify the coordinate changes. The local projection is near a strictly positive mark. If the correction shortens the flight, the same trajectory and basin are used.

For the backwards row calculation let $`\Delta n`$ bound the terminal detector's row error from $`n`$, using the projected gradients and $`.989<h'<1.009`$. With $`n_i=nT_{N,i}`$, bound the propagated row error by

```math
 R_i=\Delta n\,|T_{N,i}|+\sum_{j=i}^{N-1}
          (|n_{j+1}|+R_{j+1}) E_j |T_{j,i}|.
```

This follows from telescoping each perturbed product into a perturbed suffix, one error, and a nominal prefix. A launch inside panel $`i`$ uses $`l\in(n_{i+1}+[-R_{i+1},R_{i+1}])C_i`$.

The [closed-panel results](results/phase.out) are

| Zero-based panel indices | Quantity controlled for the full range of changes | Conclusion |
|---|---|---|
| 0–204 and 481–511 | $`l_H>0`$ | $`F`$ has the sign of $`\varepsilon`$ |
| 205–215 | (1) is between $`-.41`$ and $`-.35`$ | one transition per sign |
| 216–479 | $`l_H<0`$ | $`F`$ has the opposite sign |
| 480 | (1) is between $`3.0`$ and $`3.3`$ | one transition per sign |

Indeed $`F(a,0)=0`$ so the strict $`l_H`$ bounds imply the outer signs by integration. On a transition arc the total derivative is strict with fixed orientation for each signed launch. Neighboring closed panels supply the endpoint signs. The identical argument at zero displacement uses $`V_a\alpha`$ and the limiting row in (1). Each zero of $`\alpha`$ is simple. A fresh endpoint sign test and interval Newton inclusion for $`\alpha`$ inside panels 210 and 480 then give the two original-time enclosures in [claims.hpp](claims.hpp), each of width about $`10^{-33}`$. The Newton step uses the independent expression for $`\alpha'`$ above. It refines the already established roots.

## 4. The second-order effect and the order of the edges

For a fixed-time flow evaluated at a mark, write $`J`$ and $`B_2`$ for its spatial derivative and second derivative. In the formulas below $`f,Df`$ are evaluated there. Put

```math
 \mathcal P w=w-f w_x/f_x,\quad v_1=Jv,\quad t_v=-(v_1)_x/f_x.
```

For a straight initial variation $`v`$, implicit differentiation of the hitting condition gives

```math
 Z'=\mathcal P v_1,\qquad
 Z''=\mathcal P\big(B_2[v,v]+t_v Df(2v_1+t_v f)\big).             \tag{2}
```

The last projection eliminates the second derivative of the hit time. This use of the hitting condition matters. Treating the second spatial derivative of a fixed-time map as a return derivative would give the wrong curvature.

### Bounding the unknown graph

Write the section return in $`(H,y)`$ as $`(U,Y)`$. For $`v=(0,h'(y),1)`$ let $`Y_1`$ denote its first directional derivative in the $`Y`$ component. Differentiate $`U(h(y),y)=h(Y(h(y),y))`$ twice to obtain

```math
 h''(y)=
 \frac{h''(Y)Y_1^2+h'(Y)D^2Y[v,v]-D^2U[v,v]}{U_H-h'(Y)Y_H}.       \tag{3}
```

At $`s`$ the denominator is $`\Lambda`$ by the trace and the stable eigenvector. Also $`Y_1=\nu`$. Thus

```math
 h''(y_s)=\frac{D^2U[v,v]-qD^2Y[v,v]}{\nu^2-\Lambda}
 \in[.41629181114234295,.41629181114234296].
```

For $`r=10^{-5}`$ use the candidate tube $`|y-y_s|\le r,\ |H-H_s-q(y-y_s)|\le r^2/2`$. The [curvature program](bends.cpp) uses the pinned [three-variable arithmetic](../first-loss/passage/model3.hpp) to represent the two independent offsets. It carries fixed-time first and second jets in the directions $`e_H`$ and $`(0,q,1)`$. The predictor for duration is $`L-\tau(y-y_s)`$ with $`\tau=(Jv)_x/f_x`$ at $`s`$. A signed terminal slab of radius $`.0002`$ proves the hit and a residual time correction below $`.00002`$. This is the first return of the public saddle tile. Indeed $`|u|<.000011,|v_{\rm tile}|<.000007`$, and its [public predictor](../witness-count/charts.cpp) at parameter 10 differs from $`L`$ by less than $`.000018`$. Its $`.000004`$ bracket and the present predictor lie within the same strict descent slab.

Start at $`y_s`$ and extend the symmetric interval on which $`|h''|\le1`$. On any such interval the graph lies in the tube, $`|h'-q|\le r`$ and the check gives $`|Y_1|<.060`$. In particular the graph maps back to a **strictly smaller** interval by integration from its fixed point. The returned confined point is on the same graph. In (3) the denominator exceeds 1.69. The first substitution gives $` .4145<h''<.4173`$, strictly improving the assumed bound. Continuity therefore precludes a first obstruction up to $`r`$. Five further substitutions with interval intersection give

```math
     .416079139143\le h''\le .416504489058
     \quad (|y-y_s|\le10^{-5}).                                  \tag{4}
```

The stronger conclusion about (4) uses the whole interval, not an estimate only at the center.

### Two negative curvatures

At each $`\theta_i`$ apply (2) in direction $`e_H`$ from the launch to the marked return. Evaluate

```math
 B_i=F_{\varepsilon\varepsilon}
    =Z''_H-h'(Z_y)Z''_y-h''(Z_y)(Z'_y)^2 .
```

The value at zero displacement is approximately $`-.277439005767`$ for $`i=1`$ and $`-.136415462256`$ for $`i=2`$. In particular a sufficiently small shift of **either sign** has negative detector. To establish the full stated range we need curvature on two-dimensional sets.

For the first zero take $`|\theta-\theta_1|\le.004`$ and for the second $`|\theta-\theta_2|\le.00025`$. In each take $`|\varepsilon|\le.000066`$, sufficient by the local bound on $`V/128`$. The correlated Taylor model first follows the unperturbed orbit by the small signed phase increment, then adds an independent $`H`$ offset. Its variable time predictor is $`L-a-\tau_i\varepsilon`$ with $`\tau_i=(D\Phi_{L-a_i}e_H)_x/f_x(s)`$. The fixed-time columns transport $`e_H,e_x`$ with their second derivatives. The predictor changes duration by less than $`.0001`$, and its hit correction has absolute value below $`.00002`$. Thus this is the crossing inside the slab of §3. No method here assumes the time predictor is exact.

The [patch enclosures](results/bends.out) give $`|Z_y-y_s|<.000006`$ and the following deliberately rounded bounds on both patches.

| Patch | $`F_{\varepsilon\varepsilon}`$ | Right side of (1) |
|---|---:|---:|
| 1 | $`(-.2781,-.2768)`$ | $`(-.3803,-.3802)`$ |
| 2 | $`(-.13642,-.13641)`$ | $`(3.1727,3.1728)`$ |

In particular at each unperturbed zero,

```math
 F(a_i,\varepsilon)=\varepsilon^2\int_0^1(1-t)F_{\varepsilon\varepsilon}(a_i,t\varepsilon)\,dt<0
```

for either nonzero sign. The orientations in §3 now fix the complete ordering in §1. For clarity, on the first arc the higher-$`V`$ detector decreases through its zero first. On the second arc the lower-$`V`$ detector decreases through its zero first.

### Finite displacements and their derivatives

Define $`z=jd`$ here as a scalar signed gap. The smooth normalized detector extends to $`z=0`$ by integrating $`F_\varepsilon(a,tV_a z/128)`$ from $`t=0`$ to 1. The ordinary implicit function theorem gives one smooth edge function near zero, evaluated at $`+d`$ and $`-d`$. Its derivative in original time at zero is

```math
 k_i=-\frac{V_{a_i} B_i}{2\alpha'(a_i)} .
```

This accounts for both the sign reversal and the cancellation of even powers in the interval width.

For a finite signed root, Taylor's theorem in $`\varepsilon`$ and the mean value theorem in $`a`$ give

```math
 \frac{\theta_{i,j}(d)-\theta_i}{jd}=
 -\frac{V_a \beta}{2\alpha'(\widehat a)},\qquad
 \beta=2\int_0^1(1-t)F_{\varepsilon\varepsilon}(a,t\varepsilon)\,dt .
```

Here $`\widehat a`$ is intermediate. The interval calculation uses $`-l_x/D+m l_H`$ over the patch for $`\alpha'`$, since this contains the rows at zero displacement. The ratio enclosures are strict within the chosen half-widths divided by $`10^{-6}`$. This is not circular. Either consider the first possible exit of a continuous edge from its patch, or compare the Taylor terms directly at both faces. An edge on a face would violate the ratio bound.

For monotonicity, $`F(a,\varepsilon)=F(a,0)=0`$ implies

```math
 F_\varepsilon(a,\varepsilon)=\varepsilon\int_0^1 t F_{\varepsilon\varepsilon}(a,t\varepsilon)\,dt .
```

Differentiating the zero in $`d`$ yields the same quotient for $`j\,d\theta_{i,j}/dd`$ with $`\beta`$ replaced by $`2\int_0^1 t F_{\varepsilon\varepsilon}\,dt`$ and $`\alpha'`$ by (1). Both quotients are negative for the first root and positive for the second. The weights in the two integral formulas differ and are each nonnegative with unit mass after doubling. See the [curvature calculation](review/max/BENDS.md).

## 5. Tighter boundaries for the four finite trials

[edges.cpp](edges.cpp) treats the [input decimals](inputs/edges.csv) as proposals only. On each side of each proposal it evaluates a fresh trajectory at a **rational** phase with offset $`.00008d`$ from the proposal. It integrates to $`2L-a`$ then uses a signed projection to a nearby second mark by bracketing and interval Newton. Only the fact that it is a forward mark inside the section lemma matters. There it computes the sign from (4) using

```math
 H-H_s-q(y-y_s)-\tfrac12 h''(\xi)(y-y_s)^2.
```

At all 32 test inputs the outward bounds have strict opposite signs in the proper orientation in each pair. By the earlier uniqueness argument the [16 edge brackets](results/edges.out) follow. This finer calculation is not used to exclude extra switches at other gaps. That exclusion came from the closed phase cover and curvature patches.

All flows in the proofs are solutions of the same smooth equation. The section tests, positive initial estimates and the published forward-invariance theorem ensure the physical interpretations of those solution segments. There is no claim of a formal proof in a proof assistant.
