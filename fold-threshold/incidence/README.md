# Two periodic branches and a fold at positive incidence exponent

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

Fix $\gamma=1/640$ and vary $p\ge0$ in [Gabriel's autonomous limiting equations](https://doi.org/10.3934/mbe.2015.12.789). Keep $\lambda=\mu=M_p=1$, $\delta=1/16384$, $\tau=1/8192$ and $\omega=512$ as in [Taprooted's example at $p=0$](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453).

**Theorem.** The [two previously certified cycles](../../periodic-fold/CONTINUATION.md) at $p=0$ are joined by a smooth curve of marked periodic solutions with a single nondegenerate maximum of $p$ between those endpoints. Its height $p_c$ satisfies
$$
 0.007064756608281289420875 < p_c < 0.007064756608281289420876 .
$$
For every $0\le p<p_c$ there are at least two distinct positive cycles, one attracting and one of saddle type, both hyperbolic. This includes $p=1/640$ and $p=1/160$, where $p/\gamma$ equals $1$ and $4$ respectively. At $p_c$ the fold cycle has least period between $1746.37507807491$ and $1746.37507807492$ in original time, with transverse multipliers $1$ and a number in $(0.04957,0.04958)$. In particular the equilibrium fails to attract all positive solutions throughout $[0,p_c]$.

The count is a lower bound. We make no assertion about additional cycles, restoration of global attraction for $p>p_c$, or connection of this fold to the [first-loss surface](../NEARBY.md) near the smaller value $\gamma_f$. No physical observations enter these conclusions.

## 1. Coordinates and validation

Take the [marked shooting equations](../../periodic-fold/PROOF.md) with $m=1/128$, scaled time $\sigma=mt$, and
$$
 x=\log(2W^{640}Q),\quad y=\log(2Q),\quad H=(\tau V-1)/m+m e^x .
$$
Now $W=e^{(x-y)/640}$ and $512 W^{640p}Q=mK$ with $K=32768e^{y+p(x-y)}$. Thus the scaled forward field, using the cancellation of the common incidence term in $H'$, is
$$
 x'=\frac{H-me^x-K}{1+mK},\qquad
 H'=1-mH-(1-m^2)e^x,\qquad y'=128(W-1).
$$
Use $q=(H_0,y_0,L,s)$ with **$s=640p$**, $z_0=(-1,H_0,y_0)$ and $G(q)=z(L)-z_0$ for $z=(x,H,y)$. Write $a,b,c,d$ for the columns of $G'$ in that order and put
$$
 D=\det[a,b,c],\qquad B=\det[b,c,d],\qquad J=\det (G,D)' .
$$

The [driver](verify.py) checks the hashes of the earlier headers and endpoint seeds and generates the parameter change in a temporary directory. In particular the time series now use
$$
 K'=K\{y'+p(x'-y')\},\qquad W'=W(x'-y')/640.
$$
The same formulas propagate the derivative jets, including the factor $1/640$ when differentiating $p$ with respect to $s$. The analytic field exists also for small negative $p$. This allows the outer parts of the graph and the boxes enclosing $p=0$ to extend past the parameter boundary. Positive time is still required.

The interval Taylor proof and the degree-six models with uniform remainders are as in the [point proof](../../periodic-fold/PROOF.md) and [curve proof](../../periodic-fold/CONTINUATION.md). Every row uses 180 time panels of order 20. The tubes certify $-32<x<4$, $|H|<12$, $-30<y<0$, hence $V=(1+mH-m^2e^x)/\tau>0$ as well as $W,Q>0$. A mark means $x=-1$, $H<0$. On intervals with $H<0$, $x'<0$. The tube checks separate the initial and final such intervals and exclude any intermediate mark. At a zero this proves that $128L$ is the least period.

## 2. Existence and uniqueness in each row

The [data](segments.txt) cover $-5.94\le H_0\le-4.30$ with 164 closed rows of width $0.01$. Each row starts with the two endpoints multiplied by 1000. It then gives four polynomials in the order of $q$, each with seven ascending integer coefficients divided by $10^{15}$. The independent coordinate $H_0$ is affine increasing on $-1\le t\le1$. Fix $t$ and vary only $v=(y_0,L,s)$ in a closed maximum-norm cube of radius $\rho=10^{-8}$ around the three remaining predictions $\bar v(t)$. Write $w=G(H_0,\bar v)$.

For each such fixed $t$ the [checker](check.cpp) bounds the free Jacobian $M=[b,c,d]$ on the whole cube. Each entry belongs to a fixed polynomial in $t$ plus a symmetric interval error. **An average along any chord of this cube has the same entrywise enclosure**, since $t$ stays fixed. Consequently the polynomial determinant bound for $B$ applies equally to every such average $\widehat M$. This argument uses the common polynomial part of the entries. It does not infer nonsingularity of averages just from pointwise nonsingularity.

The center integration encloses $w$ separately. The three Cramer numerators with one column replaced by $w$ use entry ranges, while the denominator uses the polynomial lower bound. The [checks](result.txt) enclose every row with
$$
 \det\widehat M > 0.1749,\qquad
 \|\widehat M^{-1}w\|_\infty < 0.353\rho.
$$
Take $\widehat M(v)$ to be the mean derivative from $\bar v$ to $v$. The continuous map $v\mapsto\bar v-\widehat M(v)^{-1}w$ sends the cube strictly inside itself and has a fixed point by Brouwer. Integration along that chord identifies the fixed point as a zero of $G$. If there were two zeros, the average derivative along the chord between them would annihilate their difference, which is impossible. The implicit function theorem now gives a smooth local graph through each zero. Integer evaluation at the endpoints checks equality of the entire predictor at every join. Uniqueness in the identical endpoint cubes and interiority give one smooth graph through all 163 joins.

## 3. Endpoints and fold

Use the [earlier endpoint cubes](../../periodic-fold/PROOF.md) of radius $10^{-22}$ about the first three entries of [start](../../periodic-fold/seeds/start.txt) and [return](../../periodic-fold/seeds/return.txt). Their old fourth entry $6400\gamma=10$ is replaced by $s=0$, leaving the field unchanged at those solutions.

To locate the new fold, enclose $R=(G,D)$ on the cube of radius $r=10^{-22}$ around [the decimal center](fold.txt), now in all four coordinates. Use 320 time panels of order 42 with first and second derivatives. With $C$ the approximate inverse of the midpoint derivative, the checker verifies for each row
$$
 \frac{|(CR(q_{\rm mid}))_i|}{r}
 + \sum_j\sup_{\rm cube}|(I-CR')_{ij}|<1 .
$$
Thus the map $q\mapsto q-CR(q)$ contracts the cube strictly into itself, and $CR'$ is invertible there. Its fixed point is a zero of $R$ in the interior. This gives the quoted strict bounds and $-5.36<H_0<-5.35$.

For each of the three cubes, interval substitution into the inverse affine coordinate and Horner evaluation of all predictions prove containment in the row tubes, including the entire uncertainty in $H_0$. Hence the three certified points belong to the graph in the claimed order.

Differentiating along this graph gives
$$
 \frac{ds}{dH_0}=-D/B,\qquad
 \frac{dD}{dH_0}=-J/B .
$$
For the second identity replace the first column of $(G,D)'$ by its derivative along the graph and expand on that column. The checks give $D<0$ up to $H_0=-5.37$, $D>0$ from $-5.34$ onward and $J<-1.60$ between the two cutoffs. Hence the located zero is the only one, and $s''=J/B^2<0$ there. In particular each $0\le p<p_c$ occurs on both sides between the anchors. The regularity $B>0$ and simple unit multiplier ensure this is an ordinary fold of cycles.

Finally let $P$ be the two-dimensional derivative of first return and $\chi(z)=\det(zI-P)$. The [section projection](../../periodic-fold/PROOF.md) gives $\chi(1)=D/c_x$. All rows give $c_x<0$, $\chi(-1)>0$, $\det P<1$. For $D<0$, both endpoint signs are positive and the determinant bound forces both roots inside the unit disk. For $D>0$, one root lies in $(-1,1)$ and one exceeds $1$. At the fold the second multiplier equals $\det P$ and is enclosed separately in the point check. This proves the stability claims and distinguishes the two cycles at equal $p$.

## 4. Two concrete exponents

The following open intervals enclose the least periods in original time. Each row concerns just the two continued solutions.

| $p$ | Attracting cycle | Saddle cycle |
|---|---:|---:|
| $1/640$ | $(1831.0423,1831.0424)$ | $(1611.5052,1611.5053)$ |
| $1/160$ | $(1783.3052,1783.3053)$ | $(1702.3706,1702.3707)$ |

The examples function in the [driver](verify.py) checks four rational brackets in $H_0$ using the row data. At their endpoints the predicted $s$ values lie on opposite sides of the desired $s=1$ or $4$, each by more than $\rho$. Thus the true graph crosses within each bracket. The checked signs of $D$ identify the two sides. If $[u,v]\subset[-1,1]$ is the corresponding interval in the independent polynomial coordinate and $\sum l_j t^j$ predicts $L$, the value at its midpoint has error at most
$$
 \rho+\frac{v-u}{2}\sum_j j|l_j| .
$$
Multiplication by 128 and rational comparison give the table.

## Reproduction

From the repository root run

~~~sh
python3 -I -B fold-threshold/incidence/verify.py
~~~

This compares the full output with [result.txt](result.txt) byte for byte. The [combined replay](../VERIFICATION.md) includes the proof of the two earlier endpoint cubes. The method uses exact integer interval bounds and a mathematical argument. It has no formal Lean verification.
