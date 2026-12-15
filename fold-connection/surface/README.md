# A disk of periodic solutions and its closed level curves

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

Fix the rates, section and notation of [the fold theorem](../README.md). Write $s_f(r)=640p_f(r/6400)$, $r_m=6400\gamma_m$, $s_m=640p_m$, and $r_\pm=6400\gamma_\pm$ for the two zeros of $s_f$.

## Theorem

There is a compact connected component of nonconstant positive periodic orbits, with the exponents allowed to vary over $\gamma>0$, $p\ge0$. Identify time shifts and use the topology of the parameters together with Hausdorff distance of the whole orbit images. The component is a **disk** with smooth marked coordinates. Its parameter projection is precisely

$$
 \gamma_-\le\gamma\le\gamma_+,\qquad 0\le p\le p_f(\gamma).
$$

* Strictly below the upper curve, including $p=0$, this component contains two cycles at each parameter. One attracts and the other is a saddle. Both are hyperbolic. On the upper curve the two coalesce in a single fold cycle.
* Fix any $0\le p<p_m$. As $\gamma$ varies, the orbits in this component form a smooth isolated circle, also called an isola. The two folds on that circle occur at the two solutions of $p_f(\gamma)=p$. The attracting and saddle parts are the two open arcs between the folds.
* At $p=p_m$ the circle shrinks to the one orbit at $\gamma_m$. For $p>p_m$ the component contributes no cycles. At $p=0$ the circle is the boundary of the disk.

The component includes both of the earlier continued families at [$p=0$](../../periodic-fold/CONTINUATION.md) and [$\gamma=1/640$](../../fold-threshold/incidence/README.md). In particular, the [attracting cycle identified by the earlier return tube](../../periodic-fold/ROW00.md) at the counterexample parameters and the fold cycle at first loss of global attraction belong to the same family. The count of two is exact **within this component**. It supplies a lower bound on the number of periodic orbits in the equations. In the interior of the projected region there are at least two attractors, the equilibrium and the attracting cycle.

A shorter independent check of the top part uses [one rectangle](cap.out) and the original 48-segment connection. It suffices for every circle with $p_0\le p<p_m$, where $p_0=p_f(1/640)$. The full disk uses the extended fold path and the [larger cover](links.out).

## 1. Covering a surface, including its seams

In the [marked shooting equations](../README.md#1-the-marked-equations), use $(r,H_0)$ as free variables and solve $G=0$ for $w=(y_0,L,s)$. Write the height as $s=S(H_0,r)$. The ambient extension permits either sign of $s$. The full cover uses

$$
 h=H_0+(r-10)/5.
$$

This shear leaves differentiation in $H_0$ at fixed $r$ unchanged. Divide $5.3\le r\le13.7$ into closed slabs. Within each slab the tiles cover a full closed interval in $h$ and consecutive slabs overlap in a nonempty interval of $h$ at their common $r$. The outer limits in $h$ can vary from one slab to the next.

On each tile, use the [specified polynomial predictor](tiles.txt) for $w$ and a free cube of radius $\rho=10^{-8}$ about it. The [interval checks](tiles.cpp) provide these facts at every parameter in the closed tile.

1. $B_s=\det[G_y,G_L,G_s]>0$ for every mean derivative in $w$ on a chord of that cube. The normalized correction in [the mean derivative argument](../README.md#3-continuation-joins-and-uniqueness-in-the-verified-neighborhoods) is below $1/2$. Thus the unique solution lies within $\rho/2$ of the predictor and extends locally by the implicit function theorem.
2. If $D=0$ is possible, $J<0$ at all the zeros of $G$ in the tile. The calculation may use the smaller cube from the verified correction bound. Throughout the graph, $D>2H_0$, $H_0<0$, and $c_x<0$. The same positivity and least-period checks as for the fold apply.
3. At the lower $h$ edge of the slab, $D<0$ and $S<0$. At the upper edge, $D>0$ and $S<0$. The edge tests include the ends.

The [rational checks](links.py) verify the tile layout, the boundary flags and all the overlapping faces. For corresponding parameters the neighboring predictors differ by less than $\rho/2$ in each component. A root within $\rho/2$ of one center therefore belongs to both uniqueness cubes. The implicit functions agree on the overlaps and in neighborhoods of these roots. This applies also when a face of one tile meets only a subinterval of another. The [arithmetic details](../ARITHMETIC.md) describe the numerical enclosures.

## 2. Exactly one fold in each vertical slice of the surface

As in [the determinant calculation](../README.md#2-detecting-and-orienting-a-fold), $S_H=-D/B_s$ and the derivative of $D$ along the graph at fixed $r$ is $-J/B_s$. Every zero of $D$ therefore crosses strictly from negative to positive as $H_0$ increases. The edge signs give at least one such crossing. There cannot be two, since two increasing crossings would require an intervening zero without a strictly positive derivative. Thus there is a unique fold at $H_f(r)$, and $S$ increases strictly before it and decreases strictly after it.

At a seam of two slabs the greater of the two lower edges has $D<0$, and the smaller of the two upper edges has $D>0$. Both statements hold on the common graph. The unique maximum belongs to the overlap. The heights at both edges of that overlap are negative, so every point at height $s\ge0$ lies strictly inside the overlap in $h$. Hence the jumps in the auxiliary domain introduce neither holes nor new nonnegative levels. In particular the folds fit together across the entire $r$ interval.

The full earlier fold box at $r=10$ belongs to the chart by [exact inclusion](links.out). Its $G$ zero coincides with the unique root for the associated $(H_0,r)$. The fold graph of this surface and the [continued curve](../README.md) agree there. Equality of these two graphs is closed by continuity and relatively open by the nonsingularity of the augmented derivative $J$ at a common point. They coincide everywhere. This step identifies the maximum height with the already verified $s_f(r)$, even where it is negative.

It follows that at any nonnegative height below $s_f(r)$ there are two roots, one on either side, by strict monotonicity and the negative heights at the outer edges. Their different $H_0$ values and the single mark per circuit distinguish the orbits. At the maximum there is one. Above it there are none in the covered family.

## 3. Transverse stability throughout the surface

For the scaled field $F$ of the [fold proof](../README.md#1-the-marked-equations), differentiation gives

$$
 \operatorname{div} F =
 -m-128\gamma W-\frac{mE}{1+mK}
 -\frac{pK(1+mH-m^2E)}{(1+mK)^2}.
$$

For $p\ge0$ this is strictly negative. The variational determinant over a period is the exponential of the divergence integral by Liouville's formula. The flow direction has multiplier one and the induced quotient map is conjugate to the section derivative $P$. Thus $0<\det P<1$ on every physical cycle under consideration.

At the mark,

$$
 -c_x+H_0=\frac{mE+K(1+mH_0)}{1+mK}>0.
$$

Consequently $2c_x<2H_0<D$. For $D<0$, $\chi(1)=D/c_x$ lies in $(0,2)$ and $\chi(-1)=2(1+\det P)-\chi(1)>0$. Together with $0<\det P<1$ these inequalities put both roots of $\chi$ in the open unit disk. For a complex conjugate pair this follows from the product. For real roots, a root at or beyond either endpoint would contradict the two signs or the product. For $D>0$ one has $\chi(0)>0>\chi(1)$ and a positive leading coefficient, giving one multiplier in $(0,1)$ and another above one. The equality case was verified in the fold proof. The [period comparison](../QUANTITATIVE.md) also separates the two branches by their least periods. The attracting branch has the longer period for every pair below the fold.

## 4. Global coordinates on this component

On the represented region of nonnegative heights define

$$
\begin{aligned}
 u&=\operatorname{sgn}(H_0-H_f(r))\sqrt{s_f(r)-S(H_0,r)},\\
 v&=\operatorname{sgn}(r-r_m)\sqrt{s_m-s_f(r)} .
\end{aligned}
$$

Each expression takes value zero on the corresponding equality set. For the first, the radicand divided by $(H_0-H_f)^2$ is smooth and positive near the fold by Taylor's formula with integral remainder and $S_{HH}<0$. The corresponding quotient for $v$ is positive at $r_m$ because $s_f''(r_m)<0$. Thus both coordinates are smooth including at their zeros, with $u_H>0$ and $v_r>0$ there. The strict derivative signs in §§1–2 and in [the fold proof](../README.md#4-the-projected-maximum) give the same inequalities elsewhere.

The new coordinates satisfy

$$
 \boxed{\ s=s_m-u^2-v^2.\ }
$$

As $r$ ranges from $r_-$ to $r_+$, $v$ ranges strictly increasingly from $-\sqrt{s_m}$ to $\sqrt{s_m}$. For that $r$, $u$ covers exactly $[-\sqrt{s_f(r)},\sqrt{s_f(r)}]$ in increasing order. The derivative test gives a smooth inverse in local extensions at the boundary as well. Thus the marked solutions at $s\ge0$ form a smooth disk, and each fixed height below its maximum cuts out a circle. On $u<0$ the cycles attract, and on $u>0$ they are saddles. The diameter $u=0$ is the connected arc of folds.

The parameter and orbit-image map from this disk is continuous by smooth dependence and the finite continuous periods. It is one-to-one by the single mark property. Compactness of the disk and the Hausdorff topology give a homeomorphism onto its image. Smoothness is understood in the marked coordinates.

## 5. Why other periods do not enter this component

We give the local argument because uniqueness for shooting times near one period alone would leave open sequences of periodic orbits with much longer periods. Consider any cycle on the disk. The parameter-dependent state chart and its inverse preserve convergence in Hausdorff distance on compact neighborhoods of that orbit by joint continuity. Take a closed transverse disk about its mark small enough to meet that cycle only at the mark. For nearby parameters there are smooth forward and backward section maps at times near plus and minus its period. Use a smaller convex neighborhood in the section where both maps are defined, with images in the larger disk. The following estimates hold there after shrinking it and the parameter range.

A periodic orbit sufficiently close in Hausdorff distance has a nonempty finite set $A$ of hits on the closed disk, all in the smaller neighborhood. Existence follows from a flow box at the mark and closeness to it. Exclusion of the rest of the disk follows by its positive distance from the given compact orbit. Finiteness follows from transversality, compactness and periodicity. The forward map sends $A$ into itself, and the backward hits give predecessors in $A$. The maps are local inverses on these hits by the unique section time near one period. Thus the forward map permutes $A$.

At an attracting cycle choose a norm in which the linear return has operator norm below one. For the derivative $T$ with spectral radius below one, take $\|z\|_*=(\sum_{j\ge0}\|T^jz\|_2^2)^{1/2}$. The series converges and the square of this norm drops by $\|z\|_2^2$ under $T$, giving strict contraction by compactness of the unit sphere. The return remains a contraction locally, so a finite invariant set has just one point.

At a saddle or fold choose eigenvector coordinates with linear return $\operatorname{diag}(\lambda,\nu)$, $\lambda\ge1$ and $0<\nu<1$. Keep every entry of the derivative within $\epsilon$ of that matrix, with $\nu+2\epsilon<1$ and $\nu+2\epsilon<\lambda-2\epsilon$. For a difference $(a,b)$ satisfying $|b|\le|a|$, the averaged derivative on the chord preserves this cone and the sign of $a$ for distinct inputs. Outside the cone the new second coordinate has modulus at most $(\nu+2\epsilon)|b|$. If a pair in $A$ were outside the cone, every pair of predecessors would be outside, with unbounded growth of the second difference backwards. This contradicts boundedness. Thus first coordinates strictly order $A$ and the permutation preserves that order. Every hit is fixed.

In both cases the nearby orbit therefore closes at a time near the original period. Its mark is a solution of $G=0$ close to the original shot. Since $B_s>0$, local uniqueness puts it on the same surface. The verified negative heights at auxiliary boundaries and the extensions across seams ensure every such point with $s\ge0$ lies on the disk. This is a local argument about the whole orbit, and makes no assertion about an orbit that merely passes close to the section before a distant excursion.

The disk is consequently open relative to the space of periodic orbits with the stated parameters. It is also compact and closed, and connected, hence is a connected component. Each fixed-$p$ circle, and the single point at the top, are components in their respective slices. The two earlier continued arcs meet the disk at their certified folds. Each is connected in this topology and therefore belongs entirely to this component.

## 6. Short validation near the maximum

This part can be read independently of the full tiling. Use $9.8\le r\le10$ and

$$
 \left|H_0+5.355+0.195(r-10)\right|\le0.024 .
$$

The [single-patch proof](cap.out) uses predictor [cap.txt](cap.txt), radius $4\cdot10^{-10}$ and normalized correction below $0.269$. It verifies $B_s>0$, $J<0$, $D>2H_0$ and opposite $D$ signs at the two boundaries in $H_0$. The upper bounds on **both** boundary heights are less than $4.52144<s_0=640p_0$. The [earlier box](cap_links.out) at $r=10$ is contained. The same uniqueness argument identifies the fold here with the first 48 segments of the continuation. The rising crossing at $r=6400\gamma_a$ is strictly above $9.82$, so the maximum height at $r=9.8$ is below $s_0$.

Restrict the parameter space here to $p\ge p_0$ and apply §§2–5 with the height floor $s_0$ in place of zero. At $r=10$ the only point with $s\ge s_0$ is the fold itself. In a local extension just to its right $s_f<s_0$ by the strictly negative slope. Thus that face also poses no obstacle to isolation at fixed $s_0$. This proves the entire family of circles from $p_0$ up to, but excluding, $p_m$, and the isolated maximum at equality. This shorter proof is independent of the 37 descending segments and the large two-dimensional sweep.

## 7. Interpretation

These claims concern [Pierre Gabriel's theoretical equations](https://arxiv.org/abs/1406.1807). [Taprooted](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) gave the earlier counterexample, parameters and scaled coordinates. We acknowledge 147as001's numerical return analysis. Our contribution here joins the continuations into one component and verifies its shape and stability. The component does not rule out additional periodic or aperiodic invariant sets elsewhere. This is a computer-assisted mathematical result, without a new Lean proof, empirical interpretation or claim of external peer review.
