# A rate condition after entry into a bounded region

## The result

Use the assumptions and normalized variables of [the uniform threshold](UNIFORM.md), including $R_0>1$. Write

$$
 a=\delta/\mu,\qquad b=Q_\ast/V_\ast,\qquad
 \alpha=\frac1{1+hQ_\ast},\qquad \beta=1-\alpha,\qquad h=\omega M_p.
$$

[ReducedModel.stability_family](BoxFamily.lean) proves Lyapunov stability of the endemic equilibrium and convergence of every positive forward solution of the autonomous equations for **every $p\ge0$ and $b>0$** if there exists $u$ such that

$$
0<u\le\tfrac12,\qquad a\ge u,\qquad
\gamma\ge 1-u,\qquad \beta\le\tfrac23 u^2.
$$

For instance, $u=1/4$ gives $a\ge1/4$, $\gamma\ge3/4$ and $\beta\le1/24$. The result reaches arbitrarily small rate ratios while requiring smaller saturation and a larger exponent. For fixed $p+\gamma<1$, the small-rate limit remains open in general. The proof assumes a positive forward solution, as in the [comparison with proposal 32](FORMAL.md).

## The more general test

[ReducedModel.stability_box](BoxGlobal.lean) combines the preceding formal results with the following sufficient condition, defined in Lean as `ReducedModel.boxCondition`. Require $1-\gamma\le a$. Choose $T>1$, $M>N>1$ and $L$ satisfying

$$
1+b/a<L<\min\{\alpha T^\gamma,\ \alpha+(b+\beta/T)N\},\qquad
\beta M\le a(1+\gamma)(\alpha+\beta M). \tag{1}
$$

The last inequality permits equality. Only the case $0<a<1$, $0<\beta<1$, $p+\gamma<1$ needs a new argument. The rest follows from [the earlier results](UniGlobal.lean).

In ordinary mathematics one can eliminate three auxiliary variables. Let $S=1+b/a$ and $T_0=(S/\alpha)^{1/\gamma}$. It suffices to find $M$ satisfying the last inequality in (1) with

$$
 M>\frac{S-\alpha}{b+\beta/T_0}.
$$

Indeed the right side is greater than one when $a<1$. Choose $N$ strictly between it and $M$, increase $T$ slightly from $T_0$, then choose $L$ in the open interval of (1). Conversely (1) implies this strict inequality by $T>T_0$. This elimination is a written observation. The Lean proof uses the witnesses directly.

## Entry and retention

Let $D=\alpha+\beta y^p z^{1-p}$, $P=x/D$ and $Z=z^\gamma$. We have $x'=a(1-x)+b(1-yP)$, $y'=y(P-1)$ and $Z'=\gamma(y^\gamma-Z)$. Use the region

$$
 x+by<L,\qquad (y/z)^\gamma<T^\gamma,\qquad y<N,\qquad Z<M^\gamma.
$$

[The entry argument](BoxEntry.lean) establishes the inequalities in order. Each is then preserved. The sum has derivative at most $a+b-a(x+by)$, strictly negative above the first boundary with a fixed margin. Once inside, $P\le L/\alpha<T^\gamma$. The [ratio](BoxRatio.lean) $W=(y/z)^\gamma$ satisfies $W'=\gamma W(P-W)$ and therefore enters the second interval. It follows that $z\ge y/T$, so $D\ge\alpha+(\beta/T)y$ by $0\le p\le1$. For $y\ge N$ we obtain

$$
 P\le\frac{L-bN}{\alpha+(\beta/T)N}<1.
$$

This gives a strict negative upper bound on $y'$ while $y\ge N$. To see retention, put $m=\beta/T$. The sum estimate implies

$$
 (N-y)' + \frac{(b+m)N}{\alpha+mN}(N-y)
 \ge \frac{\alpha(b+m)(N-y)^2}{(\alpha+my)(\alpha+mN)}.
$$

Finally $Z'\le\gamma(N^\gamma-Z)$ gives entry below $M^\gamma$ and retention. The equilibrium lies strictly inside all four intervals. The entry time can depend on the trajectory.

## Strict decrease

Keep the [two-weight energy](UNIFORM.md), with $\kappa=a/(1-a)$, $\ell=b/\kappa$, $Y=y-1$, $F=-(x-1+bY)/\ell$, $G(y)=y^\gamma-1$, $A=YG(y)$ and $H(f)=\int_1^f G(t)\,dt$. Once inside, $y,z\le M$ and [the slope estimate](BoxBudget.lean) gives

$$
 C=-D'/D=\frac{D-\alpha}D[1-pP-(1-p)(y/z)^\gamma]
 < \frac{\beta M}{\alpha+\beta M}\le a(1+\gamma)\le 2a.
$$

This holds throughout the closed bounds $y,z\le M$ in the region $x\ge0$, $y,z>0$. After removing the nonnegative remainder $\beta R/\ell$ from $-DU'/\ell$, the cost on $F\le0$ is

$$
 \kappa A+F(G(y)-\gamma Y)+\gamma F^2(1-C/(2a)).
$$

Each term is nonnegative by concavity and the last is positive for $F\ne0$. On $F>0$, with $f=1+F$, multiply the cost by $\gamma$ and apply the tangent at $y$. The result is at least

$$
 (\gamma\kappa-1+\gamma)A+\gamma Y-G(y)+(1+\gamma-C/a)H(f)>0.
$$

Indeed $a\ge1-\gamma$ is equivalent to $\gamma\kappa\ge1-\gamma$. The last term is strictly positive. For $F=0$ and $y=1$, the remainder is positive unless $z=1$, in which case $x=1$ as well.

[Compact trapping](BoxCompact.lean) now follows from the same energy lower bound, sum estimate and linear filter as in the earlier proof, intersecting the trap with $y,z\le M$. Nearby initial states share a compact trap from time zero. For an arbitrary solution shift time to entry before applying the strict energy argument. [The last step](BoxGlobal.lean) transfers stability and convergence to the original variables.

## Explicit witnesses for every coupling ratio

For the stated family let $r=b/u$, $N=2/u$, $M=9/(4u)$ and $L=1+3r/2$. Then $N\ge4$, $\beta\le1/6$ and $\gamma\ge1/2$. Since $a\ge u$, we have $L>1+b/a$. Also $\beta M\le3u/2\le a(1+\gamma)$ and $\alpha+\beta M\ge1$.

* If $r\le1/3$, choose $T=4$. Then $L\le3/2<5/3\le\alpha T^\gamma$ and $\alpha+(b+\beta/T)N\ge 1+2r>L$.
* If $r>1/3$, choose $T=(2L)^{1/\gamma}$. Then $\alpha T^\gamma>L$ and $\alpha+bN=1-\beta+2r>L$.

This derivation uses the [two-filter bounds](FILTERS.md) and the signed coordinate in [the earlier formal proof](UNIFORM.md). The [variable weight argument](ADAPTIVE_JOINT.md) gives additional written sufficient conditions on compact limit sets. No general necessity or priority is claimed.
