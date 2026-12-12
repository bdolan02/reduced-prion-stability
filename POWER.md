# Two logarithmic comparisons with distinct upper and lower coefficients

[The logarithmic proof](LOG_FACE.md) bounded the saturation denominator from below by a fixed constant. Keeping the denominator on each excursion gives a larger interval. For $\sigma=\min(\delta/\mu,\gamma)<1$ the [Lean theorem](PowerGlobal.lean) proves stability and attraction of every positive forward solution whenever

$$
 1<R_0\le\frac1{1-\sigma}.
$$

The same module proves a stronger test at fixed parameters and [a refinement for positive exponents](#a-sharper-test-when-p-is-positive). Lean covers equality in the product test, including the simultaneous endpoint $K_1=K_0=1$. The comparison concerns the same autonomous equations and assumes a positive forward solution.

Use the hypotheses and notation of [the forward comparison](LOG_FACE.md), including $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=1-1/(1+\omega M_pQ_\ast)$. The remaining case has $0<a<1$, $b>0$, $0<\beta<1$, $0<\gamma<1-p$, $0\le p<1$. Zero saturation and the other exponents already have separate proofs. Set

$$
 n=1-p,\qquad \sigma=\min(a,\gamma),\qquad d=b/a,\qquad k=(1-a)d,\qquad A=d+\beta,
$$

$$
 K_0=k/a+\beta/\sigma,\qquad K_1=k/a+\beta n/\gamma.
$$

**Product test.** Stability and attraction of positive forward solutions follow from

$$
 K_1K_0\le1. \tag{1}
$$

One may increase $K_1$ to $k/a+\beta/\gamma$ for a $p$-independent test, or further to $K_0$ to recover the simpler condition $K_0\le1$. In either of these two weaker tests $r$ between $y$ and $z$ suffices. These estimates use the original vector field.

Under (1) the coefficient $K_1$ cannot exceed one, since $0<K_1\le K_0$. If $K_1=1$, then $K_0=1$ and $p=0$ since $\beta>0$ and $\sigma\le\gamma$. This observation lets us use a local energy at the endpoint.

## Upper comparison

Use $f=(1+d-x-by)/k$, $h=x/D-1$, $r=y^p z^n$, $D=1-\beta+\beta r$, $w=\log(y/z)$. We have

$$
 f'=a(y-f),\quad y'=yh,\quad w'=1+h-e^{\gamma w},\quad
 z'\le\gamma(y-z),\quad Dh=A-by-k f-\beta r.
$$

Suppose on an interval that $y,f,z\ge1-V$ with $0<V<1$. Then $h\le H_V=AV/(1-\beta V)$. Put $c_V=a/(a+H_V)$ and $B_V=\log(1+H_V)/\gamma$. The inequalities

$$
 (f-c_Vy)'+a(f-c_Vy)=c_V y(H_V-h)\ge0,\qquad
 (w-B_V)'\le-\gamma(1+H_V)(w-B_V)
$$

hold by the exponential tangent. Therefore $f\ge c_V y$, $w\le B_V$ persist if true initially. Under those bounds,

$$
 f\ge1+\log y-\log(1+H_V/a),\quad
 r\ge1+\log y-nB_V,\quad y\ge1+\log y .
$$

The bound for $r$ follows from $\log r=\log y-nw$. For the $p$-independent version use $r\ge\min(y,z)\ge y e^{-B_V}$.

Since $a\log(1+H_V/a)\le\log(1+H_V)$ by concavity, these give

$$
 Dh\le -A\log y+K_1\log(1+H_V)
 \le -A\left[\log y+\frac{K_1}{\beta}\log(1-\beta V)\right]. \tag{2}
$$

Indeed $\log(1+H_V)=\log(1+dV)-\log(1-\beta V)$ and $\beta\log(1+dV)\le\beta dV\le-d\log(1-\beta V)$. On a tail where the initial filter bounds are unavailable, both comparisons hold up to an arbitrarily small additive slack eventually. For example $f\ge c_V y-\varepsilon$, $w\le B_V+\varepsilon$ cost at most $(k+\beta)\varepsilon$ in (2).

## Lower comparison

From a point with $f,z\le1+W$, $W>0$, suppose $y\le1$ on the following interval, and let $v$ be elapsed time. The linear filters give

$$
 f-1\le W e^{-av},\qquad z-1\le W e^{-\gamma v}\le W e^{-\sigma v}.
$$

In particular $r-1\le\max(z-1,0)$ and $D\le D_+=1+\beta W e^{-\sigma v}$. Positivity of $x$ and $x\ge1-k W e^{-av}$ imply

$$
 -h\le1-x/D_+\le
 \frac{k W e^{-av}}{1+\beta W e^{-av}}
 +\frac{\beta W e^{-\sigma v}}{1+\beta W e^{-\sigma v}}.
$$

The denominator in the first term can be decreased since $\sigma\le a$. Integration bounds the fall in $\log y$ on the entire interval by

$$
 (K_0/\beta)\log(1+\beta W). \tag{3}
$$

## Attraction, including a possible zero lower limit

By the ordinary forward tail estimates in [the earlier proof](LOG_FACE.md), the only possible failure of convergence has $\limsup y=1+U$ and $\liminf y=1-V$ with $U>0$, $0<V\le1$. Begin late enough that $f,z\le1+U+\varepsilon$, and take a still later point where $y>1$. For every subsequent point below one start (3) at the last unit crossing, with $W=U+\varepsilon$. Letting $\varepsilon$ decrease to zero gives $1-V\ge(1+\beta U)^{-K_0/\beta}>0$. This justifies $V<1$ before the upper test. For any $V'>V$ close enough to $V$, the lower bounds $y,f,z\ge1-V'$ hold on a tail. Apply (2) with slack on that tail and use the upper-face test (a uniformly negative $Dh$ near the positive upper limit is impossible). Let $V'\downarrow V$ and the slack tend to zero. Thus

$$
 F(U):=\frac{1-(1+U)^{-\beta/K_1}}{\beta}\le V
 \le G(U):=1-(1+\beta U)^{-K_0/\beta}.
$$

But $c=1/K_1\ge K_0$ and $c\ge1$ by (1) and $K_1\le K_0$. Increasing $K_0$ to $c$ only increases $G$. The function $F$ has derivative $c(1+U)^{-1-\beta c}$, strictly larger than $c(1+\beta U)^{-1-c/\beta}$ for $U>0$, because

$$
 (1+\beta U)^{1+c/\beta}>(1+U)^{\beta+c}
 \ge(1+U)^{1+\beta c}.
$$

The first comparison follows from strict concavity of the logarithm at $0<\beta<1$. Both functions vanish at zero, so $F>G$, a contradiction. As usual, the filters and continuous recovery of coordinates give full attraction.

## Stability by finite comparisons

When $K_1<1$ the formal proof uses the [symmetric first-contact argument](LOG_FACE.md) with $0<L<\beta$ and $2L<1-K_1$. Indeed $(1+L)K_1<1-\beta L$ in this range. For $K_1=1$ use $p=0$ and the local energy

$$
 E=(1-\beta+\beta z)(y-1-\log y)
   +\frac{k}{2a}(f-1)^2+\frac{\beta}{2\gamma}(z-1)^2 .
$$

Write $Y=y-1$, $Z=z-1$, $J=f-1$ and $\Phi=y-1-\log y$. Direct differentiation gives

$$
 E'=-bY^2-kJ^2-\beta Z^2+
 \beta(1-z)(y-z-z'/\gamma)+\beta z'\Phi .
$$

Concavity and $\log(y/z)\ge1-z/y$ imply $0\le y-z-z'/\gamma\le (y-z)^2/y$. For $|Y|<1/2$ the latter is at most $4(Y^2+Z^2)$, and $0\le\Phi\le Y^2/y\le2Y^2$. On a sufficiently small neighborhood we also have $|Z|<\min(b/(8\beta),1/8)$ and $\beta z'<b/4$. Thus the last two terms cost at most $bY^2+\beta Z^2/2$ in total and $E'\le0$. The positive energy minimum on each sufficiently small sphere about $(1,1,1)$ excludes a first contact for data of sufficiently low energy inside the sphere. The Lean proof uses only the derivative along positive orbits and continuity near equilibrium. This energy estimate is local.

### An alternative written argument

The following asymmetric proof works directly with the two comparison inequalities, including when both coefficients equal one.

Choose arbitrarily small $U>0$ and $G(U)<V<F(U)$ with $V<1$. Both heights tend to zero. Start $y,f,z$ strictly in $(1-V,1+U)$, and impose

$$
 f(0)>c_Vy(0),\qquad w(0)<B_V,\qquad
 y(0)>(1-V)(1+\beta U)^{K_0/\beta}.
$$

These are neighborhood conditions since $c_V<1$, $B_V>0$ and the last right side is below one by $V>G(U)$. Until first contact of $y$ with a boundary both filters remain inside, by the linear equations for $f,z^\gamma$. At an upper contact (2) makes $h<0$ by $V<F(U)$. A lower contact contradicts (3) applied with $W=U$ from the last point where $y=1$, or from zero if there was none. In the latter case the additional initial lower bound supplies exactly the needed slack. This proves stability also at equality without appealing to linearization.

## Formal endpoint examples

Take $a=1/10$, $b=1/1620$, $\beta=19/180$, $\gamma=1/8$ and $p=0$. Then $k/a=1/18$, $K_1=9/10$ and $K_0=10/9$. The product is exactly one. The preceding log criterion fails since $K_1>161/180=1-\beta$. The uniform interval also misses this point since $R_0=1630/1449>10/9$.

The declaration `power_example` uses the original parameters $(\lambda,\delta,\mu,\tau,\omega M_p)=(163/1620,1/10,1,180/161,30780/161)$ and proves stability and attraction at $(1,1,1/1620)$. The declaration `power_separation` excludes all eight alternatives of [the preceding combined theorem](LogGlobal.lean). This comparison distinguishes the formal sufficient conditions.

For a simultaneous endpoint take

$$
 (\lambda,\delta,\mu,\tau,\omega M_p,\gamma,p)=(19/180,1/10,1,20/19,180/19,1/10,0).
$$

Here $V_\ast=1$, $Q_\ast=1/180$, $\beta=1/20$ and $k/a=1/2$. Both $K_1$ and $K_0$ equal one. Also $R_0=10/9$ and $(1-\sigma)R_0=1$. The declarations `power_double_endpoint` and `power_double_facts` check this boundary and the failure of the eight earlier tests.

## Uniform threshold and examples

Let $H=R_0-1=A/(1-\beta)$. Then

$$
 H\le\frac{\sigma}{1-\sigma}
 \iff (1-\sigma)d+\beta\le\sigma
 \ \Longrightarrow\ K_0\le1
$$

since $(1-a)/a\le(1-\sigma)/\sigma$. This bound is sharp for uniform validity of the $K_0$ test over all splits at fixed $H$. Indeed $d=H-(1+H)\beta$, $0<\beta<H/(1+H)$, and $K_0$ is affine in $\beta$ with endpoint values $(1-a)H/a$ and $H/[\sigma(1+H)]$.

For the product test a convenient sufficient bound is

$$
 H\le\min\left(\frac a{1-a},\frac2{n/\gamma+1/\sigma-2}\right).
$$

Indeed $(K_1+K_0)/2$ is affine in $\beta$ and both endpoint values are then at most one. At fixed $p$ this can improve the uniform threshold. If the bound must hold for every $p$, the worst $p=0$ gives the original uniform cutoff, which cannot increase for the product test either. When $a\le\gamma$ take the limit $\beta\to0$, and when $\gamma\le a$ take $d\to0$ at $p=0$.

For another strict improvement at a fixed split take $a=1/10$, $\gamma=1/5$, $b=1/100000$, $\beta=3/25$, $p=0$. Then $K_0=1.2009$ and $K_1=.6009$, so only the product passes among these two tests. For an improved uniform cutoff at fixed $p$ take $a=1/5$, $\gamma=1/10$, $p=1/2$. The new sufficient bound is $H\le2/13$, exceeding $1/9$.

## A sharper test when p is positive

The upper excursion in (2) already uses $1-p$. The lower excursion can also use this exponent. In the remaining case $0<a<1$, $0<\gamma<1-p$, $0\le p<1$, $0<\beta<1$, set

$$
 T=k/a=(1-a)b/a^2,\quad B=\beta(1-p),\quad K=T+B/\gamma=K_1,\quad
 \sigma=\min(a,\gamma).
$$

**Theorem.** The equilibrium is Lyapunov stable and attracts every positive forward solution if

$$
 \boxed{\ K(T+B/\sigma)\le1,\qquad K(1+\sigma T)\le1-\beta+\sigma.\ } \tag{4}
$$

[ReducedModel.stability_envelope](PowerGlobal.lean) adds this test to all nine earlier formal alternatives. In particular the old product test is recovered below by choosing $\theta=\beta$. The new test can be strictly stronger for $p>0$.

### Proof with an adjustable coefficient

Choose $B\le\theta\le\beta$. On the excursion below one, $y\le1$ and weighted AM-GM gives

$$
 r-1\le p(y-1)+(1-p)(z-1)\le(1-p)W e^{-\sigma v}.
$$

Consequently $D\le1+\theta W e^{-\sigma v}$. In the lower comparison replace $\beta$ by $\theta$ in the denominator bound and both terms of the integrated estimate. The coefficient becomes $J=T+\theta/\sigma$. This gives

$$
 1-V\ge(1+\theta U)^{-J/\theta}>0 .
$$

The upper comparison still uses $\beta$ and $K$. Require $K\le1$ and

$$
 KJ\le1,\qquad K(1-\theta)\le1-\beta. \tag{5}
$$

Now $c=1/K\ge J$ and $\theta+c\ge1+\beta c$. The same derivative comparison gives strict separation for every $U>0$ because

$$
 (1+\theta U)^{1+c/\theta}>(1+U)^{\theta+c}\ge(1+U)^{1+\beta c}.
$$

The first inequality is strict even when both tests in (5) bind, since $0<\theta\le\beta<1$. The finite stability argument above applies for $K<1$. If $K=1$, (5) forces $\theta=\beta$, and the earlier endpoint argument applies unchanged. These steps are checked by `interpolated_low`, `interpolated_face`, `interpolated_attracts` and `stability_interpolated`.

### Eliminating the choice

Since $K>0$, condition (5) and the bounds on $\theta$ are equivalent to

$$
 \max\{B,1-(1-\beta)/K\}
 \le\theta\le
 \min\{\beta,\sigma(1/K-T)\}.
$$

The first test in (4) forces $K\le1$ since $T+B/\sigma\ge K$. Both lower bounds are therefore at most $\beta$. Requiring each to be at most $\sigma(1/K-T)$ gives exactly (4). Lean checks this equivalence in `interpolation_iff` and `envelope_iff`. It characterizes feasibility of the comparison. No necessity claim for stability follows.

### A whole segment outside the earlier formal alternatives

Take

$$
 (\lambda,\delta,\mu,\tau,\omega M_p)=(23/225,1/10,1,500/409,40950/409),\quad
 1/10\le\gamma\le41/315,\quad p=1-(50/13)\gamma.
$$

Then $V_\ast=1$, $Q_\ast=1/450$, $R_0=4600/3681$, $a=\sigma=1/10$, $\beta=91/500$, $T=1/5$, $B=7\gamma/10$ and $K=9/10$. Both bounds in (5) are equalities at the unique feasible $\theta=41/450$. At the lower end $p=8/13$ and $B<\theta<\beta$. At the upper end $p=409/819$ and $B=\theta$. In (4) the second test binds everywhere and the first binds only at the upper end.

The old product is $909/500>1$ throughout. The logarithmic criterion also fails since $9/10>409/500$. The declarations `envelope_segment` and `stability_envelope_segment` verify every point of the segment, including failure of all nine alternatives in `stability_power` and the stability and attraction conclusions in the original coordinates. This comparison concerns the formal alternatives. Some written sufficient conditions overlap the new result.
