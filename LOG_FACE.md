# How close to the threshold is enough?

For the autonomous equations in [Gabriel (2015)](https://doi.org/10.3934/mbe.2015.12.789), suppose the rates are positive, the saturation coefficient is nonnegative, $\gamma>0$, $p\ge0$ and $R_0=\lambda\tau/(\delta\mu)>1$. Put $a=\delta/\mu$. The following sufficient condition is independent of saturation strength and $p$.

$$
 1<R_0\le 1+\min(a,\gamma).
$$

Under this condition the endemic state is Lyapunov stable and every positive forward solution tends to it. Thus there is no nonconstant positive periodic solution in this interval. The [Lean proof](LogGlobal.lean) assumes a solution defined on the whole forward half-line. It concerns only the autonomous ODE. The unrestricted case remains open here.

## Two stronger tests

The declarations `stability_log_threshold`, `stability_log_weighted` and `stability_log` in `ReducedModel` give successively more general tests. First, the displayed interval implies both

$$
 (1-a)(R_0-1)\le a,\qquad (1-p)(R_0-1)\le\gamma.
$$

The earlier [exponent and rate theorem](UNIFORM.md) handles zero saturation, $p+\gamma\ge1$ or $a\ge1$. In the remaining range define

$$
 b=Q_\ast/V_\ast,\quad \beta=1-\frac1{1+\omega M_p Q_\ast},\quad
 d=b/a,\quad k=(1-a)d,\quad A=d+\beta,\quad \alpha=1-\beta.
$$

Here $0<\beta<1$ and $0<a,\gamma<1$. The equilibrium relations give $R_0=(1+d)/\alpha$. Multiply the two preceding inequalities by $d/a$ and $\beta/\gamma$ respectively and add. After division by $R_0-1$ this gives the more general sufficient condition

$$
 \boxed{K:=\frac{k}{a}+\frac{\beta(1-p)}{\gamma}\le\alpha.}
$$

The proof below starts here. The new point relative to [the earlier filter argument](FILTERS.md) is to compare an upper bound on the logarithm of the maximum with the total loss in the logarithm on each downward excursion. This avoids multiplying the criterion by an a priori upper bound on the maximum.

## Forward variables

Use normalized time $\mu t$, with $x=V/V_\ast$, $z=Q/Q_\ast$, $y=W^{1/\gamma}z$, $r=y^p z^{1-p}$, $D=\alpha+\beta r$, $h=x/D-1$ and $f=(1+d-x-by)/k$. Direct differentiation gives

$$
 y'=yh,\qquad f'=a(y-f),\qquad z'=z[(y/z)^\gamma-1],
$$

$$
 Dh=A-by-kf-\beta r=A(1-y)+k(y-f)+\beta(y-r). \tag{1}
$$

The [forward comparisons](SquareGlobal.lean) bound $y$ from above and place $y,f,z,r$ eventually in every enlarged interval $[m-\epsilon,M+\epsilon]$ with $M=\limsup y$ and $m=\liminf y$. The linear filter $f$ may start negative.

If $M>1$ and $m\ge1$, then near $M$ the strictly negative contribution from $-b(y-1)$ in (1) forces $h$ uniformly negative for all sufficiently late times in that strip. This contradicts the upper limit. Likewise $m<1$ and $M\le1$ would force $h$ uniformly positive near $m$, which contradicts the lower limit by comparison of $\log y$, even if $m=0$. The denominator is bounded above on the tail in both arguments. It remains to exclude

$$
 M=1+U>1,\qquad m=1-V<1,\qquad 0<V\le1.
$$

## Upper limit

For every $\epsilon>0$, (1) and $D\ge\alpha$ give $h\le H=A(V+\epsilon)/\alpha$ eventually. Put $g=\log y-f+1$ and $w=\log y-\log z$. The inequalities $\log y\le y-1$ and $e^{\gamma w}\ge1+\gamma w$ imply

$$
 g'+ag\le h,\qquad w'+\gamma w\le h.
$$

Consequently $g\le H/a+\epsilon$ and $w\le H/\gamma+\epsilon$ eventually. Using $r-1\ge\log r=\log y-(1-p)w$ in (1) yields

$$
 Dh\le -A\log y+K H+(k+\beta)\epsilon.
$$

If $\log M>V$, take $\epsilon$ sufficiently small. Since $K\le\alpha$, this forces $h$ uniformly negative near $M$, which is impossible. Thus **$\log(1+U)\le V$**.

## Last crossing and lower limit

Fix $\epsilon>0$ and start after $f,z\le1+U+\epsilon$ hold permanently. Since $M>1$, some later value of $y$ exceeds one. For each subsequent time with $y<1$, continuity and compactness give a last crossing of one. Write $v$ for elapsed time from that crossing. Over this interval $y\le1$ so

$$
 f-1\le(U+\epsilon)e^{-av},\qquad z-1\le(U+\epsilon)e^{-\gamma v}.
$$

The second bound uses concavity to get $z'\le\gamma(y-z)$. The weighted arithmetic mean bounds $r-1\le(1-p)(z-1)$. Write $q_+=\max(q,0)$. When $D\ge1$ use (1), and when $D\le1$ use $x/D\ge x>0$. In both cases

$$
 h\ge -k(f-1)_+-\beta(1-p)(z-1)_+ .
$$

Integrating from the crossing gives $\log y\ge-K(U+\epsilon)$. Lean proves this by differentiating an explicit comparison function. Above one the same lower bound is automatic. Passing to the lower limit gives $m\ge e^{-KU}\ge e^{-U}$. Hence

$$
 \log(1+U)\le V\le 1-e^{-U}<\log(1+U).
$$

For the strict inequality, $\log(1+U)+e^{-U}$ starts at one and has positive derivative for $U>0$ since $e^U>1+U$. This contradiction proves $y\to1$. The filters tend to one, so the original state tends to the endemic equilibrium.

## Lyapunov stability, including equality

Choose arbitrarily small $0<L<\beta$. Until a first contact of $y$ with $1\pm L$, the filters stay in the same band if started inside it. Then $|h|\le Q=AL/(1-\beta L)$. Write $B=1+L$. Use the differential equations for $f-y$ and $y-f$, the inequality $(z-y)'+\gamma(z-y)\le-yh$ and the preceding bound on $w'+\gamma w$. For initial data sufficiently close to equilibrium the following strict inequalities hold initially and persist up to contact.

$$
 |f-y|<BQ/a,\qquad z-y<BQ/\gamma,\qquad w<Q/\gamma .
$$

The inequalities $r-y\le(1-p)(z-y)$ and $y-r\le(1-p)yw$ give $|r-y|\le(1-p)BQ/\gamma$. The correction to the inward term $A(1-y)$ in (1) has magnitude at most $BKQ$. But

$$
 BK\le(1+L)(1-\beta)<1-\beta L
$$

because $L<\beta$. Thus $BKQ<AL$, and the derivative of $y$ points strictly inward at either contact. This excludes a first exit. Continuous recovery of the original coordinates proves Lyapunov stability.

## An endpoint outside all seven previous formal alternatives

Take $a=1/10$, $\gamma=1/100$, $p=0$, $b=1/900000$ and $\beta=99/10000$. Then $k/a=1/10000$ and $\beta/\gamma=99/100$, which give $K=\alpha=9901/10000$. A realization is

$$
 (\lambda,\delta,\mu,\tau,\omega M_p)=
 (90001/900000,1/10,1,10000/9901,89100000/9901).
$$

Here $V_\ast=1$, $Q_\ast=1/900000$ and $R_0=90001/89109>1+1/100$. The simple uniform interval alone misses this example. `log_example` proves the conclusion at the stated center. `log_separation` checks the new condition and excludes all seven alternatives of [the preceding combined theorem](WideGlobal.lean). This separates sufficient conditions. It does not establish an optimal stability boundary.
