# A continuous ratio weight for differential areas

This written proof extends the uniform interval above $R_0=1$ for [the autonomous equations](NOTE.md). It uses the two-filter coordinates and the exact skew cancellations in [the earlier area proof](COMPOUND.md). [Sy-Zhang's draft](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/221) investigated the second additive compound and state-dependent weights. The step here is to choose the common multiplier with a continuously varying logarithmic slope.

## The interval

Use the [normalized positive autonomous system](FILTERS.md) with $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=\omega M_pQ_\ast/(1+\omega M_pQ_\ast)$. Assume $0<a<1$, $b>0$, $0<\beta<1$, $p\ge0$, $\gamma>0$. Set

$$
 R=R_0=\frac{1+b/a}{1-\beta}>1,\qquad
 \rho=1-1/R,\qquad S=2(1-a-\gamma)_+ .
$$

The equilibrium is Lyapunov stable and attracts every positive trajectory if

$$
 \boxed{\ (1-1/\sqrt R)^2\le 2a,\qquad
 S(R-1)+(\sqrt{\gamma R}-1)_+^2\le 2\gamma.\ } \tag{1}
$$

Here $u_+=\max(0,u)$. This is independent of $p$ and of the split of $R$ between $b$ and $\beta$.

In particular it suffices to have

$$
 \rho\le\min\{1-\gamma,\ \gamma/(1-a),\ \sqrt{8a}-2a\}
 \qquad (0<a\le1/2).
$$

For $1/2<a<1$ use the first two terms alone. Indeed for $\gamma R\le1$ the second condition in (1) is exactly $(1-a)\rho\le\gamma$, valid also when $S=0$. The first is automatic for $a\ge1/2$.

The simpler interval strictly improves $\rho\le\min(a,\gamma)$ from the [product comparison](POWER.md) whenever $0<\gamma<1/2$. The union of (1) with a previously unrestricted case strictly improves that interval for all $0<a<1,0<\gamma<1$. At $\rho=\min(a,\gamma)$ the first inequality is strict. The second is strict if $\gamma R\le1$. Otherwise, if $S=0$ and $a,\gamma$ are both close to one, the direct area test need not hold, but $a+\gamma\ge1$ with $\gamma>1/2$ is already covered for all $R$ by [the earlier weighted estimate](HOLDER.md). For $S>0$ and $\gamma R>1$, necessarily $\rho>1-\gamma>a$, impossible at this endpoint. Thus the strict improvement takes the union with this prior unrestricted case.

For $a=1/100$ and $\gamma=1/4$, (1) permits the entire interval $1<R\le99/74$ uniformly over all splits and exponents $p$. At its upper endpoint $\rho=25/99$ and $25/99+1/50<7/25<\sqrt{8/100}$, whereas the earlier uniform interval ends at $100/99$.

For a concrete example take $a=1/100$, $\gamma=1/4$, $b=1/1000$, $\beta=7/40$, $p=0$. Then $R=4/3$ and $\rho=1/4$. The first left side is $7/4-\sqrt3<1/50$ and the second is $37/75<1/2$. The product coefficients are $K_1=9.9+.7$, $K_0=9.9+17.5$. This example lies outside the earlier uniform, box, quarter, ratio and square tests. Neither the large-coupling nor the half- or third-rate written theorems apply. There is no assertion of exclusion from nonquantitative existence arguments.

## Area calculation

Assume $p+\gamma<1$, since the other powers are already known. Put $d=1-p$, $L=1+p-\gamma$, and retain the notation

$$
 r=y^p z^d,\quad D=1-\beta+\beta r,\quad P=x/D,\quad
 w=(y/z)^\gamma,\quad h=P-1,\quad j=w-1,\quad
 \sigma=\beta r/D,\quad c=by/D .
$$

The affine filter $f$ satisfies $f'=a(y-f)$, and
$x=1+b/a-by-b(1-a)f/a$. Work on the convex domain in $(\log f,\log y,\log z)$ given by $x>0$, restricted to $w\le R$. The latter is a half-space. As in [the area proof](COMPOUND.md) the compact omega-limit set lies there, since $f$ is a positive exponential average on bounded complete trajectories, $P<R$, and $w'=\gamma w(P-w)$ at a maximum of $w$ forces $w=P$. This identity gives forward invariance as well.

If $S=0$ and $\gamma>1/2$, [the earlier weighted estimate](HOLDER.md) already applies. Indeed $1-p-\gamma\le 2a+b$ and its shape parameter $(1-2p-\gamma)/\gamma$ is below one. Hence in the argument below $S=0$ implies $\gamma\le1/2$.

Define

$$
 q(w)=\min\{\max(d-2a,\gamma),1/w\}-\gamma,\qquad
 \eta=S-q(w).
$$

Use the tangent scaling of [the area proof](COMPOUND.md) without alteration, multiplying its common weight $G$ by

$$
 D^{-1}y^S\exp\left(-\int_1^w q(v)\frac{dv}{\gamma v}\right).
$$

The weight is positive and continuously differentiable, including at the change of slope. Its additional logarithmic derivative is
$-\sigma(ph+dj)+\eta h+q j$. The three doubled area rates of equation (3) of [the area proof](COMPOUND.md) thus become

$$
\begin{aligned}
 E_{13}&=-2(a+\gamma)+(\eta-1)h+qj-\sigma(ph+dj),\\
 E_{23}&=-2\gamma-2c-2p\sigma P+\eta h+qj,\\
 E_{12}&=-a-c-(a+b)/x+(L-\eta)(1-P)-p\sigma(1+P)
                  +(q+\gamma-d+d\sigma)j .
\end{aligned}
$$

## Signs

First $q\le S$ since a positive $q$ is bounded by $d-2a-\gamma\le 2-2a-2\gamma$, so $\eta\ge0$. Since $P<R$,

$$
 \eta h+qj\le S(R-1)-q(R-w).
$$

A negative $q$ equals $1/w-\gamma$, and $(\gamma-1/w)(R-w)\le(\sqrt{\gamma R}-1)^2$ by AM-GM. It occurs only when $\gamma R>1$. By (1) this proves $E_{23}<0$.

Write $T=L-\eta$. From $S\ge 2-2a-2\gamma$, $(a+b)/x>a$ we have

$$
 E_{12}< -T P+(q+\gamma-d)w+\sigma(dw-1-pP). \tag{2}
$$

Always $q+\gamma\le d$ and $(q+\gamma)w\le1$. If $T\ge0$ the bound is nonpositive by the two endpoints $\sigma=0,1$. If $S=0$ then $\eta\le\gamma\le L$, so $T<0$ requires $S>0$. In that case

$$
 t=-T=d-2a-\gamma-q=d-2a-1/w>0.
$$

Now $P<(1-\sigma)R$ follows from $P=(1-\sigma)x/(1-\beta)$. Dropping $-p\sigma P$ in (2), the right side is at most

$$
 (1-\sigma)(tR+1-dw).
$$

Here $tR+1-dw=R[(d-1/w)(1-w/R)-2a]\le0$, since
$(d-1/w)(1-w/R)\le(1-1/w)(1-w/R)\le(1-1/\sqrt R)^2$ by AM-GM. This proves $E_{12}<0$. At fixed $p$, the same argument permits weakening the first inequality in (1) to $(\sqrt d-1/\sqrt R)_+^2\le2a$. Indeed if $dR\le1$ then $d-1/w\le0$ throughout, and otherwise the AM-GM bound on $(d-1/w)(1-w/R)$ is $(\sqrt d-1/\sqrt R)^2$.

Finally,

$$
 E_{13}\le -1+(\eta-1)P+qw+\sigma(1-pP-dw).
$$

If $\eta\le1$ both endpoints are nonpositive and $\sigma=0$ gives a strict inequality since $qw\le1-\gamma w$. If $\eta>1$ we necessarily have $S>0$ and $q\ge0$. Indeed $S=0$ implies $\eta\le\gamma<1$. When $S>0$ and $q<0$, (1) gives $(1-a)\rho\le\gamma$, hence

$$
 \eta=2-2a-\gamma-1/w\le 1-2a+\rho-\gamma\le 1-2a+a\rho<1 .
$$

Use $P<(1-\sigma)R$, drop $-p\sigma P$ and interpolate the resulting affine upper bound between its two endpoints. At $\sigma=1$ it is $(q-d)w<0$. At $\sigma=0$ it is

$$
 -1+(\eta-1)R+qw\le -1+(S-1)R=(\rho-2a-2\gamma)R<0
$$

by $\rho-\gamma\le a\rho$. This finishes the strict signs.

The compactness, cone and Stokes proof in [the area proof](COMPOUND.md) now applies verbatim on the indicated convex, forward invariant restriction. In detail the forward images of the convex hull of the limit set lie in one compact subset of the positive domain. There the positive weights are equivalent to Euclidean area bounds and the continuous strict rates have a strictly negative common upper bound. The area of a cone over an orbit arc of duration $T_0$ and its closing chord contracts to at most $C e^{-\epsilon t}(T_0+1)$ under forward flow. If the limit set omitted the equilibrium, speed there would have a positive lower bound $m$. Stokes applied to the vector field one-form on the evolved cone bounds the boundary integral, yielding $m^2 T_0-C_t\le C' e^{-\epsilon t}(T_0+1)$, impossible by first sending $T_0$ then $t$ to infinity. Local exponential stability from [the two-filter proof](FILTERS.md) gives stability and convergence once the equilibrium belongs to the limit set.

## Reproduction

[Exact arithmetic checks](extension_checks.py) compare the three transformed expressions to the original rates plus the common logarithmic derivative at 2,160 rational substitutions, including repeated endpoints. They use relaxed inputs $c=0$, $(a+b)/x=a$. The [output](extension_checks.txt) tests the arithmetic only. The proof uses the strict inequalities in the positive domain. This argument has no Lean verification.
