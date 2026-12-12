# An explicit rate threshold uniform in the exponent

Assume the hypotheses of [Section 1](NOTE.md), in particular $R_0>1$, and consider positive forward solutions of the autonomous equations. Set

$$
 a=\delta/\mu,\quad b=Q_*/V_*,\quad h=\omega M_p,\quad
 t=\frac{\gamma b}{1+b},\quad m=\max\{\gamma,\sqrt t\},\quad
 a_0=\frac{m^2+t^2}{(m+t)^2}.
$$

**Theorem.** [ReducedModel.stability_threshold](SlowThreshold.lean) proves Lyapunov stability and attraction of every positive forward solution in the original variables if

$$
 p+\gamma\ge1\qquad\text{or}\qquad h=0\qquad\text{or}\qquad a\ge a_0.
$$

In particular $a\ge a_0$ works for every $p\ge0$. The formula uses the equilibrium ratio $b$, which can itself change with $h$. There is no further bound on saturation. The sufficient threshold satisfies $1/2<a_0<1$ since $0<t<\gamma\le m$. No necessity or transition to instability is claimed.

**Example.** Choose any $a\ge67/71$, $h\ge0$ and $p\ge0$. Put $\lambda=a+1/10$, $\delta=a$, $\mu=1$, $\tau=1+h/10$ and $\gamma=1/100$. Then $R_0>1$, $V_*=1$, $Q_*=1/10$. The whole family, including $a=19/20$ and the endpoint $67/71$, is [checked in Lean](SlowExample.lean). This example uses the rational weights $m=3/100$, $c=189/200$ in the more flexible inequality below. The closed-form choice yields the slightly smaller sufficient threshold $1101/(1101+20\sqrt{11})$ for these values of $b,\gamma$.

## The signed sum

By [the preceding result](FILTER.md) we need only consider $a<1$, $h>0$ and $0<\gamma\le1-p$ with $p\ge0$. Use time $\mu t_{\rm original}$, $x=V/V_*$, $z=Q/Q_*$, $y=zW^{1/\gamma}$, $Y=y^\gamma$, $Z=z^\gamma$, $\alpha=1/(1+hQ_*)$, $\beta=1-\alpha$, $r=y^p z^{1-p}$, $D=\alpha+\beta r$ and $P=x/D$. The sum $S=x-1+b(y-1)$ can have either sign. The [normalized equations](FilterOrbit.lean) give

$$
 (\log y)'=P-1,\qquad Z'=\gamma(Y-Z),\qquad
 S'=-aS-(1-a)b(y-1).
$$

Write $G(y)=Y-1$, $A=(y-1)G(y)$, $L(v)=v-1-\log v$, $r_1=z^{1-p}$, $D_1=\alpha+\beta r_1$. Choose any $\gamma\le m\le1$, $c>0$ satisfying

$$
 (m-t)^2\le ct,\qquad (1-m)^2\le c,\qquad c(1-a)\le 2m(2a-1). \tag{1}
$$

The [energy](SlowDefs.lean) uses the square of the signed sum with a variable weight,

$$
 U=\frac{L(Y)}\gamma+\frac{m}{2(1-a)b}\frac{S^2}D
 +\frac{\beta}{\gamma}\int_1^Z \frac{u^{(1-p)/\gamma}-1}{\alpha+\beta u^{(1-p)/\gamma}}\,du .
$$

Its three terms are [nonnegative](SlowContinuous.lean) and vanish together only at equilibrium. The variable denominator is essential to the cancellation below. [Two examples](BAND.md#why-changing-a-constant-cannot-finish-the-proof) illustrate the limitation of using a constant quadratic weight instead.

## Two endpoint comparisons

Define
$$
 C=-D'/D=\frac{\beta r}{D}\left(1-pP-(1-p)Y/Z\right),\qquad
 R=\frac{(r-r_1)G(y)}{D_1}+\frac D{D_1}(r_1-1)(Z-1).
$$

On $x\ge0$, $y,z>0$, one has $C<1$ and $R\ge0$, with $R>0$ when $z\ne1$. The identity $(r-1)D_1-D(r_1-1)=r-r_1$ and [differentiation](SlowDerivative.lean) give

$$
 -DU'=bA-S\bigl[G(y)-m(y-1)\bigr]
       +\frac{m(2a-C)}{2(1-a)b}S^2+\beta R. \tag{2}
$$

Write $e=G(y)-m(y-1)$. Only $Se>0$ needs an estimate. Then $y\ne1$. Put $g=G(y)/(y-1)$.

- For $y<1$, concavity gives $\gamma\le g\le1$.
- For $y>1$, $g\le\gamma\le m$ forces $S<0$ since $Se>0$. As $x\ge0$, this implies $b(y-1)<1$. The tangent inequality at $1$ applied to $1/y$ gives $G(y)\ge1-y^{-\gamma}\ge\gamma(y-1)/y$, so $g\ge\gamma/y\ge t$.

Thus $t\le g\le1$ whenever needed. The convex quadratic $(g-m)^2-cg$ is nonpositive at both endpoints by (1). Hence [the secant estimate](SlowSlope.lean) gives $e^2\le cA$. Writing $k=m(2a-C)/(2(1-a)b)$, the strict bound $C<1$ gives $4bk>c$ even at equality in the last test of (1). For $S\ne0$ the [square estimate](SlowBudget.lean) gives strict positivity in (2), since

$$
 bA-Se+kS^2\ge bA-|S|\sqrt{cA}+kS^2
 =\left(\sqrt{bA}-|S|\sqrt{c/(4b)}\right)^2+(k-c/(4b))S^2
$$

in the adverse case. If $Se\le0$ the sign follows directly. At $S=0$, the terms $bA$ and $\beta R$ force $y=z=1$ for equality, and then $x=1$. This proves [strict decrease](SlowSign.lean).

## Trapping and the explicit formula

The bound on $L(Y)$ keeps $Y$ above zero and bounded. The linear equation for $Z$ then gives positive lower and finite upper bounds using $Z(0)$. Also $N=x+by$ satisfies $N'=a+b-aN-(1-a)by\le a+b-aN$. This bounds $S$ from above, and positivity gives $S\ge-1-b$. A [closed box in $(S,Y,Z)$](SlowTrap.lean) maps back to a compact set after intersecting with $x\ge0$. Strict decrease holds even on that additional boundary.

The [compactness proof](SlowCompact.lean) gives a single such trap for initial states near equilibrium. The positive minimum of the energy outside each neighborhood gives stability, and the negative derivative bounded away from zero on the same compact complement forces eventual entry. [SlowGlobal.lean](SlowGlobal.lean) transfers stability and convergence through the normalization. It combines the criterion (1) with the previous formal cases.

Finally take $m=\max\{\gamma,\sqrt t\}$ and $c=(m-t)^2/t>0$. Since $m^2\ge t$ and $t<1$,
$$
 c-(1-m)^2=\frac{(1-t)(m^2-t)}{t}\ge0.
$$
The last test in (1) is equivalent to $a\ge(c+2m)/(c+4m)=a_0$. This is the [checked choice](SlowThreshold.lean). The [adapter](FORMAL.md#check-the-proposed-formulation) checks both forms against the exact definitions proposed in PR 32. It does not prove existence or the unrestricted conjecture.
