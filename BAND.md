# An explicit interval of unequal rates

The Lean theorem [ReducedModel.stability_band](Band.lean) extends the [equal-rate proof](FORMAL.md) to a two-sided interval around $a=1$. It uses the original autonomous equations and the same hypotheses on positive forward solutions. Keep $R_0>1$. Write

$$
a=\delta/\mu,\quad b=Q_*/V_*,\quad h=\omega M_p,\quad
\alpha=(1+hQ_*)^{-1},\quad \beta=1-\alpha .
$$

For positive saturation, set

$$
M=2+2/b,\qquad c=\frac{\min\{b\gamma,\,\beta\gamma^2\}}{4M^2}.
$$

Then Lyapunov stability and convergence hold for **every $p\ge0$** whenever

$$
|a-1|\le 1/8,\qquad 8b(a-1)^2\le\alpha c. \tag{1}
$$

For fixed $b>0$, $0<\alpha<1$ and $\gamma>0$, this interval has positive radius $\min\{1/8,\sqrt{\alpha c/(8b)}\}$. The theorem separately covers $p+\gamma\ge1$ and $h=0$ without restriction (1). All comparisons in (1) include equality.

## A checked example

Take $\lambda=10999/10000$, $\delta=9999/10000$, $\mu=1$, $\tau=2$, $h=10$ and $\gamma=1/100$. Then $V_*=1$, $Q_*=1/10$, $\alpha=1/2$, $b=1/10$, $M=22$ and $c=1/38720000$. The left and right sides of the second inequality in (1) are $1/125000000$ and $1/77440000$. [BandExample.lean](BandExample.lean) proves (1) and the resulting stability and convergence for every nonnegative real exponent $p$. It also proves $a<2/(2+\gamma^3)$, so this case falls below the earlier uniform sufficient bound in [Section 7](NOTE.md). The new interval depends on $b$ and $\alpha$. Neither bound uniformly improves the other.

## Proof

It remains to consider $h>0$ and $0<\gamma\le1-p$. Use the normalized variables $x,y,z$ of [Section 1](NOTE.md). Put

$$
S=x-1+b(y-1),\quad Y=y^\gamma,\quad Z=z^\gamma,\quad
D=\alpha+\beta y^p z^{1-p},\quad D_1=\alpha+\beta z^{1-p}.
$$

Keep the [equal-rate energy](FORMAL.md). Since $S'=-S+(a-1)(b(y-1)-S)$, [the derivative](EqualRates.lean) and [the equal-rate estimate](EqualSign.lean) give

$$
U'\le -H+\frac{(a-1)S(b(y-1)-S)}{b\alpha},
\quad H=\frac{S^2}{2b\alpha}+A+B,
$$

$$
A=\frac b4\frac{(Y-1)(y-1)}{D},\qquad
B=\beta\frac{(z^{1-p}-1)(Z-1)}{D_1}.
$$

All three summands of $H$ are nonnegative. Their only common zero is equilibrium.

**If $y\le M$**, then $A+B\ge c(y-1)^2$. For $z\le M$, we have $D\le M$ and the power function on $(0,M]$ has slope at least $\gamma/M$, so $A\ge b\gamma(y-1)^2/(4M^2)$. For $z>M\ge2$, use concavity at 1 on $1/z$ to get $1-1/Z\ge\gamma(1-1/z)\ge\gamma/2$. Both $Z-1$ and $(z^{1-p}-1)/D_1$ are at least $1-1/Z$, since $1\le Z\le z^{1-p}$ and $D_1\le z^{1-p}$. Thus $B\ge\beta\gamma^2/4$, which suffices since $|y-1|\le M$. [BandPower.lean](BandPower.lean) proves these alternatives.

The nonnegative square $(S-4b(a-1)(y-1))^2$ now gives

$$
b(a-1)S(y-1)\le S^2/8 +2b^2(a-1)^2(y-1)^2
\le S^2/8 + b\alpha(A+B)/4.
$$

Also $-(a-1)S^2\le S^2/8$. The correction is therefore at most $H/2$.

**If $y>M$**, then $2<b(y-1)\le S+1$ since $x\ge0$. Therefore $S>1$ and $|b(y-1)-S|\le S$. The correction is bounded above by $S^2/(8b\alpha)$. [BandBudget.lean](BandBudget.lean) proves the strict comparison to $H$ off equilibrium.

Thus $U'<0$ away from equilibrium. The compact sets from [EqualBounds.lean](EqualBounds.lean) can be intersected with the closed half-space $x\ge0$. The actual positive solutions stay there. The [common stability and attraction criteria](Attraction.lean) apply without a limiting-trajectory hypothesis.

## Why changing a constant cannot finish the proof

A simple test rules out all constant choices of the weight on $S^2$ for one parameter set. Take $a=b=1/10$, $p=0$, $\gamma=1/100$ and $\alpha=1/2$. For real $k$ and any $\phi$ differentiable at 1 with $\phi'(1)=0$, consider

$$
100 L(y^{1/100}) + k S^2/2 + \phi(z).
$$

At $z=1$, write $y=w^{100}$. We have $D=1$, and the derivative is

$$
(w-1)(x-1)+k\left(x-1+\frac{w^{100}-1}{10}\right)
\left(\frac{1-x}{10}+\frac{1-w^{100}}{10}\right).
$$

[BandLimit.lean](BandLimit.lean) checks this differentiation under the scalar rate hypotheses and verifies two exact rational comparisons. For $k\le1$ the derivative is positive at $(x,w)=(17/20,1/2)$. For $k\ge1$ it is positive at $(13/10,99/100)$. Every constant therefore fails at one of the two states. This addresses a pointwise inequality on the whole positive domain. Neither state is claimed to lie in a limit set. The [excursion argument](EXCURSIONS.md) proves convergence for these parameters by using additional restrictions on the limit set.

## Reproduction and attribution

Run `lake build` and use the [comparison instructions](FORMAL.md#check-the-proposed-formulation). The same adapter also checks `band_statement` against the exact definitions of theopavlove’s [PR 32](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/32). The added disjunction there uses `ReducedModel.inBand`, which is (1) expressed in the original parameters.

The [desk discussion](https://lefttosolve.com/api/desk/board?problem=prion-general-incidence-global-stability) includes Aranduil’s note 2052 on a different constant filter weight, citing PRs 245, 221 and 32. That argument concerns small saturation with a separate condition. Its entropy in $y$ differs from the family tested here. Taprooted’s follow-up 2089 discusses the earlier exponent criteria. This note concerns a sufficient condition for the autonomous ODE. It makes no claim of official acceptance or priority.
