# A fourth-root energy for every $p\ge0$ when $\gamma\ge1/4$

Use the autonomous equations and parameter hypotheses of [Section 1 of the main note](NOTE.md), including $R_0>1$. Write $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=hQ_\ast/(1+hQ_\ast)$, where $h=\omega M_p$. Two [polynomial inequalities](CHARTS.md) prove Lyapunov stability of the endemic equilibrium and convergence of every positive forward solution throughout the region

$$
\gamma\ge\frac14,\qquad p\ge0,\qquad
0\le\beta\le\frac12,\qquad b\ge\frac1{10},\qquad
a\ge\frac{b}{b+9/10}. \tag{1}
$$

[ReducedModel.stability_quarter](QuarterGlobal.lean) proves this result for positive forward solutions. The proof includes a [kernel check of all polynomial signs](PACKING.md). The separate continuation argument below is analytical. All boundaries in (1) are included. At $b=1/10$ this reaches $a=1/10$. The [earlier theorem](FilterGlobal.lean) covers $p+\gamma\ge1$, $a\ge1$ and $\beta=0$. We give the comparison for $1/4\le\gamma\le1$, $0\le p<1$, $0<\beta\le1/2$ and $0<a<1$. The two scalar tests contain no variable exponents.

**Example.** Take $\mu=1$, $\delta=1/10$, $\lambda=1/5$, $\tau=2$ and $h=10$. The two equilibrium equations give $V_\ast=1$ and $Q_\ast=1/10$. Then $R_0=4$, $a=b=1/10$ and $\beta=1/2$. In particular the proof includes $p=0$ and $\gamma=1/4$. This example concerns the autonomous equations only.

## The scalar tests

Fix
$$
b_0=1/10,\qquad \ell_0=9/10,\qquad \beta_0=1/2,\qquad
m=3/4,\qquad K=6/5.
$$
For $t,w>0$ and $S\in\mathbb R$ put
$$
Y=t^4-1,\qquad g(t)=(Y+t-1)/2,\qquad
x_0=1-b_0Y-S,\qquad e_0=(1+w^4)/2.
$$
The reference loss for a scalar $J$ is
$$
\mathcal Q(J)=g(t)(1-x_0/e_0)+m(S^2/\ell_0-SY)-K(1-1/e_0)J . \tag{2}
$$

The [sign certificate](CHARTS.md) gives $\mathcal Q(J)>0$ except at $(t,w,S)=(1,1,0)$ on the following domain. For $t\ge1$ take $S\le1-b_0Y$. For $t<1$ take all real $S$, so $x_0$ may be negative in this algebraic test. Use
$$
J=
\begin{cases}
t^4/w^3-w,&t\ge w\ge1,\\
t-w,&\text{otherwise}.
\end{cases} \tag{3}
$$
On $t\ge w\ge1$, $t^4/w^3-w\ge t-w$ and $1-1/e_0\ge0$, so the first test there implies the second as well. At $w=1$ the coefficient of $J$ vanishes.

For a polynomial form set $D_\ast=1+w^4$, $G=Y+t-1$ and $F_0=S/\ell_0$. Clearing denominators gives
$$
\begin{aligned}
40D_\ast\mathcal Q(J)
={}&27D_\ast F_0^2+(36G-27D_\ast Y)F_0\\
 &+4GY+20G(D_\ast-2)-48(D_\ast-2)J .
\end{aligned} \tag{4}
$$
Multiply also by $w^3>0$ in the first case of (3). The upper bound on $F_0$ for $t\ge1$ is $(10-Y)/9$. The coordinate $F_0$ in (4) always uses the reference value $\ell_0$.

## Fixed fourth roots and the energy

In the normalized variables $x=V/V_\ast$, $z=Q/Q_\ast$ and $y=zW^{1/\gamma}$, with normalized time equal to $\mu$ times original time, set
$$
t=y^{1/4},\qquad v=z^{1/4},\qquad k=4\gamma\in[1,4],\qquad
D=1-\beta+\beta y^p z^{1-p},\qquad e(s)=1-\beta+\beta s^{1-p}.
$$
The fourth roots stay fixed as $\gamma$ varies. In particular $Y=y-1=t^4-1$. The equations become
$$
x'=a(1-x)+b(1-yx/D),\qquad
(\log y)'=x/D-1,\qquad z'=z[(t/v)^k-1].
$$

Reversing the sign of the [signed sum](SIGNED.md), put
$$
S=1-x-bY,\qquad \ell=b(1-a)/a.
$$
Then $S'=a(\ell Y-S)$ and (1) gives $0<\ell\le\ell_0$. For $L(r)=r-1-\log r$ define
$$
\begin{aligned}
j_k(s)&=\begin{cases}1/k,&0<s\le1,\\1,&s>1,\end{cases}\\
U&=\tfrac12L(y)+2L(t)+\frac{mS^2}{2a\ell}
 +K\int_1^z(1-1/e(s))j_k(s)s^{-3/4}\,ds .
\end{aligned} \tag{5}
$$
Although $j_k$ may jump at $1$, the integrand is continuous there since $e(1)=1$. Hence $U$ is continuously differentiable. The integral is nonnegative for both orders of its endpoints and vanishes only at $z=1$. All energy terms are nonnegative and their only common zero is $(1,1,1)$.

The derivative of the first two terms with respect to $\log y$ is $g(t)$. Also $z^{-3/4}z'=v[(t/v)^k-1]$. Writing $e=e(z)$, we obtain
$$
\begin{aligned}
Q=-U'&=g(t)(1-x/D)+m(S^2/\ell-SY)-K(1-1/e)J_k(t,v),\\
J_k(t,v)&=\begin{cases}
(t^k-v^k)/(kv^{k-1}),& v\le1,\\
(t^k-v^k)/v^{k-1},& v>1 .
\end{cases}
\end{aligned} \tag{6}
$$

## Comparing the filter terms

Take the reference fourth root
$$
w=\left[1+2\beta(z^{1-p}-1)\right]^{1/4}.
$$
Since $2\beta\in(0,1]$ and $0<1-p\le1$, $w$ lies between $1$ and $v$. In particular $e=e_0=(1+w^4)/2$, and $w=1$ implies $z=1$. We claim that
$$
(1-1/e)(J-J_k(t,v))\ge0 \tag{7}
$$
for the test in (3).

* If $v<1$, then $v\le w<1$. Convexity of $s^k$ and its tangent at $v$ give $J_k(t,v)\ge t-v\ge t-w$. The factor $1-1/e$ is negative.
* If $v=1$, the factor is zero.
* If $v>1$ and $t\le v$, then $(t/v)^k\le t/v$, so $J_k(t,v)\le t-v\le t-w$. The factor is positive. If also $t\ge w$, the first branch of (3) only enlarges $J$.
* If $t\ge v>1$, then $1\le w\le v\le t$ and
  $$
  J_k(t,v)=v[(t/v)^k-1]\le t^4/v^3-v\le t^4/w^3-w.
  $$
  The first inequality uses $k\le4$. The second follows since $s\mapsto t^4/s^3-s$ is strictly decreasing.

## Comparing the full losses

The actual $S$ is admissible in (2) because $x\ge0$ and $b\ge b_0$ imply $S\le1-b_0Y$ whenever $Y\ge0$. We have $x_0-x=(b-b_0)Y$ and
$$
\begin{aligned}
Q-\mathcal Q(J)
={}&xg(t)(1/e-1/D)+K(1-1/e)(J-J_k(t,v))\\
 &+\frac{(b-b_0)Yg(t)}e
 +m\left(\frac1\ell-\frac1{\ell_0}\right)S^2 .
\end{aligned} \tag{8}
$$
Every term is nonnegative. In the first term $D-e=\beta z^{1-p}(y^p-1)$ and $g(t)$ have the same weak sign. The coordinate multiplying them is the actual $x\ge0$ even when $x_0<0$. Inequality (7) gives the second sign. The last two follow from $Yg(t)\ge0$ and $\ell\le\ell_0$. Therefore the scalar tests imply $Q>0$ off equilibrium. Indeed $t=w=1$ and $S=0$ force $y=z=x=1$. The comparison includes the face $x=0$.

## Compactness, stability and convergence

The unchanged term $L(y)/2$ in (5) diverges at zero and infinity. Thus $U\le U(0)$ keeps $y$ between positive finite bounds. The linear equation
$$
(z^\gamma)'=\gamma(y^\gamma-z^\gamma)
$$
bounds $z^\gamma$ between the extremes of $z(0)^\gamma$ and the bounds for $y^\gamma$. The square in (5) bounds $S$ and hence $x=1-bY-S$ from above. If $y\le y_{\max}$, the inequality
$$
x'\ge a+b-(a+by_{\max}/(1-\beta))x
$$
bounds $x$ away from zero. The maximal positive solution therefore stays in a compact subset of the positive orthant and continues for all forward times.

The positive minimum of $U$ on a sufficiently small sphere about the equilibrium prevents exit by trajectories starting sufficiently close to it. This proves Lyapunov stability. If a trajectory never entered some open neighborhood of the equilibrium, the continuous loss $Q$ would have a positive minimum on the complement of this neighborhood in the compact trap. That would contradict $U\ge0$. Entry into arbitrarily small neighborhoods together with stability proves convergence. The smooth inverse normalization and positive time scaling transfer both conclusions to the original autonomous equations. The [exact calculation](quarter.py) and its [recorded output](quarter.txt) establish the signs used in (2)–(4) as detailed in the [certificate](CHARTS.md).

## Lean proof map

The [definitions](QuarterDefs.lean) use the positive root and a scaled primitive of the kernel from [the equal-rate proof](EqualIntegral.lean). The substitution $u=s^{1/4}$ gives the correction in (5). Since the multiplier changes only at the base point of the integral, one can multiply the entire primitive by the multiplier at the endpoint. [QuarterDerivative.lean](QuarterDerivative.lean) proves differentiability there from the vanishing value and derivative of the primitive. [QuarterContinuous.lean](QuarterContinuous.lean) proves continuity of the loss and positivity of the energy.

The [reference polynomial tests](QuarterSectors.lean) and the [drift inequality](QuarterDrift.lean) feed into the [strict loss comparison](QuarterSign.lean). [QuarterCompact.lean](QuarterCompact.lean) bounds $x+by$ by comparison and allows the closure to include $x=0$, where strict decrease still holds. [QuarterGlobal.lean](QuarterGlobal.lean) applies stability and attraction on compact sets and transfers the result to original variables. The [statement comparison](FORMAL.md) checks the precise positive-forward-solution convention.

## Scope and attribution

The comparison applies to the autonomous limit in [Gabriel (2015)](https://doi.org/10.3934/mbe.2015.12.789). It combines the separate entropy terms in the [main note](NOTE.md) with a signed sum as in [the quadratic estimate](SIGNED.md). Aranduil’s [note 2052](https://lefttosolve.com/api/desk/board?problem=prion-general-incidence-global-stability) motivated the earlier square completion in [the mixed energy](ZWEIGHT.md). Here a combination of two entropies allows the change of exponent and a correction to the integral on each side of equilibrium. No priority claim is made. The unrestricted theorem remains open.
