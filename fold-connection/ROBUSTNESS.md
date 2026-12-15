# Persistence under small changes of the rates

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

This is a qualitative consequence of the [disk theorem](surface/README.md). No numerical radius of perturbation is asserted. We use [Gabriel's autonomous limiting equations](https://doi.org/10.3934/mbe.2015.12.789), with the central parameters of [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453).

Let $V_*,1,Q_*$ be the positive equilibrium and set

$$
 a=\delta/\mu,\qquad b=Q_*/V_*,\qquad
 \beta=\frac{\omega M_p Q_*}{1+\omega M_p Q_*},\qquad
 \xi=(a,b,\beta),\qquad
 \xi_0=(1/16384,1/8404992,256/513).
$$

**Corollary.** For every admissible fixed $\xi$ in some neighborhood of $\xi_0$, varying $(\gamma,p)$ still gives a compact component of periodic orbits with the disk description. Its fold graph still has two simple zeros at $p=0$, one nondegenerate maximum, and a strictly increasing least period along the folds in order of increasing $\gamma$. The earlier level at $\gamma=1/640$ moves with $\xi$ and is still attained twice. The maximum of $p/\gamma$ on this component remains strictly between four and five and is attained at a unique point. The numerical enclosures for the central parameter values are not uniform enclosures for the moving features.

## Proof

In time $\mu t$ write $X=V/V_*$, $Y=W^{1/\gamma}Q/Q_*$, $Z=Q/Q_*$ and $P=X/(1-\beta+\beta Y^p Z^{1-p})$. The equations become

$$
 X'=a+b-aX-bYP,\qquad (\log Y)'=P-1,\qquad
 (\log Z)'=(Y/Z)^\gamma-1.
$$

Use the fixed chart $x=\log(Y/257)$, $y=\log(Z/257)$,
$H=(X/(1-\beta_0)-1)/m+me^x$ with $\beta_0=256/513$ and $m=1/128$. Scale time again by $m$. At $\xi_0$ this is exactly the chart of the [central proof](README.md). The inverse sends the certified compact domain to strictly positive states. The field is smooth jointly with $\xi,r,s$ in a neighborhood of these trajectories, including for the auxiliary negative values of $s$. The exponents $\gamma$ used in the proofs are bounded away from zero.

For clarity, hold the rectangles, predictors and free radii of the central proof fixed. The flow and its derivatives persist on compact families over their full time intervals by smooth dependence. At each tile and parameter let the two ends of a chord vary over the whole free cube. The determinant of the exact averaged derivative and its normalized Cramer corrections are continuous on this compact domain, including the diagonal. They obey strict inequalities with a uniform margin by the [mean derivative checks](ARITHMETIC.md#5-parameterized-tests). The same inequalities therefore hold for all sufficiently small changes of $\xi$, simultaneously on the finite cover. Exact predictor discrepancies on seams do not change. This proves the existence of a nearby graph over the same tiles with the same gluing. Local smoothness in $\xi$ follows from the implicit function theorem. No second numerical evaluation of an interval program on an unspecified neighborhood is required for this argument.

The strict signs of heights and $D$ at the outer edges persist. If there were zeros of $D$ on the new graphs with $J\ge0$ arbitrarily near $\xi_0$, compactness would give one at $\xi_0$, contradicting the verified test. Thus each vertical slice still has a unique fold. These folds depend smoothly on $r,\xi$ by $J\ne0$ and agree across the slabs. At the two artificial $r$ ends $5.3,13.7$ the maximum heights are strictly negative at $\xi_0$. The two zeros of $s_f$ in between are simple. Its derivative is bounded away from zero outside a small neighborhood of its sole critical point, and its second derivative is strictly negative there. These properties persist by compactness, as do $s_f(10)>0$, $s_f'(10)<0$, and the positive derivative of $L$ along the fold. Original time is obtained by multiplying $L$ by $128/\mu$, a positive constant for each fixed choice of rates. The same reasoning applied to $s_f(r)/r$ gives persistence of its unique quadratic maximum, which lies strictly between $4/10$ and $5/10$.

There is still exactly one mark per cycle. On the compact central family, the initial and final crossings have a strictly negative speed in a neighborhood, and on the rest of a circuit simultaneous $x=-1,H\le0$ is excluded by the panel tests. These facts persist by continuity, using normalized time on $[0,1]$ for the variable period. The strict inequalities $0<\det P_{\rm ret}<1$ and $\chi(-1)>0$ for the section derivative persist on the physical part as well. Otherwise a sequence of violating physical solutions approaching $\xi_0$ would limit to a central physical solution on the compact graph. The identity $\chi(1)=D/c_x$ is valid also in the perturbed chart. The same stability classification, disk coordinates and isolation proof now apply. The equilibrium stays locally exponentially stable by the cubic test in [§5](README.md#5-coexistence-and-limits).

Finally, if one also invokes the earlier [first-loss persistence theorem](../fold-threshold/NEARBY.md), the rising crossing for all sufficiently small $p\ge0$ and $\xi$ close to $\xi_0$ is the global first loss as $\gamma$ increases. Indeed both continuations at the central lower endpoint solve the same augmented system with $s$ fixed and $r$ free. Its determinant is nonzero there because $J\ne0$ and $s_f'(r_-)>0$. Uniqueness of this local branch identifies them after restricting the neighborhoods. This last conclusion uses the earlier global estimates. The disk argument alone gives no global exclusion of other invariant sets.

## First loss along rays of sufficiently small fixed power

Let $\Gamma(\xi,p)$ be the smooth first-loss value in the earlier theorem. For $\xi$ sufficiently close to $\xi_0$ and all sufficiently small $\kappa\ge0$, let $\gamma_\ell(\xi,\kappa)$ be the lower fold crossing along $p=\kappa\gamma$. It exists near the first zero of the fold curve, by its nonzero slope there. The values $p=\kappa\gamma$ up to that crossing lie uniformly in the domain of $\Gamma$ after shrinking the neighborhoods. By the preceding identification,

$$
 \gamma_\ell-\Gamma(\xi,\kappa\gamma_\ell)=0 .
$$

The derivative of $\gamma-\Gamma(\xi,\kappa\gamma)$ is $1-\kappa\partial_p\Gamma(\xi,\kappa\gamma)>0$ by boundedness of the partial derivative on a compact neighborhood and smallness of $\kappa$. Hence the difference is negative for every $0<\gamma<\gamma_\ell$. The earlier global theorem gives global asymptotic stability throughout this lower interval, while a periodic solution obstructs global attraction at the crossing and all the way through the upper fold on the ray. This proves a first-loss statement for sufficiently small fixed powers. It gives no explicit positive range of powers and in particular does not identify the first global loss for any positive integer power.
