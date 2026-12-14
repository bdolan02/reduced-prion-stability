# The threshold persists, with exactly two cycles just above it

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

The [fixed-line theorem](THEOREM.md) identifies an exact first failure for [Gabriel's autonomous equations](https://doi.org/10.3934/mbe.2015.12.789) on the line through [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). Its assertion about **all compact invariant sets avoiding the equilibrium at the fold** also controls sufficiently small parameter perturbations. This note gives a qualitative extension of the result. No additional integration is required.

Let $V_*,1,Q_*$ denote the equilibrium in the original variables, and let
$$
 a=\delta/\mu,\quad b=Q_*/V_*,\quad
 \beta=\frac{\omega M_p Q_*}{1+\omega M_p Q_*},\quad
 \theta=(a,b,\beta,p),\quad
 \theta_0=(1/16384,1/8404992,256/513,0).
$$
The domain is $a,b>0$, $0\le\beta<1$, $p\ge0$, corresponding to the positive endemic regime as in [the earlier perturbation proof](../lower-gap/ROBUSTNESS.md).

**Theorem.** There are a relative open neighborhood $\mathcal U$ of $\theta_0$, a smooth fold function $\gamma_f(\theta)$ and $\eta>0$ such that the following conclusions hold for every $\theta\in\mathcal U$.

1. The first failing exponent is $\gamma_*(\theta)=\gamma_f(\theta)$. The equilibrium is globally asymptotically stable for all $0<\gamma<\gamma_f(\theta)$.
2. At $\gamma_f(\theta)$ the fold cycle is the only nonempty compact invariant set in the positive region disjoint from the equilibrium. Every positive orbit approaches the equilibrium or that cycle.
3. For $\gamma_f(\theta)<\gamma\le\gamma_f(\theta)+\eta$ there are **exactly two** nonconstant positive periodic orbits up to phase, one attracting and one of saddle type. Every positive orbit approaches the equilibrium or one of these cycles. Every nonperiodic entire orbit in a compact invariant set disjoint from the equilibrium approaches the saddle cycle in the past and the attracting cycle in the future.
4. At least two cycles of the indicated types exist throughout $\gamma_f(\theta)<\gamma\le1/640$, by [the earlier continuation and persistence argument](../lower-gap/ROBUSTNESS.md).

Approach to a cycle means convergence in distance to its image. The equilibrium remains locally asymptotically stable. The neighborhood includes some $p>0$. Its radius and the width $\eta$ are not quantified. The exact count in part 3 applies to the entire positive state space in this possibly small parameter interval.

## 1. Confinement near the central cycle

Use normalized coordinates $x=V/V_*$, $y=W^{1/\gamma}Q/Q_*$, $z=Q/Q_*$ and time $\mu t$. In this note these lower-case variables denote the normalized states. For $D=1-\beta+\beta y^p z^{1-p}$ and $P=x/D$ the equations are
$$
 x'=a+b-ax-byP,\quad (\log y)'=P-1,\quad
 (\log z)'=(y/z)^\gamma-1.
$$
Write $\xi=(\theta,\gamma)$ and $\xi_0=(\theta_0,\gamma_f(\theta_0))$. The normalized equilibrium $\bar e=(1,1,1)$ is fixed. Near $\xi_0$ the fields are smooth in all variables and parameters, even under local extension through $p=0$. We restrict all final conclusions to the stated admissible domain.

We use three facts from [§1 of the perturbation proof](../lower-gap/ROBUSTNESS.md). Each positive trajectory has compact forward closure in the positive octant. Near $\xi_0$ there is a common compact subset of that octant containing every compact invariant set, since $\gamma$ is bounded away from zero here. Also a common neighborhood of $\bar e$ lies in its basin. For the last fact, a positive definite quadratic Lyapunov function for the central Hurwitz matrix stays strictly decreasing off $\bar e$ in a small common sublevel set. A closed invariant set avoiding $\bar e$ therefore misses a fixed open ball about $\bar e$.

Let $\mathcal C_0$ be the central fold orbit. For **every** open neighborhood $O$ of $\mathcal C_0$, all compact invariant sets disjoint from $\bar e$ lie in $O$ for all sufficiently close $\xi$. Otherwise take $\xi_n\to\xi_0$ and points outside $O$ on such sets. Entire orbits through these points stay in the common compact set minus the open ball. Bounded velocities and compactness give a subsequence converging on compact time intervals. Passing to the limit in the integral equation yields an entire central orbit through a point outside $O$. Its closure is compact, invariant and disjoint from $\bar e$. Invariance follows also by applying the same argument to time translates, using uniqueness. The [central classification at equality](THEOREM.md#4-what-happens-at-the-fold) forces this closure to be $\mathcal C_0$, a contradiction.

## 2. One local section sees every such invariant set

Use the section of [the earlier fold continuation](../lower-gap/ROBUSTNESS.md#3-joining-the-ranges-and-continuing-the-fold) in a fixed chart on normalized states. Its variables are
$$
 x_f=\log(y/257),\quad y_f=\log(z/257),\qquad
 H=\frac{x/(1-\beta_0)-1}{m}+me^{x_f},
 \quad\beta_0=256/513,\quad m=1/128 .
$$
Use time $m\mu t$. Take a small closed transverse disk $\Sigma$ in $x_f=-1$ through the central fold mark $p_0$, entirely in $H<0$. It meets $\mathcal C_0$ only at $p_0$, by transversality and the [first-return certificate](../first-loss/passage/PASSAGE.md).

The implicit function theorem supplies smooth forward and backward section maps $F_\xi$ and $G_\xi$ near $p_0$, at times near one positive and one negative period. Their absolute times lie in $(12,15)$. They are inverses wherever these local compositions are used, by uniqueness of the intersection near the specified time. Choose an inner closed rectangle $R$ about $p_0$ so both maps are defined on a larger open domain and take $R$ into the interior of $\Sigma$, with both compositions defined on $R$. The coordinates and further shrinking of $R$ are described below. Local return arcs from $R$ can be taken in a common compact neighborhood of the central orbit avoiding $\bar e$.

Choose an open tube $O$ about $\mathcal C_0$ with compact closure avoiding $\bar e$, small enough that $\overline O\cap\Sigma$ lies in the interior of $R$. This is possible since the disk is closed and meets the cycle once. Every point in $\overline O$ can also be required to have a future crossing of $\Sigma$ in uniformly bounded positive time for all sufficiently close parameters. Indeed, each point of $\mathcal C_0$ has such a transverse future crossing and this persists on a product neighborhood. Use a finite cover of the orbit and shrink $O$ and the parameter neighborhood. All of this can be done after choosing the small return domains.

By §1 a nonempty compact invariant set $\mathcal K$ disjoint from $\bar e$ lies in $O$ for all sufficiently close parameters. Then $S=\mathcal K\cap\Sigma$ is nonempty compact and lies inside $R$. Both local maps take $S$ into $S$, since the selected intersections belong to the invariant set. Thus $F_\xi(S)=S$. There is no assumption that $F_\xi$ takes the full rectangle into itself.

## 3. Order on the invariant part of the section

At $\xi_0$ the derivative of the return has two simple real eigenvalues $1$ and $\lambda_2$ with $.22983<\lambda_2<.22985$. The second equals the [certified determinant](../periodic-fold/point.txt) at the simple unit multiplier. Use fixed affine eigenvector coordinates $(u,v)$ centered at $p_0$. Take $R$ convex in these coordinates and so small that every entry of $D F_\xi$ on $R$ differs from the corresponding entry of $\operatorname{diag}(1,\lambda_2)$ by less than $.05$ for all sufficiently close parameters.

For any two inputs in $R$ use the averaged derivative on the joining segment. If their differences have $|\Delta v|\le|\Delta u|$, then
$$
 |\Delta u_+-\Delta u|\le .10|\Delta u|,\qquad
 |\Delta v_+|\le(\lambda_2+.10)|\Delta u|<.33|\Delta u|
$$
for distinct inputs. This cone is invariant and the sign of $\Delta u$ is preserved. Outside the cone the same estimate on the second row gives $|\Delta v_+|<.33|\Delta v|$.

If a distinct pair in $S$ were outside the cone, every pair of predecessors in $S$ would be outside it as well. The absolute difference of their $v$ coordinates would grow by a factor exceeding $1/.33$ at each backward step. This contradicts boundedness of $S$. Hence every two points of $S$ are in the cone. Projection to $u$ is one-to-one on $S$, which is the graph of a 1-Lipschitz function $v=\psi(u)$. The return acts in strictly increasing order on the compact set of projected coordinates.

In particular the extreme points are fixed. A nonfixed two-sided sequence of marks is strictly monotone in $u$, with two distinct fixed endpoints as its limits. Compactness and the graph inequality give convergence of the full coordinates. The connecting arcs have bounded lengths in time and depend continuously on the marks, so the corresponding trajectories approach the two periodic orbits in opposite time directions. Periodic trajectories can only give fixed points. Indeed their intersections with this closed transverse disk are isolated, hence finite over one period, and a strictly monotone sequence cannot lie in a finite set.

## 4. Counting, limits and the interval below the fold

By [the fold proof](../periodic-fold/PROOF.md) and [its perturbation argument](../lower-gap/ROBUSTNESS.md), the closing equations near $p_0$ solve smoothly for the second section coordinate, period and exponent as functions of $H$ and $\theta$. The exponent graph has a strict nondegenerate minimum in $H$ which continues smoothly to $\gamma_f(\theta)$. After shrinking $R$ and the parameter interval, every fixed point in $R$ lies on this graph. By strict convexity near the minimum and continuity, for all sufficiently close $\theta$ there are zero, one or two such fixed points according as $\gamma$ is below, at or above $\gamma_f(\theta)$ within a common positive distance of it. In the last two cases these points and their orbit arcs lie inside the chosen local neighborhoods. Above the fold the two cycles are hyperbolic with the two stated types. Transversality of the simple multiplier along the graph and the second multiplier strictly inside the unit disk give these types by continuity.

A nonempty $S$ must contain a fixed point. Below the fold there is none, so every positive solution converges to $\bar e$, by the compactness and local stability argument. At equality $S$ has only one possible extreme point, hence consists of the single fold mark. Every orbit in $\mathcal K$ has a future mark there, so uniqueness gives precisely the fold cycle. Above the fold the periodic count is exactly two since every additional positive cycle would itself be a compact invariant set avoiding $\bar e$. Each of the two fixed points gives a different cycle by their stability types.

Above the fold a nonfixed sequence on $S$ cannot tend to the attracting fixed point in the past. Local Lyapunov stability of an attracting hyperbolic orbit would then put each point of the sequence on that orbit, by starting arbitrarily far back. Thus a nonperiodic entire trajectory in $\mathcal K$ runs from the saddle to the attracting cycle. For an arbitrary forward orbit, its omega-limit is compact and invariant. If it meets either attractor it equals that attractor, by local attraction. Otherwise it can contain no connecting orbit, since it would then also contain the attracting cycle. The only remaining possibility is the saddle cycle. This proves the limit statements within a sufficiently small common distance of the fold.

To join the lower intervals, take a fixed $c$ strictly below the central fold and inside the local range just proved. Shrink the parameter neighborhood so $c$ remains below each moving fold and inside that range. The [earlier uniform theorem](../lower-gap/ROBUSTNESS.md) supplies global attraction down to arbitrarily small positive $\gamma$, uniformly through $1/1250$ near $\theta_0$. On the compact segment from $1/1250$ to $c$, the [central result](THEOREM.md) and openness of global attraction at positive exponents, proved in §1 of the earlier theorem, give one common neighborhood by a finite subcover. We may take $c>1/1250$. Intersect the neighborhoods. The joined interval, the cycle at the fold and the earlier two-cycle continuation prove all four assertions.

The [basin argument](BASINS.md) describes the two sides of this transition. The [quantitative upper extension](TWO_CYCLES.md) supplies the fixed endpoint $67897/81920000$ for part 3 after shrinking the neighborhood. The [threshold derivatives](SENSITIVITY.md) give its local variation in the normalized parameters. No statement about arbitrary normalized parameters or all exponents above the local range follows from the order estimate.
