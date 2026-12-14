# Which initial states approach which orbit?

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

We use the [threshold and counting theorem for nearby parameters](NEARBY.md) for [Gabriel's reduced equations](https://doi.org/10.3934/mbe.2015.12.789), near the line of [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). Use the same relative neighborhood $\mathcal U$ and width $\eta$, decreasing them if necessary. No numerical radius or width is asserted. All basins and boundaries are relative to the open positive octant. A cycle is approached when distance to its image tends to zero.

**At the fold** there is an open set of initial states approaching the fold cycle. The equilibrium also attracts an open set. There is an entire orbit approaching the fold cycle in the past and the equilibrium in the future. In particular the fold cycle is not Lyapunov stable.

**Just above the fold**, for $\gamma_f(\theta)<\gamma\le\gamma_f(\theta)+\eta$, let $B_e$ and $B_a$ be the basins of the equilibrium and attracting cycle. Let $W_s$ be the set of positive points approaching the saddle cycle. These three sets partition the positive octant and
$$
 \boxed{\partial B_e=\partial B_a=W_s .}
$$
There are entire trajectories from the saddle cycle to each attractor. Thus coexistence of the two attractors has a specific global separator. No smoothness of the whole common boundary is needed for this statement.

## 1. Two sides at the fold

Fix $\theta\in\mathcal U$ and use the local section return $F$ of [the neighborhood proof](NEARBY.md#2-one-local-section-sees-every-such-invariant-set). At the moving fold, center the coordinates $(u,v)$ at the fold mark and take eigenvectors of the return derivative, with multipliers $1$ and $|\lambda_2|<1$. We can orient $u$ so that
$$
 u_+=u+A u^2+O(|uv|+v^2+|u|^3),\qquad
 v_+=\lambda_2 v+B u^2+O(|uv|+v^2+|u|^3),\qquad A>0 .
$$
Here is the nonvanishing argument. In the closing equations the derivative in the second section coordinate, return time and $\gamma$ is invertible by [the determinant test](../periodic-fold/PROOF.md#4-nondegeneracy-and-direction) and continuity. Eliminating time by the transverse section equation shows that in the fixed-point equations $F-\mathrm{id}=0$ the parameter derivative is outside the image of $D F-I$. Its first component in the eigenbasis is therefore nonzero. The tangent to the fixed-point branch is the unit-multiplier direction in the section, and the exponent has zero first derivative and strictly positive second derivative along that tangent. Parametrize the branch by $u$ with $v'(0)=0$ and differentiate the first fixed-point equation twice. This gives $2A+(\partial_\gamma F_1)\gamma''(0)=0$ with the coordinates fixed at this fold. Reversing $u$ changes the sign of $A$.

Choose $C>0$ large enough that $|\lambda_2|C+|B|<C$. On $|v|\le C u^2$ and sufficiently small $0<|u|<\delta$ the estimates give
$$
 \tfrac12 A u^2\le u_+-u\le2A u^2,\qquad
 |v_+|<C u_+^2 .
$$
Indeed $u_+/u\to1$ uniformly in this wedge, while $|v_+|/u^2$ is bounded strictly below $C$. On the negative side $u_+$ stays negative and the successive values increase to zero. The return arcs approach the cycle by continuity. Strict inequalities on this initial side define an open section set, and short flow times give an open set in state space.

On the positive side, the iterates cannot remain in the wedge with $u<\delta$ forever because the increments are bounded below by the positive initial increment bound. Take a small precompact open tube about the fold orbit with closure disjoint from the equilibrium and with all its intersections with the local disk inside $|u|<\delta$ and the return domain. A trajectory starting on $v=0$, $u>0$ sufficiently small must exit the tube in finite forward time. Otherwise its selected returns would remain in the wedge with $u<\delta$.

Take such starting marks tending to the fold mark. Their first exit times tend to infinity by continuity on compact time intervals. A subsequential limit $b$ of the exit points is on the tube boundary and has its entire negative orbit in the closure of the tube. This follows by taking limits on any fixed bounded interval before exit, then using uniqueness. Its alpha-limit set is the fold cycle by the compact invariant set classification. If its omega-limit were also that cycle, the whole orbit closure would be compact, invariant and disjoint from the equilibrium, contradicting the location of $b$ off the cycle. The [limit classification](NEARBY.md) gives the asserted connection to the equilibrium. The exits from arbitrarily close starting points also prove failure of Lyapunov stability of the cycle.

## 2. A connection between the two cycles

Fix the parameters just above the fold. Return to the fixed coordinates $(u,v)$ of the cone argument in [§3 of the neighborhood proof](NEARBY.md). Let $P_i=(u_i,v_i)$ be the two fixed points with $u_1<u_2$. Applying the cone argument to their union gives $|v_2-v_1|\le u_2-u_1$. The compact convex set
$$
 D_*=\{u_1\le u\le u_2,\quad |v-v_i|\le |u-u_i|\ \text{for }i=1,2\}
$$
contains both points and stays inside the chosen return rectangle after shrinking the parameter neighborhood and upper width. This is possible because both fixed points approach the central mark as parameters tend to the central fold. Comparing with each endpoint by the cone estimate shows $F(D_*)\subseteq D_*$.

The nested intersection $J=\bigcap_{n\ge0}F^n(D_*)$ is compact connected, contains both endpoints and maps onto itself. Surjectivity follows by compactness from the nested nonempty preimages in $F^n(D_*)$ of each point of $J$. On this two-sided invariant set the same cone argument makes $J$ a graph over the whole interval $[u_1,u_2]$. Interior points have strictly monotone itineraries between the two fixed points. The orbit arcs lie in a common compact neighborhood avoiding the equilibrium. A nonconstant itinerary cannot approach the attracting cycle in the past by its stability. Thus these are connections from the saddle cycle to the attracting cycle.

## 3. A connection from the saddle to the equilibrium

Use the common tube $O$ of [§2 of the neighborhood proof](NEARBY.md), chosen before localizing compact invariant sets. Both nearby cycles are strictly inside it. Every compact invariant set disjoint from the equilibrium is contained in $O$. The closure of $O$ avoids the equilibrium. All returns of a trajectory staying in $O$ lie in the inner rectangle whenever it meets the selected disk.

Write $P_s$ for the saddle mark. Choose starting points with $v=v_s$ and $u$ arbitrarily close to $u_s$ on the side away from the attracting mark. A trajectory staying in $O$ would have every successive return in the cone relative to $P_s$, keeping the same strict side in $u$. It cannot approach the attracting cycle, since its returns would then approach the other fixed point. Each local cycle has a single intersection with this disk, by the isolated transverse crossing of the central cycle and continuity of the one-period arcs. It also cannot approach the equilibrium.

To exclude approach to the saddle, let $\Lambda>1$ be its unstable multiplier and $w$ a left eigenvector for that multiplier, normalized to be close to $(1,0)$ in the fixed coordinates. This choice is possible uniformly near the central fold by simplicity. Thus $|w h|\ge c\|h\|_\infty$ for some $c>0$ whenever $h$ is in the cone. For these **fixed** parameters and sufficiently small nonzero $h$ in the cone,
$$
 |w(F(P_s+h)-P_s)|\ge \tfrac{1+\Lambda}{2}|w h|.
$$
This follows by differentiability, bounding the remainder by $(\Lambda-1)c\|h\|_\infty/2$. A sequence staying on this strict side in the cone cannot converge to the saddle mark. By the global limit classification every one of the chosen trajectories must therefore exit $O$.

Take first exits of starting points approaching $P_s$. As in §1 there is a limit $b\in\partial O$ whose entire negative orbit stays in $\overline O$. Its alpha-limit set is compact invariant and avoids the equilibrium. It cannot contain the attracting cycle, since Lyapunov stability would put $b$ on that cycle. It cannot contain a connection to the attracting cycle either, since a closed invariant set containing a connection contains its limit sets. By the classification of entire trajectories inside such a set, its alpha-limit must be the saddle cycle. If the future of $b$ approached either cycle then its full orbit closure would be compact invariant, disjoint from the equilibrium and meeting $\partial O$. This would contradict localization in $O$. Hence the future limit is the equilibrium.

## 4. Both basins meet every neighborhood of the stable set

It remains to justify the boundary assertion at **every** point of $W_s$. We give the local argument to control arbitrarily long passages past the saddle. In new eigenvector coordinates $(u,v)$ at this particular saddle the section return is
$$
 F(u,v)=(\Lambda u+f(u,v),\ \lambda v+g(u,v)),\qquad
 \Lambda>1,\quad |\lambda|<1,
$$
with $f,g$ zero at the origin and with zero first derivatives there. Choose a small closed square $D$ about zero where both nonlinear terms have Lipschitz constant $\delta<\min(\Lambda-1,1-|\lambda|)$ in the maximum norm.

Suppose $a$ has a full forward sequence in $D$ and $b$ a full backward sequence in $D$. Given any $n\ge1$, prescribe $v_0=v(a)$ and $u_n=u(b)$ for a sequence of $n+1$ points in $D$. Simultaneously update the other entries by
$$
 u_j\longleftarrow (u_{j+1}-f(u_j,v_j))/\Lambda,\qquad
 v_{j+1}\longleftarrow\lambda v_j+g(u_j,v_j),\quad 0\le j<n .
$$
At every update take all right-hand sides from the old sequence and set the two prescribed entries in the output. This maps the product of squares into itself, with contraction factor at most
$$
 \rho=\max((1+\delta)/\Lambda,\ |\lambda|+\delta)<1.
$$
The fixed sequence is an actual orbit segment. Its initial point tends to $a$ and its endpoint to $b$ as $n$ tends to infinity. Indeed, start the iteration at the length-$n$ forward sequence from $a$. Only the terminal coordinate can change on the first update, and its influence travels at most one index per update. After $n$ updates the initial point is unchanged and the distance to the fixed sequence is at most $\rho^n\operatorname{diam}_\infty D$. Starting with the backward sequence ending at $b$ gives the same estimate at the other end.

Now take any point of $W_s$ and any open neighborhood of it. Its forward trajectory has section crossings arbitrarily close to $P_s$ with the entire subsequent return sequence in $D$. This follows from convergence in distance, transverse crossings and the uniqueness of the saddle mark in the local disk. Choose such a crossing $a$ and fix the time $T_a$ it takes this trajectory to reach $a$. The fixed-time flow $\Phi_{T_a}$ is locally a diffeomorphism near the original point, by smooth dependence and uniqueness on that finite orbit segment. Thus the image of the given neighborhood under $\Phi_{T_a}$ contains a relative section neighborhood of $a$. Choose $b$ on the past tail of either connection in §§2–3, with all earlier returns in $D$. This point is in the open basin of the selected attractor. The orbit segments just constructed begin arbitrarily near $a$ and end in that basin. The original neighborhood therefore meets both basins, since membership is preserved under a finite forward shift.

The two basins are disjoint and open by local asymptotic stability. Their complement in the octant is exactly $W_s$ by the classification. Together with the last paragraph this proves the common boundary identity.
