# The global shape of the basins

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

Use the same positive octant and parameters as the [exact classification](TWO_CYCLES.md) for [Gabriel's autonomous equations](https://doi.org/10.3934/mbe.2015.12.789). The line is the one through [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). This corollary also holds on each sufficiently nearby normalized line with its own fold. Write $\gamma_2=67897/81920000$. We describe the sets **at a fixed parameter** up to smooth diffeomorphism.

| Set | At $\gamma_f$ | For $\gamma_f<\gamma\le\gamma_2$ | Shape |
|---|---|---|---|
| Equilibrium basin | $B_e$ | $B_e$ | $\mathbb R^3$ |
| Other open basin | $B_c$, algebraic approach to the fold cycle | $B_a$, basin of the attracting cycle | $S^1\times\mathbb R^2$ |
| Common boundary | $S$, exponential approach to the fold cycle | $W_s$, approach to the saddle cycle | $S^1\times\mathbb R$ |

In particular, the boundary is a **single properly embedded smooth cylinder** in the octant and the other open basin is an open solid torus. At equality the cycle itself belongs to the boundary. Just above, the attracting cycle belongs to the open solid torus. The statements describe the sets intrinsically and do not assert an ambient isotopy or a time-preserving conjugacy as parameters change.

The shapes for hyperbolic attractors are standard consequences of the structure of stable manifolds. See also [Eldering, Kvalheim and Revzen](https://arxiv.org/abs/1711.03646). We give an argument including the global embedding of the separating set and the nonhyperbolic case, where the open basin $B_c$ omits the cycle. The new ingredients needed here are the [global exclusions](THEOREM.md), [cycle count](TWO_CYCLES.md) and [description of fast and slow approach](PROFILE.md).

## 1. The boundary is embedded

At equality, $S$ is the regular zero set of the smooth function in [the profile proof](PROFILE.md#3-initial-conditions-in-the-entire-octant). Locally near the cycle it is the invariant fast surface, tangent in a transverse section to the eigendirection of the contracting multiplier.

Above the fold, [the basin theorem](BASINS.md) with the [extension through the fixed endpoint, §§4–5](TWO_CYCLES.md#4-global-classification) makes $W_s$ closed relative to the positive octant. A global stable manifold can in general be only immersed. To check embeddedness, take a small open tube about the saddle cycle $\mathcal C_s$ with compact closure disjoint from both attractors. Every point of $W_s$ sufficiently close to $\mathcal C_s$ stays in this tube for its whole future. Otherwise a sequence of such points tending to the cycle has first exits after times tending to infinity. A subsequential limit $b$ of the exit points is on the tube boundary and belongs to $W_s$ by closedness. It has an entire past in the closed tube by compactness and continuous dependence. Its future converges to $\mathcal C_s$ in distance. The closure of this entire orbit is therefore compact, invariant and disjoint from both attractors. By [the global classification](TWO_CYCLES.md#4-global-classification) and [its persistence](TWO_CYCLES.md#5-the-same-endpoint-for-nearby-lines) it can only be $\mathcal C_s$, a contradiction.

In a sufficiently small tube the points staying near the cycle forever lie in its smooth local stable manifold. To see this directly, use the [local section square and notation](BASINS.md#4-both-basins-meet-every-neighborhood-of-the-stable-set). On bounded sequences in that square prescribe $v_0$ near zero and simultaneously update $u_j$ from $u_{j+1},u_j,v_j$ and $v_{j+1}$ from $u_j,v_j$ for every $j\ge0$. The same Lipschitz bounds give a contraction in the supremum norm. For the solution near zero the implicit function theorem gives smooth dependence on $v_0$ since coordinatewise smooth maps on a smaller square have uniform derivative bounds of each order, and the derivative of the update has norm less than one. The solution tends to zero in $j$, as iteration from zero preserves sequences tending to zero and they are closed in this norm. This gives the local graph tangent to the stable direction. The tube can be chosen so every orbit staying inside has these forward returns by transversality. The graph and its short flow images form the local stable surface.

Hence $W_s$ near the cycle coincides locally with that surface, with no other sheets. For any point in $W_s$, take a fixed sufficiently late time and pull the surface back by the local flow diffeomorphism. This proves smooth embeddedness everywhere. In both cases closedness in the octant gives properness of the inclusion.

## 2. Attractors and collars

For global flow coordinates we may first make time complete. In logarithmic coordinates on the octant with vector field $F$, replace $F$ by a smooth positive multiple equal to $F$ on a large compact neighborhood of the cycles and equilibrium and equal to $F/(1+|F|^2)$ outside a larger compact region, interpolating smoothly. The resulting bounded smooth field on $\mathbb R^3$ is complete. It has the same oriented orbits, the same compact invariant sets and the same forward limits. The original forward trajectories have compact closure. The time change does not enter any quantitative estimate.

Use the following elementary construction for an attracting equilibrium or an attracting periodic orbit, including on a smooth invariant surface containing the orbit. Assume the equilibrium is a hyperbolic sink or all transverse multipliers in that manifold are contracting. In a smooth local chart at the equilibrium or a smooth tubular chart at the cycle, write $z$ for displacement from the attractor. In the periodic case let $t$ be phase modulo the period on the cycle. Then
$$
 \dot z=A(t)z+O(|z|^2),\qquad \dot t=1+O(|z|).
$$
For an equilibrium take constant $A$ and omit the phase equation. A smooth transverse frame exists in each application. For the open octant the normal plane bundle of the oriented cycle is orientable and hence trivial over a circle. On either separating surface the transverse multiplier along the cycle is positive. Indeed the full two-dimensional return has positive determinant by the variational equation along the orbit, and its other multiplier is $1$ or is greater than $1$. Thus a contracting eigenvector transported around the cycle gives a trivial line bundle after positive rescaling.

Let $U(t)$ solve the linear equation with $U(0)=I$. Its exponential decay gives a smooth positive definite matrix
$$
 P(t)=U(t)^{-T}\left(\int_t^\infty U(s)^T U(s)\,ds\right)U(t)^{-1}.
$$
It is periodic in the cycle case by $U(t+T)=U(t)U(T)$ and constant for the equilibrium. Differentiating gives $P'+A^TP+PA=-I$. A sufficiently small closed sublevel $K$ of $z^TP(t)z$ therefore has smooth strictly inward boundary and is a closed ball or a trivial closed disk bundle. The derivative is $-|z|^2+O(|z|^3)$, so only the attractor can stay in $K$ for all time.

Every point in the basin outside $K$ hits $\partial K$ exactly once in the future. The complete backward flow from $\partial K$ supplies an infinite outer collar, with smooth inverse by transversality. This collar joins smoothly to a short inner flow collar. Reparametrizing their combined time interval onto the inner collar, identically near the inner end, gives a diffeomorphism of the whole basin with the interior of $K$. This proves the first row of the table and the attracting-cycle entry. It also gives the third row by applying it **within** the embedded invariant surface of §1, where every point approaches the cycle and the cycle is transversely attracting.

## 3. The open basin at equality

Work near the fold cycle $\mathcal C$ at $\gamma=\gamma_f$. The contracting multiplier is $e^{-\kappa T}$ with $\kappa>0$. Smooth tubular coordinates $(t,u,v)$ can be chosen with $t$ modulo $T$, $S$ given locally by $u=0$, and
$$
 \dot t=1+O(r),\qquad
 \dot u=a u^2+O(|u|^3+|uv|),\qquad
 \dot v=-\kappa v+O(r^2),\qquad
 r^2=u^2+v^2,\quad a>0 . \tag{1}
$$
Here is a construction. In the bundle of tangent spaces modulo the flow direction, transport the two eigenvectors of the return with multipliers $1,e^{-\kappa T}$ by the variational equation. Multiply the second transported vector by $e^{\kappa t}$. Both vectors are now smooth periodic frames of their lines. Lift them smoothly in a transverse plane and use them for the two normal coordinates. In this frame the linear normal equations are $\dot u=0$, $\dot v=-\kappa v$. Possible linear terms in the phase equation are harmless. Subtract the local graph $u=s(t,v)=O(v^2)$ of $S$ from $u$. Invariance now makes the first normal equation divisible by $u$. Its pure quadratic coefficient is some smooth periodic function $\alpha(t)$.

The integral of $\alpha$ over a period is nonzero. Starting at $(u,0)$ on a phase section, $v$ stays $O(u^2)$ for one return, and the pure quadratic displacement in $u$ is $u^2\int_0^T\alpha(t)\,dt$. The return time change is $O(|u|)$ and contributes only to third order. This coefficient is nonzero by [the nondegenerate fold calculation](DELAY.md#1-coordinates-and-constants). Indeed changing transverse sections conjugates the returns. In coordinates with diagonal linear parts the conjugacy rescales the center quadratic coefficient by a nonzero factor, as seen by comparing the $u^2$ terms in the first component. Choose the orientation giving positive mean $a$. Replacing $u$ by $u+h(t)u^2$ with $h'=a-\alpha$ makes the coefficient constant and proves (1).

For small $\varepsilon>0$ take the closed solid torus
$$
 D_\varepsilon=\{(u+\varepsilon)^2+v^2\le\varepsilon^2\}.
$$
It touches $S$ only along $\mathcal C$. Its boundary is strictly inward except on $\mathcal C$. To prove this put $w=-u$ on the boundary. Then $0\le w\le2\varepsilon$, $v^2=w(2\varepsilon-w)$, $r^2=2\varepsilon w$. Half the derivative of the defining quadratic there is
$$
 a(\varepsilon-w)w^2-\kappa v^2+
 O\!\left(\varepsilon w^3+\varepsilon w|v|+|v|r^2\right).
$$
For $0<w\le3\varepsilon/2$, $r^2\le4v^2$, so all terms apart from $-\kappa v^2$ are $O(\varepsilon v^2)$. For $3\varepsilon/2\le w\le2\varepsilon$, the first term is at most $-a\varepsilon w^2/2$. The error is bounded by $\kappa v^2/2+O(\varepsilon^2w^2)$ by the product inequality. Thus both ranges give strict decrease for small $\varepsilon$. The remaining boundary circle is invariant.

Every point of $D_\varepsilon\setminus\mathcal C$ approaches $\mathcal C$ slowly. It stays in the closed torus, which misses the equilibrium, and it is outside $S$. Conversely, along any slow approach [the delay theorem](DELAY.md#theorem) gives $r$ bounded above and below by positive multiples of inverse elapsed time. Variation of constants in the last equation of (1) gives $v=O(r^2)$ along that approach, by exponential decay of the past forcing kernel. Hence $|u|$ is comparable with $r$ and $\dot u=a u^2+O(|u|^3)>0$ eventually. As $u$ tends to zero, $u<0$ eventually and $r^2<-2\varepsilon u$. Thus the orbit is eventually inside $D_\varepsilon$.

Each such orbit also exits this closed torus in finite backward time if started inside. Otherwise its entire closure would be compact, invariant, disjoint from the equilibrium and strictly larger than $\mathcal C$, contrary to [the equality case](THEOREM.md#4-what-happens-at-the-fold) or its [nearby version](NEARBY.md). Consequently every orbit of $B_c$ meets $\partial D_\varepsilon\setminus\mathcal C$ exactly once, transversely. The complete reparametrized flow identifies $B_c$ smoothly with
$$
 (\partial D_\varepsilon\setminus\mathcal C)\times\mathbb R
 \ \simeq\ S^1\times(S^1\setminus\{\mathrm{point}\})\times\mathbb R
 \ \simeq\ S^1\times\mathbb R^2 .
$$
This also gives a global section for the slow approaches. Its points cross once and do not return to it. The argument requires no new numerical estimates.
