# The compact global attractor at recovery

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

Work with [Gabriel's autonomous equations](https://doi.org/10.3934/mbe.2015.12.789) on [the line through Taprooted's example](THEOREM.md). This note describes a **disk of states at one parameter value**. The [earlier continuation disk](../fold-connection/surface/README.md) instead parametrizes periodic solutions over varying parameters. The two results can be read independently.

Write $\mathcal A_\gamma$ for the set of points on complete trajectories whose closure is compact **inside the open octant**. The natural attraction property here concerns compact sets of positive initial data. No uniformity is required on sets accumulating at the boundary of the octant. For background on attractors see [Zelik](https://www.mathnet.ru/eng/rm10095). The general local picture for a saddle-node cycle is classical, as in [Shilnikov et al., §11.3](https://labs.ni.gsu.edu/ashilnikov/pubs/part2s.pdf#page=191). We prove all the global implications used below.

**Theorem.** For $\gamma_2=10907/5120000\le\gamma\le171/80000$, $\mathcal A_\gamma$ is compact, invariant and attracts every compact set in the positive octant uniformly. It is contained in every closed set with this attraction property.

* On $[\gamma_2,\gamma_+)$ it is an embedded closed topological disk with boundary the attracting cycle. The equilibrium is interior relative to the disk. The saddle cycle divides the disk into an inner region flowing to equilibrium and an outer annulus flowing to the attracting cycle. Every nonstationary, nonperiodic complete trajectory in this disk approaches the saddle cycle backwards.
* At $\gamma_+$ it is an embedded closed topological disk bounded by the fold cycle. Every other point except equilibrium lies on a connection from the fold cycle to equilibrium.
* On $(\gamma_+,171/80000]$ it consists of the equilibrium alone.

Here boundary and interior of a disk refer to its intrinsic topology. All three descriptions persist for small admissible perturbations as in [PAIR.md](PAIR.md), with the upper fold moving and the two numerical cutoffs fixed.

For a metric statement keep the original rates and use Euclidean distance in the coordinates $(x,H,y)$ of [THEOREM §2](THEOREM.md), taking each state to these coordinates at its own $\gamma$. Let $d_H$ denote symmetric Hausdorff distance. Then

$$
 d_H(\mathcal A_\gamma,\mathcal A_{\gamma_+})
 =C_{\rm shape}\sqrt{\gamma_+-\gamma}+O(\gamma_+-\gamma)
 \quad\text{as }\gamma\uparrow\gamma_+,\qquad
 142.01579496819<C_{\rm shape}<142.01579496822 .                 \tag{1}
$$

The directed distance from the fold disk to the two-cycle disk is only $O(\gamma_+-\gamma)$. The [other fold](BOTH_ENDS.md) has its own expansion. The same coefficient as in (1) holds if the coordinate map at $\gamma_+$ is used throughout. The numerical coefficient depends on the metric. From above, the distance to the fold disk stays bounded away from zero.

## 1. Compactness and the past of a point

The bounds of [ROBUSTNESS §1](ROBUSTNESS.md) hold on a parameter box extended down past $\gamma_2$. They put every compact invariant set in a single compact subset $K_*$ of the open octant. The closure of any relatively compact entire orbit is invariant, by taking limits of translates on bounded time intervals. Thus all such orbits lie in $K_*$. Limits of sequences of points on them also have entire orbits in $K_*$ by the same compactness argument. This proves compactness and invariance of $\mathcal A_\gamma$. The forward bounds in that proof are uniform over compact sets of initial data. In particular the initial upper bounds and, for an initial small-$n$ excursion, the initial lower bound on $n$ may be taken uniformly. If uniform attraction failed, a sequence of such orbits shifted by times tending to infinity would have a limiting entire orbit in a compact subset of the octant with its time-zero point a positive distance from $\mathcal A_\gamma$. This is impossible. Applying uniform attraction by any other closed set to $\mathcal A_\gamma$ itself proves minimality.

Above the fold, local stability and global attraction give uniform convergence to the equilibrium on compact sets, by a finite subcover of finite-time entrances. Hence $\mathcal A_\gamma=\{e\}$ there. At or below the fold take a complete trajectory in $\mathcal A_\gamma$ outside the equilibrium and the cycles. Its alpha-limit set cannot meet either locally asymptotically stable object. Indeed, entrance arbitrarily far back into a sufficiently small neighborhood would put the present point arbitrarily close by stability. The alpha-limit is nonempty, compact and invariant. By [the equality result](THEOREM.md) or [the global two-cycle exclusion](PAIR.md) it is precisely the fold or the saddle cycle, respectively. In particular this statement uses exclusion of *all* other compact invariant sets disjoint from the attractors, including possible homoclinic trajectories.

## 2. A graph containing every sufficiently early return

Use $(h,v)$ and $(P,V)$ from [PAIR §1](PAIR.md), and write $r=6400\gamma$. We include the equality case $r=r_f$ in the derivative bounds. Here $V$ denotes the second return coordinate. Set $I=[-.04,.04]$ and $J=[-.002,.002]$. Denote the two fixed abscissae in $I$ by $h_a<h_s$, and set $h_a=h_s=0$ at equality. We first work on the fixed line.

Take the complete metric space of functions $w:I\to J$ with Lipschitz constant at most $.1$, with the supremum norm. Extend each by constants as far as $h=\pm.06$. Apply the return to the extended graph, restrict to output abscissae in $I$, and write the resulting graph as $Tw$. Here are the estimates justifying this construction.

1. The output ordinate lies inside $J$ since $.336(.06)^2+.065(.002)+.235(.001125)<.002$. At the two ends the output abscissae straddle $I$, by $|P-h|\le.149(.06)^2+1.113(.002)+.343(.001125)<.02$.
2. The horizontal map $h\mapsto P(h,w(h))$ is increasing with lower difference quotient $.96-1.113(.1)=.8487$. The vertical change per input horizontal distance is at most $.06+.065(.1)=.0665$. Their ratio is below $.1$.
3. For two graphs separated by at most $d$ in supremum norm, the preimages of the same output abscissa differ by at most $1.113d/.8487$. Thus $\|Tw_1-Tw_2\|_\infty\le(.065+.0665\cdot1.113/.8487)d<.153d$ for $d>0$.

Let $w=w_r$ be the unique fixed graph and $G(h)=P(h,w(h))$. If $h$ and $P(h,v)$ belong to $I$ and $v\in J$, then

$$
 |V(h,v)-w(P(h,v))|\le .153|v-w(h)|.                            \tag{2}
$$

Indeed compare the given point to the preimage on the extended graph of the same output abscissa. The calculation in item 3 uses just its horizontal displacement and the vertical discrepancy at $h$. Thus every sequence of returns with its entire past in $I\times J$ lies on this graph. In particular it contains both fixed points. The past convergence from §1 guarantees eventual entrance into this graph in negative time, using the transverse section of the limiting cycle.

On $I$, whenever $G(h)\in I$, compare to the graph $\psi$ of [PAIR §1](PAIR.md), defined by $V(h,\psi)=\psi$. Invariance on the output interval gives

$$
 (1-.065)|w(h)-\psi(h,r)|\le .1|G(h)-h|,\qquad
 |G(h)-h-f(h,r)|\le \frac{1.113\cdot.1}{.935}|G(h)-h|.           \tag{3}
$$

Thus $G(h)-h$ has the sign of $f$. For $h_a<h<h_s$ it is negative, since monotonicity forces $G(h)\in I$ there. For $h>h_s$ it is positive even if the output is beyond $.04$. For $h<h_a$ the output cannot fall below $-.04$ on the part needed below. To see this without assuming invariance at the left edge, observe that (3) gives positive displacement just to the left of $h_a$. A change of sign farther left would give another fixed point in $I$, impossible by (3). The same argument applies at equality, with $f>0$ on both sides of zero.

It follows that every mark with $h_a\le h\le .032$ on the graph has an infinite backwards sequence there. For $h>h_s$ the past decreases to $h_s$, and for $h_a<h<h_s$ it increases to $h_s$. A mark with $h<h_a$ cannot have past tending to $h_s$ in this graph. Each of the stated sequences gives an actual past orbit since the first returns have durations bounded away from zero.

## 3. Gluing the disk

Let $a=.032$ and $b=G^{-1}(a)$ in $(h_s,a)$. Write $\Psi_r(h,s)$, $0\le s\le1$, for the point on the return arc from $(h,w(h))$ at the fraction $s$ of its first return time. Here and below the marked coordinates are converted back to states on the flow. Put

$$
 d_0(\lambda)=h_a+(a-h_a)\lambda,\qquad
 d_1(\lambda)=G^{-1}(d_0(\lambda)),\qquad
 d_s=(1-s)d_0+s d_1 .
$$

For $0\le\lambda\le1$ the map $(\lambda,s)\mapsto\Psi_r(d_s(\lambda),s)$ agrees at $s=0,1$. It embeds the quotient $[0,1]\times(\mathbb R/\mathbb Z)$ as a closed annulus. For fixed $s$ the function $d_s$ is strictly increasing. Two interior points of arcs can agree only if their most recent marks agree, by uniqueness and the first-return property, and then their elapsed times agree. Endpoints give just the stated seam identification. A continuous injection from this compact quotient is an embedding. Its boundaries are the cycle at $h_a$ and the simple closed curve

$$
                       L_r(s)=\Psi_r((1-s)a+sb,s).
$$

The saddle circle, when distinct, is a level of $\lambda$, since $G(h_s)=h_s$. All annulus points strictly between the two cycles tend to the attracting cycle. Every point of the annulus, including its exit loop $L_r$, has its entire strictly negative orbit in the annulus away from $L_r$. Indeed along a single arc $h$ is constant while the upper edge decreases from $a$ to $b$. At a seam the backward label changes from $h$ to $G^{-1}(h)$. These statements give strict inclusion backwards even at the seam itself. Starting in the annulus with $h>h_s$ the forward trajectory reaches $L_r$ in finite time. Otherwise the successive labels would increase to a fixed point in $(h_s,a]$. No positive-time image of $L_r$ can meet the annulus, by the negative-time description.

Every point of $L_r$ has relatively compact past and future. At equality it must tend to equilibrium. Returning asymptotically to the fold would give a forbidden compact invariant set off equilibrium. Below equality a return to the saddle is ruled out in the same way by [PAIR §3](PAIR.md). At least one point of $L_r$ tends to equilibrium, since the connection to equilibrium in [PAIR §4](PAIR.md) has early marks on the graph by (2) and must cross $L_r$. Since $L_r$ is connected and the two attracting basins are open, every point of $L_r$ tends to equilibrium.

Take $L_r\times[0,\infty]$, collapse its circle at infinity to a point, and map each finite pair to its forward image at the given time, with the collapsed point mapped to $e$. This is a continuous map of a closed disk, by uniform convergence on the compact loop and stability of $e$. It is injective by flow uniqueness and the no-return property of $L_r$. It meets the annulus exactly along $L_r$, so gluing the two gives a closed disk. The description of negative limits in §1 and the graph argument in §2 show that every point in $\mathcal A_\gamma$ is represented. Conversely every point represented has a relatively compact entire orbit. This proves the topology and all the connections claimed.

For nearby normalized parameters use the fixed section chart of [ROBUSTNESS §2](ROBUSTNESS.md). All graph estimates have strict margins on compact boxes, so a common small perturbation preserves them, including the coverage of $I$ and the strict displacement signs at $h=\pm.032$. The graph estimates at the central line include the entire closed segment $[\gamma_2,\gamma_+]$. The fixed points stay inside $|h|<.025$ and are exactly the continued pair or the fold, by [PAIR §4](PAIR.md) and the local fold description. The section map on the larger rectangle is still a first return to the marked section. One can use the same strict crossing and no-intermediate-mark estimates in [CENTRAL.md](CENTRAL.md), or a small enlargement in the chart. In the two-root case $G(h)-h<0$ between the roots. For example (3) still holds with slightly relaxed constants, and $f$ is strictly convex by the strict bounds in [PAIR §1](PAIR.md). At equality the sign is positive on both sides. The argument applies also to parameter sequences converging to a central endpoint, by smooth dependence of the return and its derivatives on a neighborhood of the boxes. Sections 1–3 therefore give the stated persistence.

## 4. Hausdorff distance on the side with two cycles

Write $\epsilon=r_f-r=6400(\gamma_+-\gamma)$. All estimates here are on the central parameter line as $\epsilon\downarrow0$. The contraction in §2 is uniform. The return map is smooth in $r$ on the compact domains, so the graph transform for any fixed admissible input graph varies by $O(\epsilon)$ in the supremum norm. This follows using the lower horizontal quotient in §2 to bound the displacement of the inverse as well. Hence $\|w_r-w_{r_f}\|_\infty=O(\epsilon)$ by contraction. The same estimate holds for $G$, for the inverse at $a$, and for $\Psi_r(h,s)$ at fixed $h,s$. We use the smooth arc map on the entire section box even when an arc is outside the annulus.

For each $s$ the annular label interval is $[h_a,(1-s)a+sb]$. Its upper endpoint moves by $O(\epsilon)$, and its lower endpoint at $r_f$ is zero. Thus every point of the fold annulus, and every point of the nearby annulus with $h\ge0$, has a counterpart within $O(\epsilon)$ on the other annulus, uniformly. This uses the uniform Lipschitz bound in $h$. The same two-sided $O(\epsilon)$ estimate holds on the disk attached to $L_r$ by matching loop parameter and forward time. To justify unbounded times, the entire central loop enters a common small convex Lyapunov ball about the equilibrium by some fixed time, as do the nearby loops. The vector field there contracts differences for a fixed quadratic norm by the strict Lyapunov inequality on all nearby Jacobians. The fields at the two parameters differ by $O(\epsilon)$ on that ball. The norm of a difference of matched trajectories has upper right derivative $\le-c$ times that norm plus $O(\epsilon)$ for some $c>0$. This proves the uniform estimate using finite-time dependence up to entrance. We may use the same chart through the argument, since the equilibrium in $(x,H,y)$ is independent of $\gamma$.

The only possible leading contribution is therefore from $h_a\le h<0$. The [fold expansion](CENTRAL.md) and smoothness give

$$
           h_a=-\sqrt{\epsilon/\kappa}+O(\epsilon),\qquad
           \kappa=-J_{\rm aug}/(2B_0^2)>0,                         \tag{4}
$$

where $J_{\rm aug}$ is the augmented determinant there. The Taylor remainder of the smooth graph $r=\mathcal R(H)$ is $O(h^3)$ after its quadratic term. At the fold $\psi(h,r_f)=O(h^2)$ and $f(h,r_f)=O(h^2)$. By (3), $w_{r_f}(h)=O(h^2)$ near zero. Thus the smooth return arc as a function of the initial mark, evaluated on the graph, gives uniformly on the additional part

$$
              \Psi_r(h,s)=c(s)+hQ(s)+O(\epsilon),                  \tag{5}
$$

where $c(s)=\Psi_{r_f}(0,s)$ parametrizes the fold orbit for $0\le s\le1$. Here $Q(s)$ is the derivative in initial direction $(0,1,k)$ in $(x,H,y)$ at the fold, including variation of the time at fraction $s$. Write $Q_\perp$ for its projection perpendicular to $c'(s)$. This removes the time derivative contribution, so we can equivalently project the fixed-time variation $U(s)$ in the same direction. The norm is everywhere positive by transversality at the initial section and invertibility of the finite-time variational flow.

For the upper bound, use the point on the periodic fold orbit at the shifted parameter $s+h\langle Q,c'\rangle/\|c'\|^2$ modulo one. By (5) its distance is at most $|h|\|Q_\perp(s)\|+O(\epsilon)$, uniformly even at the seam.

For the lower bound fix any $s\in(0,1)$ and take $h=h_a$. A nearest point of the fold disk must tend to $c(s)$ by the upper bound. By compactness and the embedding in §3, it is on the annulus at labels $h'\ge0$, $s'$ with $(h',s')\to(0,s)$. Its expansion is

$$
 c(s)+h'Q(s)+(s'-s)c'(s)+O((h')^2+|s'-s|^2).
$$

The linear map with columns $Q(s)$ and $c'(s)$ is injective. Hence $h'+|s'-s|=O(\sqrt{\epsilon})$ by the upper bound and (5). Projecting the difference of the two points onto the unit direction of $Q_\perp(s)$ now gives distance at least $|h_a|\|Q_\perp(s)\|-O(\epsilon)$. We may choose one fixed **interior maximizer**. Indeed the neutral eigenvector returns to itself under the section derivative, so $Q(1)=Q(0)=(0,1,k)$. Its norm there is below $1.25$, whereas the projected maximum in §5 is greater than $3.67$. Combining the two estimates with (4) proves (1) with

$$
             C_{\rm shape}=\frac{80}{\sqrt{\kappa}}\max_{0\le s\le1}
                         \frac{\|F(s)\times U(s)\|}{\|F(s)\|},       \tag{6}
$$

where $F$ is velocity in forward scaled time. Replacing the $\gamma$-dependent coordinate map by its value at $\gamma_+$ changes the comparison by $O(\epsilon)$ on the common compact set. Above the fold the attracting set is the same single point, so the positive one-sided jump is the maximum distance from that point to the fold disk.

## 5. Certifying the transverse maximum

[profile.cpp](profile.cpp) reads [the fold seed](right.txt) with the closed cube radius $10^{-22}$ as in [CENTRAL §1](CENTRAL.md). It recomputes $k,\kappa$ by the determinant formulas there. The state and derivative pair starts at $(-1,H_f,y_f)$ and $(0,1,k)$ at fixed $r_f$. It uses the same integer interval flow with derivative slots for value and one first variation. The input time is divided by the panel count and each positive step is checked by the Picard inclusion and Taylor expansion with interval remainder in [the shooting proof](../periodic-fold/PROOF.md).

Let $N=F\times U$, $D=\|F\|^2$ and $v=\|N\|^2/D$. Along the trajectory, with derivative in scaled time,

$$
 A=DF\,F,\quad T=DF\,U,\quad
 N'=A\times U+F\times T,\quad v'=2(\langle N,N'\rangle-v\langle F,A\rangle)/D .
$$

Here $DF$ is the spatial Jacobian of the vector field. The computation encloses the maximum of $v$ over the **entire** period. All initial panel endpoints are evaluated. On each panel the tube gives an enclosure of $v,v'$ when $D$ is bounded away from zero. A derivative of strict sign puts the maximum at an already evaluated endpoint. An upper bound below a sampled lower bound permits discard. Otherwise intersect the direct upper estimate with the upper estimate obtained from the left endpoint and the derivative times the possible elapsed interval. When that upper bound is within $5\cdot10^{-12}$ of the current lower bound or lower, include it in the global upper bound. All other panels, including any without a positive denominator bound, are bisected. Each new midpoint is enclosed with order 22 and added to the endpoint comparisons. The two child tubes are checked separately. Failure at depth 40 would abort. Square roots round outwards by integer square roots and addition of one upper grid unit.

The [recorded enclosures](profile.txt) start from 288 panels of order 40 and 320 of order 42. Both bound $\max\|Q_\perp\|$ between $3.678666472507$ and $3.678666472509$. The [rational checks](disk_bounds.py) cover the graph estimates and the printed comparisons. These computations certify a coefficient of a limiting distance, without a quantitative error bound at any specified nonzero separation from the fold.
