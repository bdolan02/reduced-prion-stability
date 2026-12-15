# Motion on the disk and recurrence in the octant

[bdolan02](https://github.com/bdolan02) · Computer-assisted mathematics with OpenAI Codex (GPT-6)

This note gives consequences of [the count and global exclusions](README.md) for [Gabriel's limiting ODE](https://doi.org/10.3934/mbe.2015.12.789) on the line through [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). They also hold on the nearby parameter lines of that theorem with the respective equilibrium and folds. We work at one fixed choice of parameters at a time.

Write $\Phi_t$ for the original forward flow on the open positive octant $\Omega$. Use $\mathscr D$ for the compact global attractor of compact sets. Its points are precisely the states on entire trajectories with relatively compact image in $\Omega$. Write $e$ for the equilibrium. At a fold write $F$ for the fold cycle, and between folds use $A$ for the attracting cycle and $S$ for the saddle cycle. Let $Z$ be the union of $e$ and the cycles present at these parameters.

## 1. What can recur

For the **original time** the recurrent, nonwandering and chain recurrent sets in $\Omega$ are all $Z$. Here chains have finitely many positive-time legs of durations at least $T$, with jumps shorter than $\varepsilon$ in Euclidean distance. Chain recurrence requires a chain of at least one leg from the point to itself for every $T,\varepsilon>0$. Nonwandering requires returns of every neighborhood to itself at arbitrarily late times.

Points of $Z$ have exact returns. For $x\notin\mathscr D$, choose a compact neighborhood $U$ of $\mathscr D$ in $\Omega$ missing $x$ and a compact neighborhood $B$ of $x$ disjoint from $U$. Uniform attraction of $U\cup B$ puts its images at all sufficiently late times inside $U$ at positive distance from the complement, uniformly. Thus $B$ does not meet its late images. For sufficiently large $T$ and small $\varepsilon$ every chain from $x$ enters $U$ after one leg and cannot leave it.

For $x\in\mathscr D\setminus Z$ use the same argument with the attracting object approached by $x$ in place of $\mathscr D$. Indeed the [disk description at a fold](../right-recovery/DISK.md#3-gluing-the-disk) and [its counterpart at the other fold](../right-recovery/BOTH_ENDS.md) put all such points in the basin of $e$. The [two-cycle description](../witness-count/README.md#5-the-disk-of-states) puts them in the basin of $e$ or $A$ between folds. Choose $U,B$ compactly inside that basin. Uniform attraction there follows from stability and finite subcovers of finite-time entrances. This proves the assertion. At a fold the open set of algebraic approach to $F$ is outside the disk.

**Invariant probabilities.** Use invariance under $\Phi_t$ for every original time $t\ge0$. Every invariant Borel probability on $\Omega$ is a convex combination, with unique coefficients, of $\delta_e$ and the normalized original-time measures on the cycles present. The ergodic probabilities are exactly $\delta_e$ and those individual cycle measures. Indeed a wandering neighborhood missing all sufficiently late returns has zero measure. Its inverse images under multiples of a sufficiently large time are pairwise disjoint and have equal measure by invariance. Countably many such neighborhoods cover $\Omega\setminus Z$ by second countability. Invariance on one cycle yields the unique uniform time measure by averaging through one period. The supports in the list are disjoint.

For each individual solution the continuous-time averages of **every continuous observable** converge to the average on its limiting equilibrium or cycle. Each trajectory has compact closure in $\Omega$. Every subsequential weak limit of time-averaged point masses there is invariant by translating the integration interval. Such a limit is supported on the omega-limit set, a single member of the list. Uniqueness there proves convergence. A phase limit in the original time is unnecessary, which matters at [the lower](../fold-threshold/DELAY.md) and [upper](../right-recovery/DELAY.md) folds.

**Entropy on compact sets.** For any fixed $t>0$, the map $f=\Phi_t$ has zero topological entropy on each nonempty compact forward invariant set $K$ of that map. Here is a direct open-cover proof. Fix a finite relative open cover $\mathcal U$ of $K$. For each $n$ consider the join of its first $n$ pullbacks, starting at zero. One can cover $K\cap Z$ by at most $M$ members of this join, independently of $n$. In normalized time on each circle $f$ is a rotation. Subdivide into arcs so short that all their translates intersected with $K$ have diameter below a Lebesgue number of the cover. Each initial arc in $K$ then requires at most one joined set. Allow one more for the equilibrium and take $M\ge1$.

For fixed $n$, cover the compact complement of these chosen open sets in $K$ by finitely many open subsets of join members, each missing its own sufficiently late returns. Such sets exist by the nonwandering assertion. Say there are $J$ of them. The number of visits of an $f^n$ orbit to each is bounded by its return cutoff plus one when measured in block units, since its first and last visits cannot be farther apart. Thus at most some fixed $R_n$ positions in any $k$ successive blocks require one of the extra sets. A subcover of the length $kn$ join has size at most
$$
 \sum_{j=0}^{\min(k,R_n)} {k\choose j} J^j M^{k-j}.
$$
Use the value one for the term $J^0$. The entropy of the cover is at most $(\log M)/n$ for every $n$, as required. We use only compact-set entropy here.

## 2. A disk model after changing time

When there is a cycle, there is a smooth strictly positive $\nu$ on $\Omega$, equal to one outside a compact subset, such that the flow restricted to $\mathscr D$ in time $d\tau=\nu(x)\,dt$ is topologically conjugate to the corresponding flow on the closed unit disk below. The angle $\phi$ is in turns, and at $\rho=0$ all angles are identified.

| Case | $d\rho/d\tau$ | $d\phi/d\tau$ for $\rho>0$ | Distinguished radii |
|---|---|---|---|
| Fold | $-\rho(1-\rho)^2$ | $1$ | $e$ at $0$, $F$ at $1$ |
| Strictly between folds | $\rho(1-\rho)(\rho-1/2)$ | $1$ | $e$ at $0$, $S$ at $1/2$, $A$ at $1$ |

Outside the closed window $\mathscr D=\{e\}$. The conjugacies are on the compact attractors only. They assert neither a time-preserving identification in the original clock nor a smooth embedding of the whole disk. The clock and identification may depend on the parameters.

**Phases.** On a smooth tube about each periodic orbit choose a smooth circle coordinate extending normalized original time on the orbit, for instance by tubular projection. Its derivative along the field is strictly positive on a small tube by compactness. Use disjoint tubes and smooth cutoffs to choose a smooth positive $\nu_0$ equal to this derivative on smaller tubes and one outside a compact set. In the resulting time $u$, phase increases at unit speed on each smaller tube. Complete orbits on the compact disk remain complete. Convergence and the uniform convergence of compact families toward a cycle or equilibrium are preserved, since the factors are bounded above and below by positive constants.

## 3. At a fold

Use the [exit loop construction](../right-recovery/DISK.md#3-gluing-the-disk) at either end. Every point of $\mathscr D$ outside $\{e\}\cup F$ lies on exactly one trajectory through the loop, with a unique elapsed time $u\in\mathbb R$ since crossing the loop. On the section, successive inverse iterates of the outer abscissa decrease to the fold abscissa. They bound all the earlier labels from above, while the fold bounds them from below. The return times are bounded above and away from zero, and the arcs depend continuously on their labels. Thus the whole loop approaches $F$ uniformly in negative time. In positive time it approaches $e$ uniformly.

The exit may be chosen closer to the fold by replacing the outer abscissa $a$ of that construction by any value strictly between the fold and $a$. Monotonicity and the absence of another fixed mark give the same single-exit property. Choose it close enough that the entire intervening closed annulus is in the unit-speed tube. Orient and parametrize this exit by $s\in\mathbb R/\mathbb Z$ using the arc-fraction coordinate of the construction. The phase of its points is $s+\delta(s)$ modulo one for a continuous real periodic $\delta$. Indeed, within the annulus the exit loop is homotopic to the fold loop traversed in forward time once. Its phase therefore has degree one, giving the lift of the difference from $s$.

Let $R$ solve the fold radial equation in §2 with $R(0)=1/2$. Map the point at elapsed time $u$ from label $s$ to
$$
       \rho=R(u+\delta(s)),\qquad
       \phi=s+u+\delta(s)\pmod{1}.
$$
Since $R$ is strictly decreasing from $1$ to $0$, the two output coordinates determine $s$ and then $u$ uniquely on the open annulus. This map uses no further change of time. At the past end, the angle is exactly the tubular phase, since the entire negative orbit is in the tube. At the future end all angles collapse to the center. The shift $\delta$ is bounded. Thus the inverse extends continuously to the closed disk, sending the boundary angle to the point of matching phase on $F$ and the center to $e$. Uniform convergence over labels gives continuity also for sequences of varying angles. A continuous bijection from this compact disk to the attractor is a homeomorphism, and the formula intertwines both flows.

## 4. Between the folds

Use the small [unstable annulus](../witness-count/README.md#5-the-disk-of-states) at $S$, inside its unit-speed tube. The two exit loops are smooth and transverse. Each can be parametrized by its tubular phase $s$ at exit. In detail, the unstable line over $S$ is trivial because the transverse multiplier is positive. On the smooth local unstable surface one can use tubular phase and a signed normal coordinate to $S$ in that surface. Write the equations in this tube on the unstable surface as
$$
 \dot\theta=1,\qquad \dot z=b(\theta)z+O(z^2),\qquad
 \bar b=\int_0^1b(\theta)\,d\theta=\log\lambda_u>0
$$
where $\lambda_u$ is the unstable return multiplier. Indeed the scalar variational equation over one turn gives this multiplier, unchanged by a time change. With $w(\theta)=\exp(2\int_0^\theta(\bar b-b(v))\,dv)$ one has $\frac{d}{du}(wz^2)=(2\bar b+O(z))wz^2$. The periodic weight is positive. Its small positive levels $wz^2=c$ give the two transverse exit graphs. Their entire past stays inside, converging uniformly to $S$.

Use elapsed time $u$ from the unique exit on each branch. The trajectories approach their respective sinks uniformly over labels as $u\to+\infty$. The coordinates $(s,u)$ are smooth on the open strips. Indeed flow and transversality give local smooth charts, and there are no identifications. The parametrization on each is an embedding because sequences with unbounded $|u|$ approach the end sets along a subsequence. The two strips, the two cycles and $e$ exhaust the disk.

**Sign of transport.** On the branch going to $A$, take $T>0$ large enough that for all $u\ge T$ the loop is in the unit-speed tube at $A$. Its phase as a map from $s$ to the circle has degree **plus one**.

Here are the orientation details. Measure the degree of the exit loop in $B_A$ with the generator given by $A$ in forward time, using the basin diffeomorphism in [§4 of the basin proof](../witness-count/README.md#4-geometry-of-the-two-basins-and-branches). Pushing the loop forward any finite time is a homotopy there. Projection in a small tube of $A$ reads exactly this signed degree. The choice of a sufficiently small positive phase loop in the unstable annulus makes no difference. All such loops on that side are homotopic in the punctured half-annulus since the phase there identifies its first homology generator, oriented by $S$ in forward time.

This integer is locally constant under parameter continuation within the classified two-cycle region. Hyperbolicity supplies continuously varying local unstable surfaces, phases and transverse exit circles near a reference pair. Choose a common finite time for the reference exit to enter the interior of a small attracting tube at $A$. A smaller positively trapping neighborhood may be taken inside the phase tube by the periodic Lyapunov construction. Finite-time continuity gives the same entrance for all close parameters. Phase at this common time varies by a homotopy of maps of the circle. These arguments may equally use the original positive flow times for the degree computation.

It suffices to compute the sign once. Shrink the common relative normalized parameter neighborhood to a connected ball intersected with the admissible side if necessary. The strict two-cycle region is connected, by using the relative position $(\gamma-\gamma_-)/(\gamma_+-\gamma_-)$ as the last coordinate. At an interior parameter sufficiently close to the upper fold use the [embedded annulus of return arcs](../right-recovery/DISK.md#3-gluing-the-disk) between $A$ and $S$. Its loops of constant radial label pass continuously from $A$ in forward time to $S$ in forward time as the arc fraction traverses a turn. Each intervening loop lies in $B_A$. For loops sufficiently close to $S$ on this side all inverse abscissae stay between their starting values and $h_s$ by the increasing inverse map. Thus the entire past stays in the local tube and these loops lie on the local unstable surface. They have positive phase degree there by continuity up to $S$. Homotopy through the annulus to $A$ gives the asserted plus sign.

**Matching the two phases.** On the $A$ branch take the smooth periodic real lift $\delta(s)$ of the phase at $T$ minus $s+T$, possible by the sign just proved. The phase at every $u\ge T$ is then $s+u+\delta(s)$ modulo one. Choose a smooth real cutoff $\chi$ equal to zero near and below zero and to one near and above some $L>T$. By rescaling a fixed cutoff choose $L$ so large that $\|\chi'\|_\infty\|\delta\|_\infty<1/2$. Put
$$
        \sigma_s(u)=u+\chi(u)\delta(s).
$$
The derivative lies between $1/2$ and $3/2$ and $\sigma_s$ is an increasing diffeomorphism of the line for each label. On the $e$ branch put $\sigma_s(u)=u$.

The derivative in $u$ is a smooth positive function on the strips equal to one except on a compact subannulus of the $A$ strip. It extends to a smooth positive function $\nu_1$ on $\Omega$ equal to one on the rest of the attractor and outside a compact set. For example, extend the logarithm from a slightly larger embedded annulus, where it vanishes near the ends, by a tubular projection and smooth cutoff and then exponentiate. Such a neighborhood of the support can avoid the rest of the disk outside the larger annulus by compactness and the embedding. Now use $\nu=\nu_0\nu_1$. The new elapsed time from each exit is exactly $\sigma_s(u)$.

Let $R_e,R_A$ solve the second radial equation in §2 from $1/4,3/4$, respectively. On the branch labelled by $i=e,A$ send $(s,u)$ to
$$
       \rho=R_i(\sigma_s(u)),\qquad \phi=s+\sigma_s(u)\pmod 1.
$$
On each open annulus, recover $\sigma_s(u)$ from the radius by strict monotonicity, recover $s$ from the angle and then invert in $u$. At both past ends the angle is exactly the prescribed phase of $S$. At the $A$ end it matches the prescribed phase of $A$. At the $e$ end all angles collapse. The inverse therefore extends continuously and bijectively from the two open annuli to the closed disk by the uniform limits above, using the same identification of $S$ from both sides. Compactness gives the homeomorphism. The differential equation for the elapsed time makes it a conjugacy in the changed clock.

## 5. All compact invariant sets

In either disk model choose independently a closed subset of the exit labels in each open annulus, possibly empty. Include every complete orbit with a chosen label and both its limit sets. One may adjoin any subset of the remaining distinguished objects, always taking a full cycle when it is included. These are exactly the compact invariant subsets of $\Omega$ with full invariance in both time directions.

Indeed such a set lies on the global attractor. Its intersection with each exit circle is closed. By full invariance and compactness, each label forces its entire trajectory and both limiting objects. Conversely the indicated unions are closed by compactness of the labels and uniform convergence to the respective end sets. Both descriptions are unchanged by a positive bounded change of speed bounded away from zero. In the exterior case only the empty set and the equilibrium singleton occur.
