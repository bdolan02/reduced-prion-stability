# Phase at the fold and the time to reach equilibrium from below

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

At the threshold, distance to the periodic orbit can tend to zero without convergence to any one time shift of it. Just below the threshold, the time to enter a small attracting neighborhood of the equilibrium depends on **which side of the basin boundary the initial state belongs to at the threshold**. The local delay becomes a global result because the [classification at equality](THEOREM.md#4-what-happens-at-the-fold) rules out a second long passage after departure.

Use the central line of [the threshold theorem](THEOREM.md) for [Gabriel's limiting equations](https://doi.org/10.3934/mbe.2015.12.789), in the chart from [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). Write $\mathcal C$ for the fold orbit, $T_f$ for its period in model time, and $e$ for the equilibrium. Choose a small fixed open neighborhood $N$ of $e$ given by a strict quadratic Lyapunov sublevel, positively invariant for all exponents close to $\gamma_f$, with closure disjoint from the fold orbit. Such a sublevel exists by the Hurwitz test. For $\gamma<\gamma_f$ set
$$
 \tau_\gamma(b)=\inf\{t\ge0:\ \Phi^\gamma_t(b)\in N\},
$$
where $\Phi^\gamma_t$ is the flow at exponent $\gamma$. The result is unchanged for other sufficiently small neighborhoods of $e$ by comparison with two such sublevels.

## Theorem

At the fold, the open octant is the disjoint union of the following sets.

* $B_e$ consists of the states tending to equilibrium.
* $B_c$ consists of the states approaching the fold orbit at an algebraic rate. Their distance to the orbit is bounded above and below by positive multiples of $1/t$ for sufficiently large $t$.
* $S$ consists of the states approaching the fold orbit exponentially, including the orbit itself.

The sets $B_e,B_c$ are nonempty and open, and $\partial B_e=\partial B_c=S$ relative to the octant. Points in $S$ have asymptotic phase. Points in $B_c$ do not. More precisely, for successive late local crossings at times $t_n$ of an orbit from $B_c$,
$$
 t_n=nT_f+D\log n+C_b+O_b((\log n)/n),\qquad
 486.83100140<D<486.83100142.
$$
Here the indexing can begin at any sufficiently late crossing.

As $\gamma\uparrow\gamma_f$, for **each fixed positive initial state** $b$,
$$
 \boxed{
 \lim\sqrt{\gamma_f-\gamma}\ \tau_\gamma(b)
 =
 \begin{cases}
 0& b\in B_e,\\
 C/2& b\in S,\\
 C& b\in B_c,
 \end{cases}
 \qquad 280.13870220<C<280.13870221.}
$$
For any nonempty compact set $K$ of positive initial states one also has
$$
 \limsup_{\gamma\uparrow\gamma_f}\sqrt{\gamma_f-\gamma}\ \sup_{b\in K}\tau_\gamma(b)
 \le C.
$$
The limit of this scaled supremum is $C$ whenever $K$ meets $B_c$. The [two-term formula](PROFILE.md) gives the sharp supremum for every compact set, including those that miss the slow basin. It also treats moving initial states.

For each fixed $\theta$ in a sufficiently small [parameter neighborhood](NEARBY.md), the same conclusions hold with their own smooth positive constants, using the time unit $\mu t$ there. Its size is unspecified. All bounds are for the autonomous mathematical model.

**Context.** Inverse square-root delay near a generic saddle-node is classical. See [Kuehn's discussion](https://arxiv.org/abs/0807.1546). The [earlier local passage theorem](../first-loss/passage/PASSAGE.md#4-the-slow-passage-and-its-leading-constant) already bounds the number of returns from a specified strip for this model. It permitted re-entry. Here we prove a first-entrance law for arbitrary initial states and a sharp bound on compact sets. The phase conclusion also needs a nonzero period derivative.

## 1. Coordinates and constants

Work first at a fixed parameter line in the neighborhood of [the counting theorem](NEARBY.md), including the central one. Write
$$
 r=6400\gamma,\quad r_f=6400\gamma_f,\quad \Delta=r_f-r\ge0.
$$
Use the local transverse disk through the fold mark, the same disk for nearby $\Delta$ on this line. Its smooth return $F_\Delta$ and return time $P_\Delta$ are defined by crossings near one period, with $P_0(0)=T_f$. Shrink the disk so these are the successive local crossings for trajectories staying near the cycle. This is possible by transversality, since the central period arc away from a small interval at each end is disjoint from the disk. Selected arcs have a common positive lower time bound and a common finite upper bound, and their union has compact closure disjoint from $\overline N$.

Use smooth section coordinates $(u,v)$ centered at the fold mark, independent of $\Delta$, in which the derivative there is diagonal with eigenvalues $1,\lambda$, $|\lambda|<1$. The [nondegeneracy argument](BASINS.md#1-two-sides-at-the-fold) and the side on which pairs exist give, after orienting $u$,
$$
 \begin{aligned}
 u_+-u&=A u^2+B\Delta+
 O\big(|u|^3+|uv|+v^2+\Delta(|u|+|v|)+\Delta^2\big),\\
 |v_+|&\le q |v|+K_0(u^2+\Delta),\\
 P_\Delta(u,v)&=T_f+P_u u+O(u^2+|v|+\Delta),
 \end{aligned} \tag{1}
$$
with $A,B>0$, $|\lambda|<q<1$, $K_0<\infty$. Indeed along the fixed-point branch $v'(0)=0$ and $\Delta''(0)<0$ in the coordinate $u$. Differentiating its first equation twice gives $2A+B\Delta''(0)=0$. Thus both coefficients have the same sign. The derivative in the $v$ component and smoothness give the second estimate.

The constants in the theorem are
$$
 D=-P_u/A,\qquad C=\frac{T_f\pi}{80\sqrt{AB}} . \tag{2}
$$
On the central line, take $v=y-Y(H)$ and $u=H-H_f-s_*v$ from [the local passage proof, §4](../first-loss/passage/PASSAGE.md). Its coefficient $\beta$ is $B$ here, distinct from normalized saturation. Its curvature $\kappa=R''(H_f)/2$ gives $A=\kappa B$ since $u=H-H_f$ along the branch. In the [shooting equations](../periodic-fold/PROOF.md), let $a,b,c,d$ be the columns of the derivative of the closing residual with respect to $H,y,L,r$. Put $B_0=\det[b,c,d]$ and let $J$ be the determinant of the augmented derivative. The earlier computation gives
$$
 B=\frac{B_0}{c_x(1-\lambda)},\qquad
 \kappa=\frac{J}{2B_0^2},\qquad
 P_u=128\,\frac{\det[a,b,d]}{B_0}.
$$
For the last identity differentiate the closing equations along the branch. Replacing the second column of $[b,c,d]$ by $-a$ gives $\det[a,b,d]$ by the signs of the exchange and negation. Since $r'(H_f)=0$, $v=0$ along the branch and $P=128L$, this is the fixed-parameter period derivative in (1).

The [additional calculation](delay.cpp) uses the entire certified fold cube of radius $10^{-22}$ with the same outward integer arithmetic as [the shooting proof](../periodic-fold/PROOF.md). It computes the derivatives twice, with 288 panels and order 40, then 320 panels and order 42. For a positive interval $[a,b]/Q$ at scale $Q=2^{224}$, use endpoints $\lfloor\sqrt{aQ}\rfloor$ and $\lfloor\sqrt{bQ}\rfloor+1$ divided by $Q$. For $\pi$ use $16\arctan(1/5)-4\arctan(1/239)$ with 21 alternating terms and the first omitted term. The [enclosures](delay.txt) imply (2) with the stated bounds, in particular $P_u<-120.88945$. The fold, its section, the simple eigendirections and these derivatives vary smoothly in the other normalized parameters. Shrinking the neighborhood preserves the strict signs. Formula (2) is unchanged by rescaling $u$ by a positive constant.

## 2. Local passage estimates

Choose $K_1$ so large that $\rho=q+K_0/K_1<1$. The region
$$
 |v|\le K_1(u^2+\Delta) \tag{3}
$$
maps strictly inside the corresponding bound at the output, except at the zero fixed point, as long as $|u|,\Delta$ are small. Indeed within (3) we have
$$
 u_+-u=A u^2+B\Delta+O((u^2+\Delta)^{3/2}),
 \qquad
 (u_+^2+\Delta)/(u^2+\Delta)=1+O(\sqrt{u^2+\Delta})
$$
when the denominator is positive. The bound on $|v_+|$ is at most $\rho K_1(u^2+\Delta)$. Outside (3), $|v_+|\le\rho |v|$.

Use a closed square $|u|,|v|\le h$ with $h$ sufficiently small, and take $\Delta$ sufficiently small depending on $h$. While outside (3), $|u|^2<|v|/K_1$, and the absolute change of $u$ in one step is at most a constant times $|v|$ by (1). Therefore, starting sufficiently near the origin, all steps before and including first entry stay in the inner half of the square. This follows by summing the geometric series for $|v|$. For $\Delta>0$ entry occurs in $O(1+|\log \Delta|)$ steps uniformly, since otherwise $|v|>K_1\Delta$ contradicts geometric decay. Once inside, $u$ increases strictly and exits at $u\ge h$ in finite time. Up to and including exit $|v|\le K_1(u^2+\Delta)$, with the output still in the domain of the enlarged disk. There are no other exits. For $\Delta=0$, negative $u$ in (3) stays negative and increases to zero, whereas positive $u$ exits. A trajectory remaining outside (3) forever at zero parameter approaches the origin exponentially by $|u|^2<|v|/K_1$. If it hits the origin at any step the same exponential conclusion holds.

## 3. Departures enter the equilibrium neighborhood in bounded time

After restricting the starting disk and parameter interval further, there is a common finite bound on the time from any of the exits of §2 to $N$, including at $\Delta=0$. To prove it, suppose instead there were starting points tending to the origin, $\Delta\to0$ and exits with subsequent entrance times tending to infinity, allowing infinite times. The number of iterates before exit tends to infinity since the fold point is fixed and every finite iterate depends continuously on the data. The time before exit tends to infinity as well.

Take a subsequential limit $z$ of the exit points. This point lies off the fold orbit since $u\ge h$ at exit and the local disk meets the orbit only at the origin. Its entire past stays in the compact union closure of the local arcs. For each fixed past time interval this follows by continuous dependence, or by subsequential convergence of the solutions there and uniqueness. This compact set avoids the equilibrium. If the forward limit were the fold orbit, the full orbit closure of $z$ would be a compact invariant set avoiding the equilibrium. The [classification at the fold](NEARBY.md) would put $z$ on that orbit, a contradiction. The other possible limit is the equilibrium. A finite segment from $z$ therefore enters the open set $N$, as do all sufficiently close exits for sufficiently close exponents. This contradicts the choice of exit times.

For any compact set of positive starting states the time to **either** $N$ or the small starting disk of §2 is uniformly bounded near $\Delta=0$. At the fold each initial state tends to equilibrium or approaches the fold orbit, hence has a finite entrance into $N$ or a transverse future crossing inside the small disk. Both events persist on open neighborhoods of the start and parameter. A finite subcover proves the assertion. In particular we need only bound one long passage. An orbit can meet the disk again after exit, but its remaining time until $N$ is bounded.

## 4. The two modes of approach and their common boundary

Set $\Delta=0$. An orbit approaching the fold has arbitrarily late marks in the small disk. By §§2–3 it either approaches exponentially or reaches the negative side of (3). On the latter side put $w_n=-1/u_n$. Then $w_{n+1}-w_n=A+O(1/w_n)$, so $w_n/n\to A$. Summing the error gives $w_n=An+O(\log n)$ and
$$
 u_n=-1/(An)+O((\log n)/n^2),\qquad v_n=O(n^{-2}).
$$
On a small transverse disk the distance to the cycle is comparable to the distance to the mark, by transversality and the uniqueness of that intersection. The comparison extends to the bounded intervening arcs by smooth dependence of the time maps and their local inverses near the compact periodic orbit. The corresponding times increase between fixed positive bounds. This proves the asserted rates in continuous time.

Summing (1) for the return times gives the formula for $t_n$. Indeed the remainder sum has tail $O((\log n)/n)$, and the difference of the harmonic sum and $\log n$ is a constant up to $O(1/n)$. If the orbit had asymptotic phase, its times $t_n$ modulo $T_f$ would tend to a single value because the limit cycle has least period $T_f$ and the marks converge to one point on it. The term $D\log n+C_b$ tends to infinity with increments tending to zero. Its residues have subsequences approaching every value modulo $T_f$, by taking first indices past the successive translates of that value. The vanishing error does not change this. Exponential approach instead gives summable return-time corrections. The times modulo $T_f$ converge, and continuous dependence between returns gives asymptotic phase.

The negative side of (3) gives a nonempty open set of starts with slow approach. Every slow orbit eventually reaches its strict interior, so $B_c$ is open by transverse crossing. The equilibrium basin is open as well. To see both basins near every fast approach, take a sufficiently late fast mark and compare its future marks with those of small perturbations in the two directions of $u$, keeping $v$ fixed. The cone $|\delta v|\le|\delta u|$ is preserved between returns in the square, the sign of $\delta u$ is preserved, and $|\delta u_+|\ge r_0|\delta u|$ for some $\sqrt\rho<r_0<1$. Indeed the derivative at the fold is $\operatorname{diag}(1,\lambda)$. Apply the averaged derivative estimate of [the local order proof](NEARBY.md#3-order-on-the-invariant-part-of-the-section) with an arbitrarily small derivative tolerance, shrinking $h$ at the outset.

A fast starting mark sufficiently near zero never exits, by §3. Its coordinates decay at least as fast as $O(\rho^{n/2})$ by §2. Two distinct such marks in the cone would contradict the lower bound $r_0^n|\delta u_0|$. A smaller-$u$ perturbation cannot exit through $u\ge h$ since it stays below the fast orbit. It must therefore approach slowly. A larger-$u$ perturbation cannot approach slowly since its $u$ stays above the fast orbit, whereas slow approaches have $u_n\sim-1/(An)$. It must exit and tend to equilibrium. Pull back the two outcomes using the fixed-time map to the late crossing as in [the basin proof](BASINS.md#4-both-basins-meet-every-neighborhood-of-the-stable-set). This proves both boundary identities, also on the fold orbit itself.

## 5. Total time from a fixed initial state

For $\Delta>0$, consider the part of a passage from entry into (3) until exit at $u\ge h$. Let $u_i$ be the entry value and $u_j$ the exit value. Uniformly over possible entries into the inner half-square,
$$
 \sqrt\Delta\,(j-i)
 =
 \frac{1}{\sqrt{AB}}\left[
 \arctan\left(u_j\sqrt{\frac A{B\Delta}}\right)
 -\arctan\left(u_i\sqrt{\frac A{B\Delta}}\right)
 \right]+o(1). \tag{4}
$$
To see this, put $f_\Delta(x)=Ax^2+B\Delta$. On a single step the change in $f_\Delta$ relative to its initial value is $O(\sqrt{u^2+\Delta})$, by (1) and (3). The integral of $dx/f_\Delta(x)$ across that step is $1+O(\sqrt{u^2+\Delta})$. Shrink $h$ so this integral is at least $1/2$. Summing the integrals over the whole real line gives a uniform $O(1/\sqrt\Delta)$ bound on the step count. For any fixed $a>0$ there are only $O_a(1)$ steps starting outside $|u|<a$, by the strict lower increment there and bounded total displacement. Inside, the per-step error is $O(a+\sqrt\Delta)$. Multiply the sum by $\sqrt\Delta$, let $\Delta$ decrease to zero, then let $a$ decrease to zero. The antiderivative gives (4). The same split in the period estimate in (1) shows that the scaled elapsed time on this part is $T_f\sqrt\Delta\,(j-i)+o(1)$ uniformly.

Before entry the number of returns is at most logarithmic. The time before the first visit to the small starting disk or $N$ and the time from departure to $N$ are bounded uniformly on each compact set by §3. This proves the sharp upper bound using the arctangent range of length $\pi$ and $\sqrt{\gamma_f-\gamma}=\sqrt\Delta/80$.

For $b\in B_e$, finite entrance into $N$ at the fold persists, proving the zero limit. For $b\in B_c$ select a fixed late crossing in the strict negative interior of (3) at the fold. At small positive $\Delta$ its continuation has $u$ bounded away from zero on the negative side and still satisfies (3). No earlier entrance into $N$ is possible since $N$ is positively invariant and disjoint from the local arcs. In (4) the arctangent difference tends to $\pi$, giving $C$. This also proves the lower bound for a compact set meeting $B_c$.

Finally fix $b\in S$ and a sufficiently late crossing of its fold trajectory. The perturbed starting mark differs by $O_b(\Delta)$ by the implicit function theorem and finite-time smooth dependence. This remains true if the starting point in a smooth parameter-dependent chart varies by $O_b(\Delta)$, as for fixed original initial data. We justify the half constant by following the perturbed orbit for a logarithmic number of steps.

Choose $d>0$ with $\rho^{d/2}<e^{-1}$, where the exponential on the right denotes the usual real exponential. Choose the local square small enough that the return maps are Lipschitz there with a constant $1+\epsilon$ in maximum norm, where $d\log(1+\epsilon)<1/4$. This is possible by the diagonal derivative at the fold. The local choices can be made in this order since $q,K_0,K_1,\rho$ are fixed before the final size of the square. Take the selected fold mark so late that its subsequent sequence stays in the inner quarter. Up through
$$
 n_\Delta=\left\lceil d\log(1/\Delta)\right\rceil
$$
the discrepancy is at most $O_b(\Delta(1+\epsilon)^{n_\Delta})=O_b(\Delta^{3/4})$, by a geometric sum of the per-step parameter changes $O(\Delta)$. The bound keeps the perturbed marks inside the square by induction. The fold mark at the final index is $O_b(\rho^{n_\Delta/2})=O_b(\Delta)$. Thus at this index both perturbed coordinates are $O_b(\Delta^{3/4})$.

If (3) does not yet hold, the pre-entry estimate of §2 starting here gives another $O(1+|\log\Delta|)$ steps with total $u$ displacement $O_b(\Delta^{3/4})$. If it already holds, start the remaining count immediately. In either case the remaining passage begins inside (3) at $u=o(\sqrt\Delta)$. The arctangent difference in (4) tends to $\pi/2$. All earlier returns contribute vanishing scaled time and positive invariance of $N$ again excludes an earlier visit. This proves the half constant.

## Scope

The constants refer to the stated model units, exponent and time normalization. The coefficients $C$ and $C/2$ describe the divergence of the neighborhood entrance time from below. The separate coefficient $D$ describes the logarithmic drift of crossing times at equality. A finite-time oscillation below the threshold can therefore persist for many returns while the eventual limit is still the equilibrium. No claim about measured biological times, individual disease progression, or the full growth-fragmentation equation follows.
