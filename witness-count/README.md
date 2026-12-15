# Exactly two cycles at and around the periodic example

[bdolan02](https://github.com/bdolan02) · Computer-assisted mathematics with OpenAI Codex (GPT-6)

[Taprooted](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) supplied the example refuting universal global attraction for [Gabriel's autonomous limiting equations](https://doi.org/10.3934/mbe.2015.12.789). [147as001](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453#issuecomment-7670454282) gave numerical evidence for the attracting periodic orbit and its coexistence with the attracting equilibrium. [Our earlier two point tests](../periodic-fold/PROOF.md) established both the attracting orbit and a saddle orbit. Here we prove these are **all** the cycles, classify every positive trajectory and determine the global shape of the two basins.

## The result

Fix the parameters of [the line theorem](../last-gap/README.md) and restrict the varying exponent by
$$
 \lambda=\mu=M_p=1,\qquad \delta=1/16384,\qquad
 \tau=1/8192,\qquad\omega=512,\qquad p=0,\qquad
 \left|\gamma-\frac1{640}\right|\le\frac1{20480000}.
$$
This includes the original periodic example. The state space is the open positive octant $\Omega$. Each solution uses a fixed parameter.

**Theorem.** For each such $\gamma$ there are exactly two nonconstant periodic orbits up to phase and repetition. One orbit $A$ is attracting, and the other $S$ is a hyperbolic saddle. Write $e=(4202496/257,1,1/514)$.

* Every solution in $\Omega$ approaches $e$, $A$ or $S$ in distance. The only nonempty compact invariant set disjoint from $e,A$ is $S$.
* The stable surface of $S$ is a properly embedded smooth cylinder. It is the common relative boundary of the two attracting basins. The two unstable branches of $S$ approach different attractors.
* The compact global attractor is an embedded closed topological disk with intrinsic boundary $A$. The saddle cycle separates the cap containing $e$ from the outer annulus. The disk varies locally Lipschitz continuously in Hausdorff distance.

All the qualitative conclusions persist in a common relative neighborhood of the specified normalized parameters, with the corresponding equilibrium and cycles. There is no numerical bound here on the perturbation radius or Lipschitz constant. This result concerns the states of a single equation. The [different disk obtained by continuing periodic solutions](../fold-connection/surface/README.md) contains orbits at different parameter values.

## 1. The two local returns

Write $\mathcal K$ for a nonempty two-sided compact invariant set. Let $B_e,B_A$ denote the open basins of $e,A$. Use the [confinement and local stability estimates](../right-recovery/ROBUSTNESS.md#1-confinement). Their proof applies on compact parameter boxes with the same inequalities and a positive lower bound on $\gamma$. It gives forward precompactness in $\Omega$, uniformly for compact sets of initial data, a common compact interior bound for compact invariant sets and hyperbolic stability of $e$.

In the [coordinates and scaled time of the two local calculations](CHARTS.md), a mark has $x=-1,H<0$. The closed rectangles $R_A$ and $R_S$ are boxes A and S in that note. We use three consequences of their first-return tests.

1. All points of $R_A$ belong to $B_A$ by the strict contraction and the uniform return-time bounds.
2. The unique fixed point $s$ in $R_S$ is interior. Its multipliers satisfy $0<\lambda_s<1<\lambda_u$. In fact the calculation places one multiplier strictly inside the unit interval in modulus and the other above one. Their product is positive, since the period flow derivative has positive determinant and induces the transverse return on the quotient by the flow direction, whose multiplier is one. The two cycles have disjoint least-period ranges.
3. Use $u=H+4.304472026$, $v=y+8.944704379-.403u$ in the saddle chart. Forward returns remaining in $R_S$ approach $s$ with a uniform geometric bound $4^{-n}$ on distance relative to the initial distance in the norm $\max(|u|,6|v|)$. Each return takes between $12.34$ and $12.46$ scaled time units. A first exit has $.04<|u|<.09$ and $|v|<.002$.

## 2. Comparing different marks on an entire trajectory

Use $m=1/128$ and the energy
$$
 \mathcal E=(H-m)^2/2+e^x-1-x-\tfrac12m^2(1-e^x)^2 .
$$
For each $\mathcal K$ let $C=\max_{\mathcal K}\mathcal E$. No monotonicity of $\mathcal E$ is assumed. In the saddle chart define
$$
 z=v+\frac{.095u^2}{1+.3u},\qquad w(u)=1/512+|u|/16 .
$$
Consider the closed strips
$$
 \begin{aligned}
 D_-&:\quad -2\le u\le-5/128,\qquad |z|\le\min(1/16,w(u)),\\
 D_+&:\quad 5/128\le u\le17/4,\qquad |z|\le\min(5/64,w(u)).
 \end{aligned}
$$
The denominators are at least $.4$ and $H<0$. A first exit from $R_S$ lands in one of these strips by
$$
 |z|<.002+.095(.09)^2/(1-.3(.09))<.0028<1/512+.04/16 .
$$

The [six interval covers](VALIDATION.md) prove the following statements. A transfer means reaching a point of the same orbit of the smooth extended chart at a finite signed time. Zero time and return to the same mark are allowed. Distinctness follows only when a comparison is strict. The first two implications do not require any bound on $C$.

1. A $D_-$ mark transfers to $R_A$ or to $D_-$ with strictly smaller $|u+13/8|$.
2. A $D_+$ mark transfers to a point with $\mathcal E>43/2$ or to $D_+$ with strictly larger $u$.
3. Suppose $\mathcal K$ is disjoint from $e,A$. At a maximum of $\mathcal E$ on $\mathcal K$ the surviving alternatives are a transfer to $R_A$, to $D_-$, or to either $R_S$ or $D_+$ **with $C\le43/2$ in both of these last two cases**.

First, $D_-\subset B_A$. Otherwise minimize $|u+13/8|$ on the nonempty compact set $D_-\setminus B_A$. Both alternatives in 1 force the chosen mark to belong to $B_A$. To see this even for a transfer in negative time, the chart field extends smoothly to all real $x,H,y$. Each validated finite tube bounds a compact segment, so the solution continues to its end in this extended field. By uniqueness the successive signed steps are on one maximal orbit. Both marks in 1 have positive physical coordinates. Starting at the earlier mark gives positive forward evolution, so membership in $B_A$ is the same at the two marks.

A set $\mathcal K$ disjoint from $e,A$ cannot meet either attracting basin. Thus 3 gives $C\le43/2$. **Only after this bound** do we apply 2 at a maximizer of $u$ on $D_+\cap\mathcal K$ if nonempty. Both its alternatives are impossible. Thus 3 leaves an $R_S$ mark on $\mathcal K$. Every such mark stays in $R_S$ at all forward returns because an exit would land in one of the excluded strips.

## 3. Why this excludes other limit sets

Take any $b\in\mathcal K$. Its alpha-limit is nonempty, compact, invariant and disjoint from $e,A$. The preceding argument applied to that set gives an $R_S$ mark there. Its returns converge to the saddle mark, so $s\in\alpha(b)$.

By transversality and $s\in\operatorname{int}R_S$ relative to the section, the actual orbit of $b$ has marks in $R_S$ at arbitrarily early times. Indeed, adjust a sequence of times tending to minus infinity at which the orbit approaches $s$ by quantities tending to zero, using a flow box. From each such mark take all subsequent first returns through the last one before or at time zero. All stay in $R_S$. Their number tends to infinity by the upper return-time bound. Uniform geometric convergence puts the last marks arbitrarily close to $s$. The remaining time to $b$ lies in $[0,12.46]$. Pass to a converging subsequence of these times and use continuity to obtain $b\in S$. Since $b$ was arbitrary and $S$ is a single orbit, $\mathcal K=S$.

Any omega-limit meeting $e$ or $A$ equals that attractor by local attraction. Otherwise the result just proved applies to the omega-limit. This argument also excludes a homoclinic excursion from $S$ returning after a long absence. A count of fixed points of one local map alone would leave that possibility open.

## 4. Geometry of the two basins and branches

Let $\Sigma=\Omega\setminus(B_e\cup B_A)=W^s(S)$. It is closed and agrees with the local smooth stable surface near $S$. For the latter statement, choose a small closed tube about $S$ missing both sinks. If points of $\Sigma$ arbitrarily near $S$ could subsequently leave it, their first boundary hits would take times tending to infinity. Passing to a limit gives a boundary point in $\Sigma$ with the entire past in the tube. Its future approaches $S$, so its full orbit closure is compact invariant disjoint from both sinks and larger than $S$. This is impossible. Points staying near the cycle lie on the local stable surface by the hyperbolic stable manifold theorem. Pull back by finite-time flow diffeomorphisms to get smooth embeddedness everywhere. Closedness gives properness.

For topology only, slow the field smoothly near infinity in logarithmic coordinates to obtain a complete flow as in [the earlier basin proof, §§1–2](../fold-threshold/GEOMETRY.md). This preserves oriented paths and all forward limits. Both multipliers are positive, so the stable and unstable line bundles over the cycle are trivial. By the inward tubular sublevel and collar construction there,
$$
 \Sigma\simeq S^1\times\mathbb R,\qquad B_e\simeq\mathbb R^3,
 \qquad B_A\simeq S^1\times\mathbb R^2
$$
by diffeomorphisms, with the cycles carried by the core circles. Indeed in $\Sigma$ the cycle is attracting, so one attaches one exterior flow collar to each boundary of a small attracting annulus in $\Sigma$. The same construction uses a small attracting ball at $e$ and a solid torus at $A$.

Take a two-sided open collar of $\Sigma$ in $\Omega$, possible since the cylinder is orientable. Each of the two connected collar sides lies in one basin. Each basin is nonempty, open and proper in a connected space and has nonempty relative boundary, necessarily in $\Sigma$. Thus both basins occur in the collar, one on each side, and their full relative boundaries coincide with $\Sigma$.

The two branches of the unstable surface start on opposite sides of the collar by transversality, so they approach different sinks. For the sign, the unstable eigendirection lies strictly in the horizontal cone of [the section proof](CHARTS.md#2-trapping-exit-and-convergence). For example the second eigenvector equation gives $|f/d|<.027/(1-.084)<1/6$. Each branch has sufficiently close marks in that cone. Until leaving $R_S$ the horizontal difference has fixed sign and increases geometrically in magnitude. Thus the negative difference leaves by $P<-.04$ and reaches $D_-$, so this branch goes to $A$. The positive branch goes to $e$.

## 5. The disk of states

Use the definition and compactness proof of [the disk proof at recovery, §1](../right-recovery/DISK.md#1-compactness-and-the-past-of-a-point). The set of points on entire orbits with compact closure inside $\Omega$ is a compact invariant global attractor for compact positive initial sets. Indeed the closures lie in a common interior compact set. Limits of translates on bounded times preserve this property. Failure of uniform attraction of a compact initial set would give a sequence of late translates with a limiting entire orbit in an interior compact set and present point a positive distance from this attractor. Applying attraction to the invariant attractor itself gives minimality among closed attracting sets.

Except on the sinks a precompact entire orbit has alpha-limit disjoint from them by Lyapunov stability. Arbitrarily early visits to arbitrarily small attracting neighborhoods would force the present point to belong to the sink. By §3 its alpha-limit is therefore $S$. The global attractor is exactly
$$
 \{e\}\cup W^u(S)\cup A .
$$

Take a small closed annulus in $W^u_{\rm loc}(S)$ about $S$ with strictly outward boundary, by the reverse-time Lyapunov construction in [the collar construction](../fold-threshold/GEOMETRY.md#2-attractors-and-collars). A noncentral trajectory inside must leave it in finite forward time. It cannot meet that annulus after exit, since every point of the annulus stays inside in reverse time. Each remaining branch is therefore parametrized without repetitions by an exit circle $L$ and elapsed time $t\ge0$. The $e$-side circle flows uniformly to $e$ by compactness of the circle in its basin. Collapsing the infinite end to a point gives a closed disk attached at that exit.

On the $A$ side the exit circle $L_A$ represents a generator of $H_1(B_A;\mathbb Z)$. To verify this, enlarge each basin by the entire open collar of $\Sigma$. Their intersection is that collar and each enlargement is homotopy equivalent to its original basin by pushing the collar into the corresponding side. The Mayer–Vietoris sequence for this open cover of the contractible octant gives an isomorphism
$$
 H_1(\Sigma;\mathbb Z)\longrightarrow H_1(B_e;\mathbb Z)\oplus H_1(B_A;\mathbb Z)
$$
by the two push-offs, up to sign. The first summand vanishes. A sufficiently small $L_A$ is homotopic within its collar side to a push-off of the core $S$, since the unstable annulus limits to $S$ through such circles. This proves the generator claim.

Use a smooth tubular phase in $\mathbb R/\mathbb Z$ around $A$, increasing along the flow. A smooth positive time change makes its speed one on a small positively invariant tube. The rest of the flow may remain complete. At one common time $T$ all exit points have entered the tube. Orient and parametrize the exit circle by $s\in\mathbb R/\mathbb Z$ so their phase at $T$ is $s+g(s)$ modulo one for a continuous real periodic $g$. Indeed the degree is $\pm1$ by the generator claim, homotopy of the loop along the flow, and the identification of the tube core with the generator of $B_A$.

For an integer $D>\max|g|$ continue to time $T+D-g(s)$ along each ray. This finite variable strip is a closed annulus, and the resulting phase is $s$. The remaining infinite strip with additional time $t\ge0$ is parametrized by
$$
                 (s+t\bmod 1,e^{-t}).
$$
Attach the circle of radius coordinate zero by sending the angular coordinate to the corresponding point on $A$. The extension is continuous by uniform attraction and exact phase, and is injective by the single exit and disjointness of the cyclic limit. The closed annulus is compact, so this is an embedding. Gluing the pieces gives an embedded closed topological disk with intrinsic boundary $A$. Its core cycle $S$ separates the inner cap from the outer annulus. This proof asserts no metric expansion or smooth structure at the attached ends.

## 6. Persistence

Use normalized $\theta=(a,b,\beta,p)$ from [the persistence theorem](../right-recovery/ROBUSTNESS.md). Restrict to admissible nearby values with $p\ge0$. At each reference parameter the sinks and saddle persist by hyperbolicity. Uniformly attracting neighborhoods of the sinks exist for nearby parameters, by small contracting marked rectangles with flow boxes and the equilibrium Lyapunov estimate. A fixed sufficiently small closed tube about $S$ has only the continued saddle as a full invariant set for nearby parameters. One may use the strict cone and return estimates on a fixed shrunken chart. Every orbit staying in the tube has bi-infinite transverse returns there, and bounded backward chains with the uniform forward contraction must be the fixed mark.

If the classification failed arbitrarily nearby, one could choose compact invariant sets disjoint from the two nearby sinks with points outside the isolating tube. The sets all miss common open sink neighborhoods and lie in a common interior compact set by [the uniform bounds](../right-recovery/ROBUSTNESS.md#1-confinement). Pass to limiting complete translates through the chosen exterior points. Their closure is compact invariant at the reference parameter, disjoint from both sinks and containing a point outside the open tube, contradicting §3. The remaining geometry follows as above. The branch labels persist by continuation of a local unstable point on each side and finite-time entrance into the appropriate sink neighborhood. A finite cover of the compact reference segment yields one relative normalized neighborhood working throughout it. In fact one obtains an unspecified small open enlargement in $\gamma$ too. No explicit perturbation radius or full between-fold classification follows.

## 7. Local Lipschitz dependence of the disks

In fixed normalized coordinates with Euclidean distance let $\mathscr D_\lambda$ be the disk at parameter $\lambda=(a,b,\beta,p,\gamma)$ in the robust neighborhood. Locally on that neighborhood,
$$
 d_H(\mathscr D_\lambda,\mathscr D_\mu)\le C\|\lambda-\mu\|.
$$
The same estimate holds in any smoothly parameter-dependent state chart defined on a common neighborhood of the disks. It concerns compact sets, with no assertion of closeness at equal original times. No numerical Lipschitz constant is claimed.

Fix a reference parameter. Work on a sufficiently small parameter ball, then restrict to admissible values. Use smooth dependence of hyperbolic continuations and the local unstable manifold with parameters. The compact central annulus in §5 can be parametrized smoothly on a fixed cylindrical domain. For example choose one smooth family of local unstable frames and the reverse Lyapunov sublevel at the reference parameter in those coordinates. Strict outward crossing persists, the only full local orbit is the core, and the two smoothly parametrized exit circles retain their destinations. The central annulus and all forward images of these circles up to any fixed time therefore have uniform Lipschitz comparisons at corresponding points after shrinking the ball. It remains to compare the tails.

Near $A_\lambda$ choose smooth tubular coordinates $(\theta,z)\in\mathbb R/\mathbb Z\times\mathbb R^2$ varying smoothly with parameter, with the central orbit $z=0$ and positive angular velocity. A smooth reference transverse frame extends by projection for nearby parameters. Multiply the vector field by a smooth positive factor making $\dot\theta=1$ on a smaller tube, with a cutoff outside. This leaves the sets under consideration unchanged. Denote the normal component of the time-$N$ map by $F(\lambda,\theta,z)$ for a positive integer $N$.

At the reference parameter and $z=0$, $D_zF$ is conjugate to the $N$th power of the one-turn transverse derivative at a fixed phase. The change of basis and its inverse are bounded uniformly by transporting over at most one turn. Both multipliers have modulus strictly less than one. Choose $N$ large enough that the derivative norm is below $1/3$ at every phase. By compactness, smooth finite-time dependence and shrinking the parameter neighborhood, some common convex normal ball has all segments of length $N$ defined inside the larger unit-speed chart and $\|D_zF\|\le\kappa<1$. This ball maps into itself at each $N$-turn time since $F(\lambda,\theta,0)=0$. Continuous-time invariance of the normal ball is unnecessary.

Choose a common entrance time $T$ at which the reference exit circle has its entire image strictly inside that ball, by uniform attraction. By finite-time continuity this also holds for all nearby parameters. At corresponding exit labels the phase discrepancy in circle distance and the normal discrepancy at $T$ are both $O(\delta)$ for $\delta=\|\lambda-\mu\|$. The phase discrepancy stays constant. Smoothness on the common domain gives
$$
 |z_{j+1}-\widetilde z_{j+1}|\le \kappa |z_j-\widetilde z_j|+C_1\delta
$$
at times $T+jN$, by comparing first at equal phase and parameter and then varying these two arguments. Thus the error is uniformly $O(\delta)$ for all $j$. Interpolation for times in $[0,N]$ and the smooth tubular coordinate maps preserve this bound in state coordinates. At $e$ the same argument uses a sufficiently long fixed-time map with contracting derivative on a small ball and no angular variable. Match the cycles and equilibrium themselves by smooth continuation. These comparisons cover both disks in both directions.

On a compact subset of the robust neighborhood one can take a common Lipschitz bound by a finite cover and its Lebesgue number. For larger parameter separations use the common compact state bound from [the uniform bounds](../right-recovery/ROBUSTNESS.md#1-confinement). This gives no control approaching a nonhyperbolic fold.

## 8. Reproduction and scope

From the repository root with Python 3.9 or newer and assertions, C++20 with 64-bit long and signed and unsigned 128-bit integers, GMP and its C++ interface, run

~~~sh
shasum -a 256 -c witness-count/SHA256SUMS
python3 -I -B witness-count/verify_all.py --jobs 1
~~~

Set CXX and GMP_PREFIX as needed. The [driver](verify_all.py) checks the [earlier arithmetic](earlier.sha256), the [adjusted bounds](bounds.py), the [two local charts](charts.py) and the [six global covers](verify.py). The [local guide](CHARTS.md) and [validation details](VALIDATION.md) explain the interval calculations. The searches assume IEEE binary64 arithmetic in round-to-nearest mode, gradual underflow, no fast math and no fused contraction. Floating-point subdivisions can be platform dependent. The integer verifier reconstructs the boxes and checks every trajectory inequality.

The [six rows](cover.txt) total 22,086 terminal boxes and 1,267,941 signed steps. Only the two maximum roots require disjointness from both attracting sets. For the comparison strips the same finite tube tests work on every complete trajectory. For arbitrary starting marks the finite tests also give existence up to each proposed step on the smooth extended chart, by the first-exit bounds and ordinary continuation on bounded regions.

The result closes the whole-space count on an explicit interval in the interior of the failure window. It does not itself determine the count on other interior intervals. This is a computer-assisted written mathematical proof. The interpretation of the finite checks depends on the arguments above. No external human peer review, Lean certification, public award or experimental conclusion is asserted.
