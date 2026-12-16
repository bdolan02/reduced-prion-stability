# Stability of the reduced prion model

| [Paper I · Global attraction](Paper-I.pdf) | [Paper II · Identifying the outcome](Paper-II.pdf) |
|:---:|:---:|
| <a href="Paper-I.pdf"><img src="previews/Paper-I.png" width="370" alt="Open Paper I, Loss and Recovery of Global Attraction in a Reduced Prion Model (PDF, 28 pages)"></a> | <a href="Paper-II.pdf"><img src="previews/Paper-II.png" width="370" alt="Open Paper II, When Can We Identify the Outcome? Phase and Finite Observations in a Reduced Prion Model (PDF, 43 pages)"></a> |
| [28-page PDF](Paper-I.pdf) · [Abstract](#abstract) · [Supplement](https://github.com/bdolan02/reduced-prion-stability/tree/c3c308d67522b100a7acfa29acf9af5ebb3504d0) | [43-page PDF](Paper-II.pdf) · [Abstract](#abstract-1) · [Supplement](paper-ii/README.md) |

## [Loss and Recovery of Global Attraction in a Reduced Prion Model](Paper-I.pdf)

[Brandon R. Dolan](https://github.com/bdolan02) · Research draft · 15 December 2026 · **[Download Paper I (PDF, 28 pages)](https://github.com/bdolan02/reduced-prion-stability/raw/refs/heads/main/Paper-I.pdf)**

### Abstract

Can a locally stable equilibrium lose the ability to attract every positive solution and later regain it without ever becoming locally unstable? We answer this question for a one-parameter family in Gabriel’s autonomous reduction. Keeping the rates and incidence exponent $p=0$ of Taprooted’s periodic example fixed, we prove that global attraction fails on exactly one closed interval of the exponent $\gamma$, from approximately $0.000829$ to $0.002130$. At each endpoint there is one nonconstant periodic orbit. Strictly inside there are exactly two, an attracting cycle and a saddle cycle. Every positive trajectory approaches the equilibrium or one of the cycles present at its parameter. Between the folds, the stable surface of the saddle separates the two attracting basins.

The key step is to control complete trajectories that may leave a local return section. We combine energy maxima, rigorously enclosed orbit segments and a compactness argument that excludes additional recurrent motion. The proof uses the linked [computational supplement](https://github.com/bdolan02/reduced-prion-stability/tree/c3c308d67522b100a7acfa29acf9af5ebb3504d0).

## [When Can We Identify the Outcome? Phase and Finite Observations in a Reduced Prion Model](Paper-II.pdf)

[Brandon R. Dolan](https://github.com/bdolan02) · Research draft · 16 December 2026 · **[Download Paper II (PDF, 43 pages)](https://github.com/bdolan02/reduced-prion-stability/raw/refs/heads/main/Paper-II.pdf)**

**[Paper II computational supplement](paper-ii/README.md)** · [Proof map](paper-ii/GUIDE.md) · [Verification](paper-ii/VERIFICATION.md) · [Download code and data with dependencies (ZIP)](https://github.com/bdolan02/reduced-prion-stability/archive/013b4dfffd1594a58de5eaf13988afade8dbca2e.zip)

### Abstract

Can a noisy record reveal a trajectory’s destination while leaving its starting point uncertain? We study a fixed case of Gabriel’s autonomous reduction in which an equilibrium and a periodic orbit both attract solutions. The stable surface of a saddle cycle separates their basins. We observe one coordinate with bounded error and allow every positive initial state as a competing explanation. Off the surface, the waiting time grows logarithmically when the ratio of error allowance to distance from the surface is large. It stays bounded when that ratio is small. These estimates hold uniformly on compact sets of true starts as both scales shrink.

We perturb the monomer coordinate in opposite directions at every phase of the saddle cycle. At two special phases, a pair initially one part per million apart gives signals within 0.1% of one another forever. With absolute log errors at most $\log(1.01)/2$, either record determines the common destination by time 48,920 for every allowed pattern of errors. We treat continuous readings and regular samples every 64 model units. For positive gaps up to one part per million we enclose each finite decision time in an interval shorter than one saddle period. Over all phases there is no finite worst-case wait. The fraction of phases still waiting decays exponentially, and we bound the average wait to within half a period.

> **Publication note.** The “private draft” wording on page 32 predates publication. The file paths in §16.1 start in [the Paper II supplement](paper-ii/README.md).

## Research overview

When does every positive solution of the autonomous moment equations converge to the endemic equilibrium? This repository studies the [Left to Solve question](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability) based on [Gabriel (2015)](https://doi.org/10.3934/mbe.2015.12.789).

**Unrestricted global attraction is false.** [Taprooted's periodic-orbit proof](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) gives a nonconstant positive periodic solution with $p=0$, $R_0=2$, $a/b=513$ and $\gamma/b=65664/5$. We reproduced that proof locally in Lean against [the statement](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/386). The statement has since merged. See the proof PR for its review status. Earlier notes here describe the status at the time of writing. The results below study when global attraction holds and when it fails.

## All cycles and all forward limits on the example line

[147as001](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453#issuecomment-7670454282) reported numerical evidence for an attracting cycle coexisting with the stable equilibrium. The count below includes a second cycle and describes its role in separating the two basins.

Fix $\lambda=\mu=M_p=1$, $\delta=1/16384$, $\tau=1/8192$, $\omega=512$ and $p=0$. Vary $\gamma>0$. The equilibrium is always locally exponentially stable. It attracts **every** positive solution precisely outside one closed interval. The [endpoints](right-recovery/window.txt) are folds of periodic orbits, approximately
$$
       \gamma_-\approx0.000828765891437609,\qquad
       \gamma_+\approx0.002130445601290245 .
$$

| Range | Number of cycles | Possible limits of positive solutions |
|---|---:|---|
| $0<\gamma<\gamma_-$ or $\gamma>\gamma_+$ | 0 | Equilibrium |
| $\gamma=\gamma_-$ or $\gamma=\gamma_+$ | 1 | Equilibrium or the fold cycle |
| $\gamma_-<\gamma<\gamma_+$ | 2 | Equilibrium, an attracting cycle or a saddle cycle |

See [the complete count](interior-count/README.md) and [the global attraction theorem](last-gap/README.md). Convergence to a cycle is in distance, and cycles are counted up to time shift and repetitions. The classification persists with moving endpoints for sufficiently close normalized parameters. The neighborhood size is unspecified.

![Cycle count and least periods at the example rates](period-fibers/count.svg)

* The [witness calculation](witness-count/README.md) counts all cycles in a short interval about $\gamma=1/640$. The full proof uses [245 local pairs](interior-count/local/CHARTS.md), [two end charts](fold-seams/README.md) and [742 global domains](interior-count/CHECKS.md) to cover the remaining interior.
* Between folds the stable set of the saddle cycle is a smooth cylinder separating the two attracting basins. The [compact global attractor](interior-count/DYNAMICS.md) is a disk throughout the closed interval. The note describes its motion after a change of time and the recurrent states and invariant probabilities in the original time.
* The [least-period theorem](period-fibers/README.md) gives exactly two exponents for each strict intermediate least period, and one at either extreme. For example, $T=1700$ occurs at [two exponents](period-fibers/examples.txt), one on each branch. The period theorem also applies on the continued component for every fixed incidence exponent below the peak and along [fixed-power, affine and certain convex profiles](period-paths/README.md).
* [Sampling a solution](period-fibers/SAMPLING.md) gives explicit limits and error rates. Ordinary empirical measures can fail to converge only at a fold, for slow approach and a sampling interval commensurate with its period. The finite example at spacing 1700 uses a separate check to distinguish 157,868 exponents with rational spacing-to-period ratios of denominator at most 1000.

**Reading the earlier proofs.** We preserve each calculation with its original scope. The [right-fold note](right-recovery/README.md) left a possible second loss of attraction, which [the later threshold proof](last-gap/README.md) excludes. The latter left the middle cycle count open. The [interior proof](interior-count/README.md) settles it on the entire interval.

**The first failure of global attraction occurs exactly at the fold.** Vary $\gamma>0$ with $\lambda=\mu=M_p=1$, $\delta=1/16384$, $\tau=1/8192$, $\omega=512$ and $p=0$ as in Taprooted’s example. The [threshold proof](fold-threshold/THEOREM.md) gives
$$
 \gamma_\ast=\gamma_f,\qquad
 0.000828765891437608503154<\gamma_f<0.000828765891437608503155 .
$$
Every positive solution converges to the equilibrium below this value. At equality there is exactly one nonconstant positive periodic orbit, and every positive solution approaches it or the equilibrium. The equilibrium remains locally attracting. The [global argument](fold-threshold/README.md) uses a [closed interval through $13/16000$](upper-strip/EXTENSION.md) and a minimum over return points to rule out earlier obstructions.

* [Exactly two cycles](fold-threshold/TWO_CYCLES.md) occur for $\gamma_f<\gamma\le0.00082882080078125$. The saddle cycle’s stable set is the [common boundary](fold-threshold/BASINS.md) of the two attracting basins. This [separating surface](fold-threshold/GEOMETRY.md) is a smooth cylinder, including at the fold where the two modes of convergence to the cycle meet. Above that interval through $1/640$, the earlier result gives at least two cycles.
* [Nearby parameter lines](fold-threshold/NEARBY.md) have the same first-loss mechanism, with [positive derivatives](fold-threshold/SENSITIVITY.md) in all four normalized coordinates. The neighborhood has no explicit radius.
* A [time estimate](fold-threshold/PROFILE.md) distinguishes long transients below the fold from sustained periodic orbits. At fixed $\gamma=1/640$, [a second continuation](fold-threshold/incidence/README.md) proves coexistence of two cycles for every $0\le p<p_c$ and a fold at $p_c\approx0.00706475660828$.

These [computer-assisted proofs](fold-threshold/VERIFICATION.md) by bdolan02 used OpenAI Codex and separate AI reviews. They have no Lean certification or human peer review.

**Global attraction returns immediately above the upper fold.** On this same line with $p=0$, write $\gamma_-=\gamma_f$. The [two thresholds](right-recovery/WINDOW.md) bound the closed failure interval $[\gamma_-,\gamma_+]$, where
$$
 0.002130445601290245481065<\gamma_+<0.002130445601290245481067 .
$$
There is one positive cycle at $\gamma_+$. [Every positive solution converges to equilibrium](right-recovery/THEOREM.md) for $\gamma_+<\gamma\le0.0021375$. This proves recovery arbitrarily close to the exact fold. A [maximum principle](longer-recovery/README.md) then proves attraction through $1/400$. [Sharper estimates](last-gap/ESTIMATES.md) and [eight integer covers](last-gap/VALIDATION.md) extend this through $1/20$, excluding both periodic and nonperiodic obstructions. A [separate energy estimate](right-recovery/LARGE.md) with a [polynomial comparison](right-recovery/POLYNOMIAL.md) proves global attraction for every $\gamma\ge1/20$ on this line. At these rates the large-exponent result [extends to every $p\ge0$](right-recovery/INCIDENCE.md). More generally, [explicit conditions](right-recovery/REGION.md) give the same bound for $a/b\ge512$, $b\le2^{-23}$, $a+b\le514\cdot2^{-23}$ and $0\le\beta\le1/2$.

* [Exactly two cycles](right-recovery/PAIR.md) occur for $0.0021302734375\le\gamma<\gamma_+$. The saddle's stable set is the common boundary of the two attracting basins.
* [Near each endpoint](right-recovery/BOTH_ENDS.md) the compact global attractor is a disk on the side with two cycles and at the fold. It reduces to a single point on the side of global attraction. The [proof and metric estimate](right-recovery/DISK.md) concern states at a fixed parameter.
* Both thresholds [persist](right-recovery/ROBUSTNESS.md) under small changes of the normalized parameters. Small positive $p$ restores attraction at both old endpoints. The [settling-time profile](right-recovery/TRANSITION.md) quantifies the delay for paths crossing either threshold. The [distance to the attracting disk](right-recovery/RELAXATION.md) gives a related time-dependent law at both endpoints. The [proof guide](right-recovery/README.md) includes two time scales and an [integer reconstruction](right-recovery/fixed/README.md).
* A [sharp slope criterion](last-gap/PROFILES.md) explains which small profiles $p=P(\gamma)$ preserve one interval. If the criterion fails, even monotone real analytic profiles can give any prescribed positive number of intervals. Each trajectory uses a fixed parameter pair.
* With either the fixed-$p$ or fixed-$p/\gamma$ convention specified, the [two locations and calibrated periods](observables/README.md) locally determine all four normalized parameters. The choice of data matters if the convention is unknown. A [separate calculation](observables/GRAPH.md) checks the derivatives in different coordinates.

**The two folds belong to one disk of periodic solutions.** Keep the rates above and vary both $\gamma$ and $p$. The [fold curve and diagram](fold-connection/README.md) connect the first loss at $p=0$ to the incidence fold at $\gamma=1/640$. The curve peaks at $p\approx0.00706850636$ just before that second point, then reaches $p=0$ again at $\gamma\approx0.00213044560$.

* In this [isolated component](fold-connection/surface/README.md) every fixed $p$ from zero up to, but excluding, the peak gives a closed loop as $\gamma$ varies. Between its two folds the attracting cycle has a [longer least period](fold-connection/QUANTITATIVE.md) than the saddle. Both coexist with the locally attracting equilibrium, for example throughout $0.001\le\gamma\le0.002$ and $0\le p\le0.002$.
* The [period range and loop diagram](fold-connection/periods/README.md) show that this component has a unique shortest cycle and a unique longest one up to phase. Both have $p=0$, with least periods about $1484.08889$ and $1918.74383$ in original time units.
* On every loop at fixed $p$ the [two period extrema](period-fibers/README.md) are unique and nondegenerate. Each strict intermediate least period gives two points on that loop.
* [Fixing the power](fold-connection/POWER.md) $p/\gamma$ gives closed loops for every value from zero up to, but excluding, $4.75376736118\ldots$. The [geometry persists](fold-connection/ROBUSTNESS.md) under sufficiently small changes of the fixed rates.
* The orbit counts apply to this component. The [boundary criterion](fold-connection/BOUNDARY.md) gives a general sufficient condition for recovery at a simple fold. The [checks](fold-connection/VERIFICATION.md) support computer-assisted proofs by bdolan02 with OpenAI Codex and separate AI reviews. There is no new Lean certification or external peer review.

**Global attraction for every $0<\gamma\le0.0008$ on the fixed line.** Vary only $\gamma$ on the line through [Taprooted’s example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). The [lower-interval proof](lower-gap/EXTENSION.md) covers $[1/131328,53/525312]$, joining the [energy theorem](periodic-fold/ENERGY.md) to the [previous interval](ten-thousand/EXTENSION.md). A [single command](lower-gap/VERIFICATION.md) checks all five primary calculations. A [second calculation](lower-gap/rescaled/README.md) covers the new segment in a different time variable. The [sharp convergence rate](lower-gap/RATE.md) is asymptotic to $257\gamma$ at zero, and the [best multiplier](lower-gap/UNIFORMITY.md) depends on the initial set. A [perturbation argument](lower-gap/ROBUSTNESS.md) extends stability through $1/1250$ to a neighborhood that includes positive $p$. Its size is unknown. This [earlier work](lower-gap/README.md) placed the first failure in $(1/1250,\gamma_f]$. The [local passage theorem](first-loss/passage/PASSAGE.md) bounds returns near the fold. Two separate AI reviewers checked the new computer-assisted argument. It has no Lean certification or human peer review.

**Two periodic orbits meet at a fold.** Vary only $\gamma$ on the line through Taprooted's example. The [energy estimate](periodic-fold/ENERGY.md) proves convergence of every positive solution for $0<\gamma\le1/131328$. The [fold proof](periodic-fold/PROOF.md) and [validated continuation](periodic-fold/CONTINUATION.md) show that for every $\gamma_f<\gamma\le1/640$, an attracting periodic orbit and a saddle periodic orbit coexist with the stable equilibrium. These cycles join at $\gamma_f\approx0.0008287658914376085$. The [least failure of global attraction](witness-line/TRANSITION.md) satisfies $1/131328<\gamma_\ast\le\gamma_f$. The [threshold proof](fold-threshold/THEOREM.md) establishes equality. See the [branch diagram and numerical comparisons](periodic-fold/NUMERICS.md). These are AI-assisted written proofs with exact checks, without new Lean formalization.

**Earlier bounds on the same line.** Keep Taprooted's parameters fixed except for $\gamma$. The [stability theorem](witness-line/STABILITY.md) proves convergence of every positive solution for $0<\gamma\le1/262656$. The [transition theorem](witness-line/TRANSITION.md) proves that the first failure occurs strictly between $1/262656$ and $.001562492$. Throughout $[.001562492,.001562508]$, an attracting equilibrium coexists with an attracting periodic orbit of least period between $1839.5$ and $1840.2$. We use Taprooted's chart data and contraction approach, with new bounds uniform in $\gamma$. These are written proofs with exact arithmetic checks and no new Lean formalization.

**Stability through $\gamma=b/2$ at equal normalized rates.** The [equal-rate theorem](half-coupling/PROOF.md) doubles the previous upper bound on $\gamma/b$ for $a=b>0$, $p=0$ and $0\le\beta\le1/2$. Here $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. For every $0<\gamma\le b/2$ in this range, the positive equilibrium is Lyapunov stable and attracts every positive solution. The written proof includes all rates and has no Lean formalization. See the [exact checks and separate counterexample verification](half-coupling/VERIFICATION.md).

**Uniform rate bound.** For $R_0>1$, the [one-fourteenth theorem](uniform-rates/strip/FOURTEENTH.md) proves Lyapunov stability and convergence of every positive solution whenever $a=\delta/\mu\ge1/14$, including equality. It covers every $b=Q_\ast/V_\ast>0$, $p\ge0$, $\gamma>0$ and admissible saturation. A sharper estimate on the past and 138 matched profile pairs cover the new interval. See the [full replay](uniform-rates/strip/REPLAY.md). The five uniform bounds from $1/10$ through $1/14$ are computer-assisted written proofs without Lean verification.

**Full saturation range on a rate interval.** The [interval theorem](saturation-interval/PROOF.md) proves Lyapunov stability and convergence of every positive solution for $R_0>1$, $b>0$, $3/4\le a/b\le5/4$, $0\le\beta<1$, every $p\ge0$ and $0<\gamma\le b/4$. Here $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. At each fixed rate ratio this allows arbitrarily large finite $R_0$. The proof uses a weighted logarithmic shift for $a>b$ and $p<b$, a bound on past trajectories for larger exponents and the earlier computer-assisted theorem for $a\ge1/14$. See the [checks and dependencies](saturation-interval/VERIFICATION.md).

**Full saturation range at equal rates.** The [equal-rate theorem](full-saturation/PROOF.md) proves Lyapunov stability and convergence of every positive solution for $a=b>0$, $0\le\beta<1$, every $p\ge0$ and $0<\gamma\le b/4$. Here $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. Since $R_0=2/(1-\beta)$, this covers every finite $R_0\ge2$ compatible with those conditions. Centering the logarithm at a moving reference point controls the energy even as $\beta$ tends to one. The argument uses the earlier computer-assisted theorem for $a\ge1/14$. See the [checks and dependencies](full-saturation/VERIFICATION.md).

**Saturation through two thirds.** For $R_0>1$, the [two-thirds theorem](two-thirds/PROOF.md) proves Lyapunov stability and convergence of every positive solution for $b>0$, $3/4\le a/b\le5/4$, $0\le\beta\le2/3$, every $p\ge0$ and $0<\gamma\le b/4$. Here $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. The proof extends the saturation range at positive incidence exponents by sharpening a maximum estimate and adjusting the energy on each side of $z=1$. It uses the earlier computer-assisted theorem for $a\ge1/14$. See the [checks and dependencies](two-thirds/VERIFICATION.md).

**Unequal rates and all incidence exponents.** For $R_0>1$, the [rate interval theorem](rate-interval/PROOF.md) proves Lyapunov stability and convergence of every positive solution for $b>0$, $3/4\le a/b\le5/4$, $0\le\beta\le1/2$, every $p\ge0$ and $0<\gamma\le b/4$. Here $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. A sharper bound on the delayed variable extends the equal-rate argument to both endpoints. This written proof uses the earlier computer-assisted theorem for $a\ge1/14$. See the [checks and dependencies](rate-interval/VERIFICATION.md).

**Variable saturation at equal rates.** For $R_0>1$ the [variable-saturation theorem](variable-saturation/PROOF.md) gives Lyapunov stability and convergence of every positive solution for $a=b>0$, $0\le\beta\le1/2$, every $p\ge0$ and $0<\gamma\le b/4$. Here $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. With $a=b$, the saturation interval is equivalent to $2\le R_0\le4$. The proof gives a common small-rate estimate and uses the earlier computer-assisted theorem for larger rates. See the [checks and dependencies](variable-saturation/VERIFICATION.md).

**Every incidence exponent at equal rates and half saturation.** Under $R_0>1$ the [all-exponent theorem](all-exponents/PROOF.md) proves Lyapunov stability and convergence for every $p\ge0$ when $a=b>0$, $\beta=1/2$ and $0<\gamma\le b/4$. Here $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. These conditions imply $R_0=4$. A product derivative controls the interval $0<p<1/2$ even as $p$ and $b$ tend to zero together. The proof combines [new exact checks](all-exponents/VERIFICATION.md) with the two earlier theorems above and below, including the computer-assisted bound for $a\ge1/14$.

**Positive exponents at equal rates.** Under $R_0>1$, the [positive-exponent theorem](positive-exponent/PROOF.md) gives Lyapunov stability and convergence of every positive solution for $a=b>0$, $\beta=1/2$, $p\ge1/2$ and $0<\gamma\le b/4$. In particular it covers $p=1/2$ and $\gamma=b/4$ all the way down to arbitrarily small positive $b$. The proof keeps the sign of a difference inside the energy integral and bounds the remaining error on compact limit sets. This is a written proof with [exact checks](positive-exponent/VERIFICATION.md).

**Unequal rates with $p=0$.** Under $R_0>1$, the [unequal-rate theorem](unequal-rates/PROOF.md) proves Lyapunov stability and convergence for every $b>0$ with $3/4\le a/b\le5/4$, $0\le\beta\le2/3$ and $0<\gamma\le b/4$. Here $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. A choice of the logarithmic coefficient cancels the dependence of the energy derivative on $x$ in the small-rate argument. This is a written proof with [exact checks](unequal-rates/VERIFICATION.md).

**Equal rates with $p=0$.** For $R_0>1$, the [equal-rate theorem](equal-rates/PROOF.md) proves Lyapunov stability and convergence for every $a=b>0$ when $0\le\beta\le1/2$ and $0<\gamma\le b/4$. Here $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. In particular the endpoint $\beta=1/2$, $\gamma=b/4$ holds even as $b$ tends to zero. The proof gives explicit estimates through $b=3/20$ and includes the complementary rates. It is a written argument with [exact supporting checks](equal-rates/VERIFICATION.md).

**Simultaneous small rates.** For $R_0>1$ the [proportional bound](simultaneous/analysis/LINEAR.md) gives Lyapunov stability and convergence for $0<a\le b$ and $0<\gamma\le a/200$, for every $p\ge0$ and admissible saturation. This covers the whole line $a=b$, $\gamma=b/200$, even as $b$ tends to zero. The [extension through ratio two](simultaneous/analysis/TWO.md) covers $1\le a/b\le2$, $0<a\le10^{-10}$ and $0<\gamma\le b/200$. See the [other ranges and proof guide](simultaneous/README.md), including the stronger bound $\gamma\le a/16$ when $p=0$ and $a\le b$. These are written proofs with [supporting checks](simultaneous/CHECKS.md).

**Small exponents for every positive rate.** The [fourth-power](uniform-rates/POLYNOMIAL.md) and [cubic](uniform-rates/CUBIC.md) arguments give stability and convergence for $\gamma\le\max(10^{-7}b^4,10^{-9}b^3)$, without a positive lower bound on $a$. The constants are conservative. At a fixed positive exponent floor, [three uniform bounds](uniform-rates/UNIFORM_RATES.md) also cover small coupling and neighborhoods of both saturation endpoints for all $a>0$.

**How the bound improved.** The [one-eighth theorem](EIGHTH.md) covers $a\ge1/8$ for all exponents. [TENTH](TENTH.md) covers $a\ge1/10$ under $\gamma\ge1/10$. The [ratio-20 theorem](RATIO_TWENTY.md) covers $a\ge1/10$ under $b\ge a/20$. The [uniform one-tenth theorem](UNIFORM_TENTH.md) removes the ratio restriction. The [one-eleventh theorem](ELEVENTH.md) treats the next interval $1/11\le a<1/10$ at every coupling. The [one-twelfth theorem](TWELFTH.md) adds $1/12\le a<1/11$. The [one-thirteenth theorem](THIRTEENTH.md) adds $1/13\le a<1/12$. The [one-fourteenth theorem](uniform-rates/strip/FOURTEENTH.md) adds $1/14\le a<1/13$. The [two-sevenths theorem](SECANT.md) gives a shorter argument for $a\ge2/7$ without interval subdivision.

**A coupling bound for every positive rate.** The [divided-difference theorem](DIVIDED.md) proves stability and attraction for $b\ge0.216216595502\max(1-\gamma,0)$, uniformly in $a>0$, $p$ and saturation. It also gives a sharper comparison depending on $a$. The proof is analytical. A [rational calculation](divided.py) encloses the decimal constant.

**Necessary conditions for a counterexample.** Any counterexample must have $0<a<1/14$, $p+\gamma<1$, positive saturation and $b<0.216216595502(1-\gamma)$. Set $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. For every fixed $0<A<2/7$, the [compactness theorem](COMPACT.md) confines any counterexample with $a\ge A$ to a compact parameter box. It proves stability for all sufficiently small $\gamma$ and in intervals near both saturation endpoints, uniformly in coupling and $p$. The [explicit estimates](EFFECTIVE.md) give widths for all three intervals and positive upper and lower bounds on the normalized states in the remaining limit sets. They can be extremely conservative. The [small-coupling theorem](SMALL_UNIFORM.md) supplies an explicit, conservative lower cutoff on $b$ for that box, valid even when $\beta\to1$ and $\gamma\to0$ together. These are written proofs. By [the combined theorem](uniform-rates/SMALL_EXPONENT.md), any sequence of counterexamples with $\min(b,\gamma,\beta,1-\beta)\to0$ must have $a,b,\gamma$ all tending to zero.

**Lean results.** [ReducedModel.stability_envelope](PowerGlobal.lean) proves Lyapunov stability and convergence of every positive forward solution for $R_0>1$ under any of the alternatives below.

**An interval uniform in saturation and $p$.** Set $\sigma=\min(a,\gamma)$. The [two excursion estimates](POWER.md) give stability and attraction for

$$
 1<R_0,\qquad (1-\sigma)R_0\le1 .
$$

For example, $a=\gamma=1/5$ permits every $1<R_0\le5/4$, including the upper endpoint. The formal theorem also proves a stronger product criterion at fixed parameters. In the remaining range $a<1$, $p+\gamma<1$ set

$$
 K_1=\frac{(1-a)b}{a^2}+\frac{\beta(1-p)}\gamma,\qquad
 K_0=\frac{(1-a)b}{a^2}+\frac{\beta}{\sigma}.
$$

It suffices that $K_1 K_0\le1$. Lean verifies [two endpoint examples](POWER.md#formal-endpoint-examples) with $(K_1,K_0)=(9/10,10/9)$ and $(1,1)$. Both lie outside the previous formal alternatives.

**A test using the exponent $p$.** In the remaining case set $T=(1-a)b/a^2$, $B=\beta(1-p)$ and $K=K_1=T+B/\gamma$. The [stronger comparison](POWER.md#a-sharper-test-when-p-is-positive) suffices when

$$
 K(T+B/\sigma)\le1,\qquad K(1+\sigma T)\le1-\beta+\sigma.
$$

Lean verifies a whole segment with $a=1/10$, $b=1/450$, $\beta=91/500$, $1/10\le\gamma\le41/315$ and $p=1-(50/13)\gamma$. Both inequalities bind at the upper endpoint. Every point is outside the nine earlier formal alternatives.

**The earlier logarithmic test.** For every allowed saturation strength and every $p\ge0$, the [logarithmic comparison](LOG_FACE.md) proves the conclusion when

$$
 1<R_0\le 1+\min(a,\gamma).
$$

The stronger weighted test allows $(1-a)(R_0-1)\le a$ and $(1-p)(R_0-1)\le\gamma$. Both follow from a more general theorem that also covers equality in the final inequality below.

$$
 a<1,\qquad \gamma\le1,\qquad
 \frac{(1-a)b}{a^2}+\frac{\beta(1-p)}{\gamma}\le1-\beta.
$$

For instance, $(a,b,\beta,\gamma,p)=(1/10,1/900000,99/10000,1/100,0)$ attains equality and lies outside all seven alternatives of [the previous formal theorem](WideGlobal.lean).

**Two tests independent of both exponents.**

The [filter criterion](FILTERS.md) in the form of `stability_by_ratio` is

$$
 \beta\le b(2-1/a).
$$

Equality suffices. For example, $a=3/5$, $b=1$, $\beta=1/3$, $\gamma=1/100$ and $p=0$ satisfy this test and fall outside the earlier formal alternatives.

[ReducedModel.stability_square](SquareGlobal.lean) gives a complementary [quadratic comparison](SQUARE.md)

$$
 0<a\le3/7,\qquad
 \frac{(1-a)(b+a\beta)}{a^2}+\frac{a\beta}{b}\le1,\qquad
 p\ge0,\quad\gamma>0.
$$

This includes $b=a^2$ and $\beta\le a^2/(2-a)$ throughout the displayed rate range. For example, $a=\gamma=1/100$, $p=0$, $b=1/10000$ and $\beta=1/19900$ attain equality. The [formal proof](FORMAL.md) checks a realization in the original variables and shows why the earlier alternatives miss this example.

[ReducedModel.stability_quarter](QuarterGlobal.lean) proves Lyapunov stability and convergence of every positive forward solution for $R_0>1$ in the [fourth-root region](QUARTER.md)

$$
 a\ge\frac b{b+9/10},\qquad b\ge1/10,\qquad
 \beta=\frac{\omega M_p Q_\ast}{1+\omega M_p Q_\ast}\le1/2,\qquad
 \gamma\ge1/4,\qquad p\ge0.
$$

This includes $a=b=1/10$, $\beta=1/2$, $p=0$ and $\gamma=1/4$ simultaneously. Lean checks the [polynomial signs](PACKING.md), the energy argument and the return to the original variables. Existence of positive forward trajectories is assumed. The [written extension](CLIP.md) reaches every positive $\gamma$ with the same bounds on $a,b,\beta$.

The same theorem retains every earlier case. [ReducedModel.stability_box](BoxGlobal.lean) proves Lyapunov stability and convergence of every positive forward solution for $R_0>1$ whenever

$$
p+\gamma\ge1 \quad\text{or}\quad \omega M_p=0 \quad\text{or}\quad a\ge\min\left\{\frac1{1+\gamma},a_0\right\}.
$$

The theorem also covers an [additional region](BOX.md) by bounding the denominator after a finite time. In particular [ReducedModel.stability_family](BoxFamily.lean) permits **any** $0<u\le1/2$ provided

$$
 a\ge u,\qquad \gamma\ge 1-u,\qquad
 \beta=\frac{\omega M_p Q_\ast}{1+\omega M_p Q_\ast}\le\frac{2u^2}3.
$$

For example, $a\ge1/4$, $\gamma\ge3/4$ and $\beta\le1/24$ suffice for all $p\ge0$ and $b>0$. These bounds on $\gamma$ and $\beta$ matter when taking $u$ small.

The [first threshold](UNIFORM.md) is independent of coupling and saturation. The [second threshold](SIGNED.md) uses $b=Q_*/V_*$ and $\gamma$. Set

$$
a=\delta/\mu,\qquad t=\frac{\gamma b}{1+b},\qquad m=\max\{\gamma,\sqrt t\},
\qquad a_0=\frac{m^2+t^2}{(m+t)^2}.
$$

Here $1/2<a_0<1$. Both rate bounds include equality and cover **every $p\ge0$**. For $b=1/10$ and $\gamma=1/100$, the [checked example family](SlowExample.lean) includes every $a\ge67/71$ and every saturation strength with the specified equilibrium ratio.

For $a>1$, [two linear filters](FILTER.md) give a decreasing energy after finite forward time. [Equal rates](Stability.lean) have a separate proof. Below equality, a [variable weight](SIGNED.md) on the squared sum deviation reduces the derivative estimate to two endpoint tests. [ReducedModel.stability_signed](SlowGlobal.lean) accepts explicit witnesses for those tests and also includes the earlier [two-sided interval](BAND.md).

The [proof guide](FORMAL.md) explains the argument, the scope of the quantifiers and a checked comparison with the exact definitions of [PR 32](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/32). This is a partial result for the original autonomous equations. The cases outside this formal stability result are confined to $h=\omega M_p>0$, $p+\gamma<1$ and $a<\min\{1/(1+\gamma),a_0\}$ outside the [eventual region](BOX.md), [fourth-root region](QUARTER.md), [formal quadratic comparison](SquareGlobal.lean), [filter criterion](WideGlobal.lean), [logarithmic comparison](LOG_FACE.md), [product criterion](POWER.md) and [interpolated criterion](POWER.md#a-sharper-test-when-p-is-positive).

**Which bound helps?** At $\gamma=1/4$ and $b=1/10$, the [two-weight proof](UNIFORM.md) reaches $a=4/5$ while the quadratic estimate requires $a\ge61/72$. At $b=1$ the quadratic estimate gives the smaller threshold. Lean checks the union of both ranges.

**Further results with written proofs.** A [bound on upward excursions](BARRIER.md) covers every $p\ge0$ in the region

$$
 a,\gamma\ge1/10,\qquad 0<b\le1/1000,\qquad 0\le\beta\le1/2 .
$$

This includes $a=\gamma=1/10$, $b=1/1000$, $\beta=1/2$, $p=0$, where both product coefficients equal $509/100$. The [exact interval calculation](barrier.py) uses 2,016 parameter boxes. A [different area estimate](AREA.md) extends the interval at $a=1/100,\ \gamma=1/4$ from $1<R_0\le100/99$ to $1<R_0\le99/74$ for every split between coupling and saturation. These two results have no Lean verification.

**A specified positive exponent.** At $a=\gamma=1/10$, $\beta=1/2$ and $p=1/20$, the [capped weight](CAPPED.md) proves the conclusion for every $b\ge1/200$. The [integer checker](capped.py) verifies two inequalities on continuous boxes. This proof has no Lean verification.

**Every positive coupling at one pair of equal rates.** For $a=\gamma=1/10$, $\beta=1/2$ and $p=0$, the [combined proof](BRIDGE.md) establishes stability and attraction for **every $b>0$**. It also proves the existence of a single neighborhood of these four parameters that works for all $b>0$. Its size is unknown. This is a computer-assisted written proof for the autonomous model. It has no Lean verification.

The [submitted research note](NOTE.md) contains the earlier sufficient conditions, including $a\ge2/(2+\gamma^3)$. [Pointwise limitations](LIMITATIONS.md) explain why adjusting two particular families of energies cannot remove all restrictions. The remaining mathematical question concerns part of $a<1/14$, $h>0$ and $p+\gamma<1$.

| Argument | Range | Supporting files |
| --- | --- | --- |
| Matched profiles and a short backward comparison | $a\ge1/14$ at every coupling | [Proof](uniform-rates/strip/FOURTEENTH.md) · [calculations](uniform-rates/strip/REPLAY.md) |
| Frozen energy and a one-sided correction | $\gamma\le\max(10^{-7}b^4,10^{-9}b^3)$ for every $a>0$ | [Proofs and limits](uniform-rates/README.md) · [checks](uniform-rates/CHECKS.md) |
| Cubic correction and two weighted integrals | $a\ge1/13$ at every coupling | [Proof](THIRTEENTH.md) · [low side](THIRTEENTH_LOW.md) · [high side](THIRTEENTH_CHECKS.md) · [replay](thirteenth_replay/README.md) |
| Fraction of an exponential average in the recent past | $a\ge1/12$ for all coupling, saturation and exponents | [Proof](TWELFTH.md) · [low side](TWELFTH_LOW.md) · [checks](TWELFTH.md#4-finite-verification) · [replays](twelfth_replay/README.md) |
| Bounds on the denominator and the recent past | $a\ge1/11$ for all coupling, saturation and exponents | [Proof](ELEVENTH.md) · [low side](ELEVENTH_LOW.md) · [checks](ELEVENTH.md#4-finite-verification) · [replays](eleventh_replay/README.md) |
| Two bounds from the weight derivative and an unrestricted ratio | $a\ge1/10$ for all coupling, saturation and exponents | [Proof](UNIFORM_TENTH.md) · [primary](uniform_tenth.py) · [lower replay](uniform_tenth_lower_replay.py) · [upper replay](uniform_tenth_upper_replay.py) |
| Divided difference in the filter variable | $b\ge0.216216595502\max(1-\gamma,0)$ at all positive rates | [Proof](DIVIDED.md) · [constant](divided.py) |
| Derivative of the weight and a cubic log bound | $a\ge1/10$, $a/b\le20$ for every exponent and saturation | [Proof](RATIO_TWENTY.md) · [primary](ratio_twenty.py) · [replay](ratio_twenty_replay.py) |
| Piecewise weight and a bound on the past | $a\ge1/10$, $a/b\le10$ for every exponent and saturation | [Proof](TEN_RATIO.md) · [integers](ten_ratio.py) · [fractions](ten_ratio_replay.py) |
| Small coupling uniformly in all exponents and saturation | $a\ge A>0$, $b\le A/\Lambda(A)$ for $A\le2/7$ | [Proof](SMALL_UNIFORM.md) · [checks](small_uniform.py) |
| Frozen coordinates and the auxiliary saturation boundary | Uniform small $\gamma$ and both saturation endpoints for each positive rate floor | [Proof](COMPACT.md) · [bounds](EFFECTIVE.md) · [checks](compact.py) |
| Logarithmic comparisons uniform in the exponent | $a\ge1/8$ for all coupling, saturation and exponents | [Proof](EIGHTH.md) · [fractions](eighth.py) · [integers](eighth_integer.py) |
| Sharper bound on the past and a variable coefficient | $a,\gamma\ge1/10$ for all coupling, saturation and powers | [Proof](TENTH.md) · [fractions](tenth.py) · [integers](tenth_integer.py) |
| Extended saturation ranges | $a\ge1/10$ and either $\gamma\ge1/2$ or both $\gamma\ge1/10$ and $\beta\le7/10$ | [Proof](REGIONS.md) · [lower bound](curved_lower.py) · [upper bound](curved.py) |
| Variable weight with a controlled derivative | $a,\gamma\ge1/10$ and $\beta\le1/2$ for all coupling and powers | [Proof](CURVED.md) · [integer check](curved.py) · [rational check](curved_replay.py) |
| Integrated weight below $x=1$ | $a\ge2/7$ for all coupling, saturation and exponents | [Proof](SECANT.md) · [exact checks](secant.py) |
| Relative entropy with an integral correction | $p>1$, every $\gamma>0$ | [Lean](Above.lean) · [polynomial and numerical checks](check.py) |
| Strict Lyapunov function using a power inequality | $0\le p<1$, $\gamma\ge1-p$ | [Lean](Below.lean) |
| Weighted entropy | Additional sufficient conditions in [Section 4](NOTE.md) | [Rational checks](weighted.py) |
| Planar entropy and a linear filter | $p=1$ or zero saturation | [Section 5](NOTE.md#5-continuation-stability-and-the-planar-boundary-cases) |
| Energy weighted by the reciprocal denominator | Remaining exponents at $a\ge1$ | [Section 6](NOTE.md) · [Lean theorem](FilterGlobal.lean) · [rational checks](reciprocal.py) |
| Signed sum with a variable quadratic weight | $a_0\le a<1$ | [Guide](SIGNED.md) · [Lean theorem](SlowThreshold.lean) |
| Two weights for the signed filter | $a\ge1/(1+\gamma)$ | [Guide](UNIFORM.md) · [Lean](UniGlobal.lean) · [rational checks](uniform.py) |
| Four forward bounds and the two-weight energy | [Additional condition](BOX.md), including $a\ge u$, $\gamma\ge1-u$, $\beta\le2u^2/3$ for $0<u\le1/2$ | [Lean](BoxGlobal.lean) · [family](BoxFamily.lean) |
| Interpolation during descent | $K(T+B/\sigma)\le1$ and $K(1+\sigma T)\le1-\beta+\sigma$ | [Guide](POWER.md#a-sharper-test-when-p-is-positive) · [Lean](PowerGlobal.lean) |
| Separate upward and downward bounds | $K_1K_0\le1$ in the remaining exponent range | [Guide](POWER.md) · [Lean](PowerGlobal.lean) |
| Logarithmic comparison | $1<R_0\le1+\min(a,\gamma)$ and a stronger weighted criterion | [Guide](LOG_FACE.md) · [Lean](LogGlobal.lean) |
| Comparison with the two filters | $\beta\le b(2-1/a)$ | [Guide](FILTERS.md) · [Lean](WideGlobal.lean) |
| Quadratic comparison on forward trajectories | $0<a\le3/7$, $(1-a)(b+a\beta)/a^2+a\beta/b\le1$ | [Guide](SQUARE.md) · [Lean](SquareGlobal.lean) |
| Fourth-root energy | $b\ge1/10$, $a\ge b/(b+9/10)$, $\beta\le1/2$, $\gamma\ge1/4$ | [Guide](QUARTER.md) · [Lean](QuarterGlobal.lean) · [kernel check](PACKING.md) |
| Different weights on either side of the equilibrium | A rate interval below $a=1$ for each exponent | [Section 7](NOTE.md) · [rational checks](rescale.py) |

[Nondecreasing denominators](DENOMINATORS.md) extends the first argument to an abstract family with plateaus, including a constant denominator. It is a separate written result.

## Further written results

Write $b=Q_*/V_*$, $\alpha=(1+hQ_*)^{-1}$ and $\beta=1-\alpha$ as in Section 1.

- [Energy of the filter difference](DIFFERENCE.md) gives a computable small-coupling condition for every $0<a<1$, $0<\gamma\le1$, including a family with $a=\gamma\downarrow0$ and $\beta/a\to\infty$.
- [Excursion bound](BARRIER.md) makes that estimate uniform on a region with both $a$ and $\gamma$ at least $1/10$. The [checker](barrier.py) and [recorded output](barrier.txt) cover whole closed parameter boxes.
- [A variable area weight](AREA.md) gives two scalar conditions on $a,\gamma,R_0$ that are uniform in $p$. The [arithmetic checks](extension_checks.py) and [output](extension_checks.txt) test the rate formulas and examples in these three supplements.
- [Equal filter rates with a history bound](HISTORY.md) covers $a=\gamma=1/10$, $p=0$, $\beta=1/2$ and $1/100\le b\le1/10$. Its [checker](history.py) and [output](history.txt) cover 58,849 rectangles in 19 parameter bands. The proof uses the shared history of the two filters to bound the kinetic term.
- [Stability for every positive coupling](BRIDGE.md) adds $1/1000\le b\le1/100$ and $1/10\le b\le1/4$ at the same fixed parameters. The [checker](bridge.py) and [output](bridge.txt) give 428,402 rectangles in 73 bands. Combining all five ranges gives the result for every $b>0$.
- [A weighted kinetic energy](KINETIC.md) covers $a=\gamma=1/100$, $p=0$, $2\le R_0\le11/5$, $(R_0-1)/1200\le b<(R_0-1)/100$ and $\beta=1-(1+100b)/R_0$. At $R_0=11/5$ this includes $b=1/1000$ and $\beta=1/2$, where the quadratic test fails. The [integer checker](kinetic.py) covers [18,919 rectangles](kinetic.txt). A compactness argument gives an unspecified neighborhood of each parameter point. This is a computer-assisted written proof.
- [An estimate at the start of an excursion](SMALLER.md) gives stability and attraction for **every $a>0$, $p\ge0$ and $\gamma>0$** when $b\ge\max\{1/20,\beta\}$. In particular $b\ge1$ allows every saturation strength. The [underlying energy proof](LARGE.md) also covers every $b\ge\beta$ if $\gamma\ge1/10$, without the $1/20$ cutoff.
- [An area estimate at one third of the rate](THIRD.md) covers **$a\ge1/3$ and $b\ge\beta/4$** for every exponent. A convex invariant region gives lower bounds on both $x/D$ and $(y/z)^\gamma$. The [scalar checks](rate_checks.py) verify [arithmetic comparisons](rate_checks.txt) in this argument and the preceding one.
- [A half-rate bound for every exponent](HALF.md) proves stability and attraction for **$a\ge1/2$ and $b\ge\beta/100$**, including $a=1/2$, $b=9/1000$ and $\beta=9/10$. The proof measures how the flow changes areas and uses a different weight on either side of $y=z$. The [area argument](COMPOUND.md) also gives a separate criterion at other rates. [Exact checks](area_checks.py) verify arithmetic constants and test the identities at [1,950 rational inputs](area_checks.txt).
- [A tenth-root estimate](TWENTIETH.md) reaches $b\ge1/20$, $a\ge b/(b+9/20)$, $a+\gamma\le11b/2$, $\beta\le1/2$, $1/10\le\gamma\le1/8$ and every $p\ge0$. The [certificate](twentieth.py) includes $a=1/10$, $b=1/20$, $\beta=1/2$, $p=0$, $\gamma=1/10$.
- [Keeping the quadratic correction](SQUARE.md) gives a single small-coupling test for $0<a<1$ and all exponents. It suffices that $(1-a)(b+a\beta)/a^2+a\beta/b\le1$. This includes the whole family $b=a^2$, $\beta\le a^2/(2-a)$ and in particular $a=1/100$, $b=1/10000$, $\beta=1/19900$. The [Lean proof](SquareGlobal.lean) reaches $a=3/7$. The rest uses the written one-third theorem. The [exact check](square_checks.py) verifies [15 polynomial identities](square_checks.txt).
- [Unequal excursions above and below equilibrium](ASYMMETRIC.md) give a separate criterion for every $\gamma>0$ and $p\ge0$. It includes $0<a<1$, $0<b\le a^2/3$ and $0\le\beta\le b/(2a)$. Thus $a$ can be arbitrarily small if $b$ and $\beta$ shrink with it. A [second proof](FORWARD_BOUNDS.md) uses only comparisons on the positive forward solution.
- [A change of slope at small values](CLIP.md) removes the upper rate bound. It covers **all $\gamma>0$ and $p\ge0$** when $b\ge1/10$, $a\ge b/(b+9/10)$ and $\beta\le1/2$. The proof uses [184 polynomial subregions](clip.txt) for the two lowest ranges of $\gamma$.
- [The earlier rate region](REGION.md) covers **all $\gamma>0$ and $p\ge0$** for $b\ge1/10$, $b/(b+9/10)\le a\le3b/2$ and $\beta\le1/2$. For example, at $b=1/2$ this allows $5/14\le a\le3/4$. The written proof combines [rational excursion bounds](region.py) with the root energies below and the fourth-root proof above.
- [Root energies and a logarithmic bound](ROOTS.md) cover **all $\gamma>0$ and $p\ge0$** at $a=b=1/10$, $\beta\le1/2$. The proof controls small values of $y$ on complete trajectories and uses [integer polynomial tests](roots.py) on 197 rectangles. This is a written result.
- [A lower uniform threshold](GAIN.md) gives $a\ge\rho/(\rho+\gamma)$ for every $0<\gamma<1$, with $\rho=1-\gamma(1-\gamma)(1+\log(1/\gamma))/5$. For example, $a\ge73/93$ suffices at $\gamma=1/4$ for all coupling ratios and saturation strengths. Uniformity here concerns the sufficient condition, with no claim of a common speed of convergence.
- [A variable filter weight](ADAPTIVE_JOINT.md) gives five explicit parameter ranges for every $b>0$ and $p\ge0$. These include $a\ge3/5$ at $\gamma=1/3$ and $\beta\le1/2$, and $a\ge4/9$ at $\gamma=1/3$ and $\beta\le1/12$.
- [A limitation of pointwise tests](TRANSPORT_LIMIT.md) shows that a general family of nonnegative filter penalties independent of $b$ requires $a\ge(1-\gamma)/(1+\gamma)$ to work on every positive state for all $b$ and $\beta$ at $p=0$. A separate asymptotic estimate shows the best possible sufficient rate in this family is $1-\gamma+o(\gamma)$ as $\gamma$ tends to zero. This places no lower bound on rates at which the equilibrium itself is stable.
- [A mixed energy weighted by $z$](ZWEIGHT.md) covers every $p\ge0$ at $a=1/10$, $b\ge1/20$, $\alpha=1/2$ and $\gamma=1/100$. This uses a written proof and an outward-rounded interval calculation.
- [A conditional excursion bound with a mixed term](MIXED.md) independently covers $a=1/10$, $0.05\le b\le0.1$, $0.495\le\beta\le0.5$, $0.0095\le\gamma\le0.01$ and $0\le p\le0.02$. It uses rational Bernstein coefficients.
- [Conditional excursion estimates](EXCURSIONS.md) prove stability for every $p\ge0$ when $1/10\le a\le1$, $b\ge a$, $0<\beta\le1/2$ and $0<\gamma\le10a^2/(35a+6)$. In particular this covers the test case $a=b=0.1$, $\alpha=0.5$, $p=0$, $\gamma=0.01$.
- [A comparison using Hölder’s inequality](HOLDER.md) extends Section 4 under its exponent condition to $1-p-\gamma\le 2a+b$. It also gives an all-exponent result for $a,b\ge1/10$, $0<\beta\le1/2$ and $\gamma\ge(3-\sqrt5)/2$.
- [Two filters in a single energy](JOINT.md) cover all exponents at $1/10\le a\le1$, $b\ge1$, $0<\beta\le1/2$. This resolves the earlier test at $a=0.1$, $b=1$, $\alpha=0.5$, $p=0$, $\gamma=0.01$.
- [A logarithmic bound](LOGBOUND.md) covers every $p\ge0$ when $0<\gamma\le\min(a,1/8)$, $a\le1/\sqrt{10}$, $b\ge1/4$ and $0<\beta\le1/2$. With $a=1/10$ and the same saturation range, it also covers $b\ge1/5$ for $0<\gamma\le1/40$.
- [Slow-coordinate proof](SLOW.md) gives a positive threshold for $\gamma$ at each fixed $a,b,\alpha$, uniform in $0\le p\le1$.
- [Small-coupling proof](COUPLING.md) gives a positive threshold for $b$ at fixed $a,\alpha$ when $\gamma$ stays above a fixed positive lower bound. These two existence results do not assert a common threshold as $b$ and $\gamma$ tend to zero together.
- [Two obstructions](OBSTRUCTIONS.md) explain why two simpler inequalities fail. One uses a prescribed input, and the other tests a single state. Neither is a periodic solution of the autonomous system.
- [Global stability near the threshold](FILTERS.md) covers every fixed $a,p,\gamma$ in the remaining region when $R_0$ is sufficiently close to 1 from above. The complementary criterion (I) now also has a [forward proof in Lean](WideGlobal.lean).
- [Two further sufficient conditions](LIMITS.md) use bounds on the limit set. The note includes exact examples showing why dropping both restrictions from the original argument without changing the proof cannot work.

These supplements are separate from the main note submitted in [Left to Solve biology PR 245](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/245). They are written mathematical arguments. The pull request is a contribution for human review.

## Reproduce the calculations

Start with the [verification guide for the full classification](interior-count/CHECKS.md#5-reproduction). Run `python3 -I -B interior-count/verify_all.py` for the quick checks and `python3 -I -B interior-count/verify_all.py --stage all --jobs 2` for the full route, including the [earlier line checks](last-gap/README.md#6-reproduction). The computations take hours. The new results are computer-assisted written proofs with no new Lean certification or human peer review.

Use the [recovery verification guide](right-recovery/README.md) for the global classification at the upper fold, disk geometry and settling times. Run `python3 -I -B right-recovery/verify.py --scope all --jobs 2 --with-window` for the local and global calculations. Check the remaining estimates with `python3 -I -B right-recovery/relaxation.py --check`, `python3 -I -B right-recovery/large.py --check`, `python3 -I -B right-recovery/polynomial.py --check`, `python3 -I -B right-recovery/incidence.py --check`, `python3 -I -B right-recovery/region.py --check` and `python3 -I -B right-recovery/short_region.py --check`. The separate integer verifier is `python3 -I -B right-recovery/fixed/verify.py --jobs 2`.

Run `python3 -I -B fold-connection/verify.py --scope all --jobs 2` to check the [connection between the folds and the disk of periodic solutions](fold-connection/VERIFICATION.md), including the separate time-change calculation at ten points.

Run `python3 -I -B fold-threshold/verify_all.py --route all --jobs 2` to check both complete routes to the [exact threshold](fold-threshold/VERIFICATION.md) and the additional results. This works offline and can take hours. The shorter option `--route update` uses the earlier global exclusion through $1/1250$.

Run `python3 -I -B periodic-fold/verify.py` for the [fold, continuation and improved stability checks](periodic-fold/VERIFICATION.md). The C++20 programs require GMP. The orbit comparison reads the same pinned file as the earlier chart proof. An offline option is available.

Run `python3 -I -B witness-line/verify.py` for the [stability and coexistence checks](witness-line/VERIFICATION.md). The command reads one pinned file from Taprooted as coefficient data. An offline option is available.

Run `python3 -I -B half-coupling/verify.py` to reproduce the [algebra and coefficient checks through $\gamma=b/2$](half-coupling/VERIFICATION.md).

Run `python3 -I -B saturation-interval/verify.py` to reproduce the [algebra and coefficient checks for the interval theorem](saturation-interval/VERIFICATION.md).

Run `python3 -I -B full-saturation/verify.py` to reproduce the [full-saturation algebra and coefficient checks](full-saturation/VERIFICATION.md).

Run `python3 -I -B two-thirds/verify.py` to reproduce the [two-thirds algebra and coefficient checks](two-thirds/VERIFICATION.md).

Run `python3 -I -B rate-interval/verify.py` to reproduce the [rate-interval algebra and coefficient checks](rate-interval/VERIFICATION.md).

Run `python3 -I -B variable-saturation/verify.py` to reproduce the [variable-saturation algebra and coefficient checks](variable-saturation/VERIFICATION.md).

Run `python3 -I -B all-exponents/verify.py` to reproduce the [all-exponent algebra and coefficient checks](all-exponents/VERIFICATION.md).

Run `python3 -I -B positive-exponent/verify.py` to reproduce the [positive-exponent algebra and coefficient checks](positive-exponent/VERIFICATION.md).

Run `python3 -I -B unequal-rates/verify.py` to reproduce the [unequal-rate algebra and coefficient checks](unequal-rates/VERIFICATION.md).

Run `python3 -I -B equal-rates/verify.py` to reproduce the [equal-rate algebra and coefficient checks](equal-rates/VERIFICATION.md).

Run `python3 -I -B uniform-rates/check_short.py` for the ten supplementary checks and `python3 -I -B uniform-rates/strip/verify.py` for the [one-fourteenth replay](uniform-rates/strip/REPLAY.md). The latter compiles two C++ files and checks all four output tables.

Run `python3 -I -B verify_thirteenth.py` to reproduce [the one-thirteenth checks](thirteenth_replay/README.md) and compare eight saved outputs. This includes the primary and separately implemented checks for this bound. The preceding proofs have their own commands below.

The [one-twelfth checks](TWELFTH.md#4-finite-verification) and their [independent implementations](twelfth_replay/README.md) use Python 3 and Clang C++17. The [one-eleventh checks](ELEVENTH.md#4-finite-verification) and [replays](eleventh_replay/README.md) use the same tools. Each proof lists its commands and exact outputs. These calculations run separately from Lean.

The manifest pins Lean 4.33.1 and Mathlib commit `0df444a360eaa60ab8c11dca51a86af692955474`. In a Lean environment with Lake, run the following from this directory. The cache step downloads Mathlib build artifacts on a fresh machine.

```sh
lake exe cache get
lake build
lake env lean PowerGlobal.lean
lake env lean LogGlobal.lean
lake env lean WideGlobal.lean
lake env lean SquareGlobal.lean
lake env lean UniGlobal.lean
lake env lean SlowLimit.lean
lake env lean SlowExample.lean
lake env lean Above.lean
lake env lean Below.lean
lake env lean Joint.lean
lake env lean extras/SecantLog.lean
python3 -I -B secant.py
python3 -I -B capped.py
python3 -I -B eighth.py
python3 -I -B eighth_integer.py
python3 -I -B tenth.py
python3 -I -B tenth_integer.py
python3 -I -B ratio_twenty.py
python3 -I -B ratio_twenty_replay.py
python3 -I -B uniform_tenth.py
python3 -I -B uniform_tenth_lower_replay.py
python3 -I -B uniform_tenth_upper_replay.py
python3 -I -B curved_lower.py
python3 -I -B curved.py
python3 -I -B curved_replay.py
python3 -I -B small_uniform.py
python3 -I -B compact.py
python3 -I -B effective.py
python3 -I -B barrier.py
python3 -I -B extension_checks.py
python3 -I -B history.py
python3 -I -B bridge.py
python3 -I -B kinetic.py
python3 -I -B check.py
python3 -I -B weighted.py
python3 -I -B filters.py
python3 -I -B limits.py
python3 -I -B joint.py
python3 -I -B reciprocal.py
python3 -I -B rescale.py
python3 -I -B logbound.py
python3 -I -B excursions.py
python3 -I -B holder.py
python3 -I -B uniform.py
python3 -I -B gain.py
python3 -I -B adaptive_joint.py
python3 -I -B quarter.py
python3 -I -B roots.py
python3 -I -B region.py
python3 -I -B clip.py
python3 -I -B mixed.py
python3 -I -B zweight/scalar.py
python3 -I -B zweight/interval.py
```

The standalone [logarithmic comparison](extras/SecantLog.lean) verifies the final scalar implication in [SECANT, Section 5](SECANT.md#5-the-logarithmic-case). It is checked separately with the command above. It leaves the global argument in the written proof.

The build reports the axiom dependencies of the main declarations. The checked declarations use only `propext`, `Classical.choice` and `Quot.sound`.

- `Above.derivative` differentiates the energy along the normalized rates, including the integral term. `Above.loss_nonneg` proves that its negative derivative is nonnegative. The derivative can vanish away from the equilibrium. `Above.loss_eq_zero_iff` identifies this curve. `Above.zero_loss_orbit` proves that a positive solution staying on it throughout a neighborhood of a time must be at equilibrium then, assuming the auxiliary coordinate implication $r=z\implies y=z$. These last two lemmas extend the original submission's algebra.
- `ReducedModel.derivative` gives the derivative in Section 3. `ReducedModel.dissipation` and `ReducedModel.pairing_neg` establish strict decrease away from equilibrium. The Lean expression uses $y-z-(s+t)zB_t$ for $(s+t)z(B_{s+t}-B_t)$.
- In [Joint.lean](Joint.lean), the three Reciprocal lemmas check the pairing in Section 6, the weighted square inequality and the final adverse case. Five Joint lemmas check the joint-filter identity and coefficient, the mixed-quadrant square bound, the frozen-coordinate identity and the quadratic correction estimate. Two LogFilter lemmas prove the scalar square comparisons and the polynomial estimate for the logarithmic bound. These are algebraic results under explicit hypotheses. Section 7 is a written proof.
- [Stability.lean](Stability.lean) combines the original field, normalization, compactness, stability and convergence for $p+\gamma\ge1$, zero saturation or equal rates. [Band.lean](Band.lean) extends this to the interval above. The submitted [note](NOTE.md) describes an earlier stage of the verification. [FilterGlobal.lean](FilterGlobal.lean) adds all larger rate ratios. [SlowThreshold.lean](SlowThreshold.lean) supplies $a_0$. [UniGlobal.lean](UniGlobal.lean) combines it with $1/(1+\gamma)$.

The [fourth-root calculation](quarter.txt) records the coefficient counts for all six original and ten strengthened polynomial tests. The [constant checks](gain.txt) and [five endpoint checks](adaptive_joint.txt) reproduce the rational comparisons for the two written extensions. The [uniform threshold checks](uniform.txt) reproduce 3,888 rational cases and one positive derivative below the bound. The [mixed-term check](mixed.txt) and the [scalar](zweight/scalar.txt) and [interval](zweight/interval.txt) checks establish inequalities used in the two computer-assisted arguments. Their orbit and convergence arguments remain written.

The Python checks use only the standard library. Run with assertions enabled. [Expected output for Section 2](check.txt) includes an exact polynomial identity with 22 monomials per side and 1,856 numerical derivative comparisons. [Expected output for Section 4](weighted.txt) covers 52,500 rational cases. [Filter checks](filters.txt) include 144 exact linearizations. The [limit-set calculations](limits.txt) combine two rational counterexamples with numerical sign tests. [Joint filter tests](joint.txt) cover the region constants, 729 sampled bounds and 2,187 substitutions. [Section 6 tests](reciprocal.txt) check 112,732 exact rational cases. [Section 7 tests](rescale.txt) cover 192 scalar comparisons and two obstructions. [Logarithmic bound checks](logbound.txt) reproduce the floor and endpoint constants. [Excursion checks](excursions.txt) verify rational bounds for the exponential and the scaling constants. [Hölder checks](holder.txt) cover all seven parameter rows. Sampled checks help detect errors in the formulas. The exact coefficient certificates prove global inequalities by covering their full stated domains. The accompanying written arguments connect these inequalities to the dynamics.

## Scope and attribution

[bdolan02](https://github.com/bdolan02) · 12–15 December 2026 · AI-assisted mathematical research with OpenAI Codex (GPT-6). The note and proof guide record contributions from Gabriel, theopavlove, Sy-Zhang and Taprooted, the hypotheses of each argument, and their limitations. Independent external review is welcome.

The claims concern the limiting autonomous ODE only. No experimental or clinical inference is made. This repository is separate from the [official verification process](https://lefttosolve.com/biology/verify).
