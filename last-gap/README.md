# Exactly one interval of failure of global attraction

[bdolan02](https://github.com/bdolan02) · Computer-assisted mathematics with OpenAI Codex (GPT-6)

For the autonomous reduced equations of [Pierre Gabriel](https://doi.org/10.3934/mbe.2015.12.789), consider the parameter line through [Taprooted's periodic example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). The positive equilibrium remains locally exponentially stable throughout the line. **It loses global attraction at one fold of cycles and recovers it immediately after the second. There are no later failures.**

![Global attraction on the exponent line and the two certified branches](classification.svg)

## 1. The statement

Put
$$
 \lambda=\mu=M_p=1,\quad \delta=1/16384,\quad
 \tau=1/8192,\quad\omega=512,\quad p=0,\quad 0<\gamma<\infty.
$$
Thus $R_0=2$. In the open positive octant the equations on this line are
$$
 \begin{aligned}
 \dot V&=1-\delta V-\frac{\tau V W^{1/\gamma}Q}{1+512Q},\\
 \dot W&=\gamma W\left(\frac{\tau V}{1+512Q}-W\right),\\
 \dot Q&=(W-1)Q .
 \end{aligned}
$$
Let $e=(4202496/257,1,1/514)$. Let $\gamma_-$ and $\gamma_+$ be the exact lower and upper fold parameters in the [window theorem](../right-recovery/WINDOW.md), with the corresponding [enclosures](../right-recovery/window.txt)
$$
 \begin{aligned}
 0.000828765891437608503154&<\gamma_-<0.000828765891437608503155,\\
 0.002130445601290245481065&<\gamma_+<0.002130445601290245481067.
 \end{aligned}
$$
Only the exact thresholds define the interval. Throughout, invariant means invariant in both directions of time. Approaching a cycle means that distance to its image tends to zero.

**Theorem.** For every $\gamma>0$ on this line the following statements are equivalent.

1. The equilibrium $e$ is globally asymptotically stable relative to the positive octant.
2. There is no nonconstant positive periodic trajectory.
3. Either $0<\gamma<\gamma_-$ or $\gamma>\gamma_+$.

At each endpoint there is precisely one nonconstant positive periodic orbit, a nondegenerate fold cycle. It is the only nonempty compact invariant set disjoint from $e$ there. Every positive solution tends to $e$ or approaches that cycle. Throughout the open interval there are at least two cycles, one attracting and one of saddle type. The equilibrium still has an open basin.

Counting cycles up to phase and repetition, the number is exactly two for
$$
 \gamma_-<\gamma\le67897/81920000
 \quad\text{or}\quad
 10907/5120000\le\gamma<\gamma_+ .
$$
The exact number in the remaining middle is unresolved. The equivalence above decides global attraction there without needing that count.

**Persistence.** The same classification, with moving endpoints and the corresponding equilibrium, holds for every sufficiently close normalized parameter vector
$$
 \theta=(a,b,\beta,p)=
 \left(\frac{\delta}{\mu},\frac{Q_*}{V_*},
       \frac{\omega M_pQ_*}{1+\omega M_pQ_*},p\right)
 \quad\text{near}\quad
 \theta_0=(1/16384,1/8404992,256/513,0)
$$
in the admissible domain. Here $(V_*,1,Q_*)$ is the positive equilibrium and $R_0>1$. The endpoints are smooth restrictions at $p=0$. One common relative neighborhood works for **all** $\gamma>0$. No numerical size for this neighborhood is asserted.

## 2. Joining the four ranges

| Closed joins in the proof | Conclusion and reason |
|---|---|
| $0<\gamma\le171/80000$ | The [first loss](../fold-threshold/THEOREM.md), [connected disk](../fold-connection/surface/README.md) and [upper fold](../right-recovery/THEOREM.md) give the [window theorem](../right-recovery/WINDOW.md). |
| $171/80000\le\gamma\le1/400$ | The [maximum argument](../longer-recovery/README.md) excludes every obstructing compact invariant set, using [two complete rectangles](../longer-recovery/cover.txt). |
| $1/400\le\gamma\le1/20$ | The strengthened maximum argument in §3 below excludes such sets using [eight complete rectangles](cover.txt). |
| $\gamma\ge1/20$ | The [energy proof](../right-recovery/LARGE.md) suffices here. The [rate-region proof](../right-recovery/REGION.md) even allows every $p\ge0$. |

Every nonconstant periodic trajectory prevents global attraction. The disk and its boundary supply such trajectories throughout the entire closed failure interval. On the complement the joined proofs give global attraction and the [cubic criterion](../right-recovery/ROBUSTNESS.md#1-confinement) gives local exponential stability. This proves all three implications. In particular we did not infer convergence from a search for periodic orbits. The [lower count](../fold-threshold/TWO_CYCLES.md) and [upper count](../right-recovery/PAIR.md) give the additional conclusions.

## 3. The eight rectangles

Fix a parameter in $[1/400,1/20]$ on the reference line. Positive forward trajectories exist globally and have compact closure in the positive octant by [confinement](../right-recovery/ROBUSTNESS.md#1-confinement). A trajectory failing to converge would have a nonempty compact omega-limit set disjoint from $e$, because a single visit to a local attracting neighborhood suffices for convergence. The set is invariant in both time directions.

Let
$$
 x=\log(2W^{1/\gamma}Q),\qquad y=\log(2Q),\qquad
 h=128(\tau V-1)+(e^x-1)/128.
$$
On the hypothetical set take a maximum of
$$
 \mathcal E(x,h)=h^2/2+e^x-1-x-\frac{(1-e^x)^2}{2\cdot128^2}.
$$
There is no assumption of monotonicity of this function. At its maximum the first derivative vanishes and the second derivative is nonpositive. Moreover no point earlier or later on the complete trajectory can have a larger value. The first derivative determines $y$ from $x,h$ there by [the stationary identity](ESTIMATES.md). Its denominator is strictly positive at a possible maximum.

The [complete-orbit estimates](ESTIMATES.md), [sharpening for negative $X$](SHARPER.md), and [four trapping inequalities](TRAPS.md) confine every possible such maximum to $-110\le x\le0$ and $-28\le h\le128$. Split at $h=0$ and use four closed bands
$$
  [100,200],\ [200,400],\ [400,800],\ [800,2000]
  \qquad\text{in }q=40000\gamma.
$$
The [integer verification](VALIDATION.md) covers both signs in each band, including the faces. It rules out a maximum at every terminal box by a comparison at that point or validated propagation on the same complete trajectory. No phase or recurrence restriction on an invariant set enters this argument.

The [eight rows](cover.txt) together have 362,128 terminal boxes. The checker accepted 18,905,789 proposed moves without additional time subdivision. It uses fixed-point intervals with 72 fractional bits and verifies both children of every split. Floating-point proposals have to pass this separate verifier. The resulting contradiction excludes the compact set, proving global asymptotic stability throughout the closed range.

## 4. Uniformity in the other parameters

The window proof already treats the whole small-$\gamma$ range, including the approach to zero, for nearby admissible $\theta$. For $\gamma\ge1/20$, the rate inequalities in the [large-exponent proof](../right-recovery/REGION.md) are strict at the reference. In particular $a/b=513$, $b<2^{-23}$, $a+b=514b$ and $\beta<1/2$. These two parts persist on a common neighborhood.

It remains to prove uniformity on the **compact** interval $J=[171/80000,1/20]$. If it failed, take $\theta_j\to\theta_0$ and $\gamma_j\in J$ with failures. Pass to $\gamma_j\to\gamma_0\in J$. Use normalized coordinates
$$
        (V/V_*,W^{1/\gamma}Q/Q_*,Q/Q_*)
$$
in time $\mu t$ so the equilibrium is fixed. For large $j$ the parameters belong to a compact box with positive lower bounds on $a,b,\beta,\gamma$, with $1-\beta>1/3$ and $0\le p<1$. The [confinement argument](../right-recovery/ROBUSTNESS.md#1-confinement) uses exactly these bounds, without requiring that $J$ be short. For each failure take an entire trajectory in its obstructing compact set. All these trajectories lie in a common compact subset of the open octant. They all avoid a common ball about equilibrium by a local quadratic Lyapunov function for the limiting Jacobian and continuity. Bounded velocities and a diagonal subsequence give an entire solution of the limiting equation, by passing to the limit in its integral equation on each compact time interval. Staying outside the ball even in positive time contradicts the fixed-line result at $\gamma_0$.

Intersect the three neighborhoods. This proves persistence. There is also a route that avoids the full rate-region result for this conclusion. Use the [fixed-line energy](../right-recovery/LARGE.md) for the central rates, enlarge $J$ to $[171/80000,1]$ and apply the same compactness proof. For $\gamma\ge1$ the [earlier entropy argument](../NOTE.md) applies since $p+\gamma\ge1$.

**Fixed powers and affine profiles.** The same argument and the [simple crossing equations](../right-recovery/WINDOW.md#3-fixed-powers-near-zero) also apply for nonnegative sufficiently small $\kappa$ held fixed with $p=\kappa\gamma$. More generally they apply to $p=p_0+\kappa\gamma$ with both coefficients nonnegative and small. On $0<\gamma\le1/20$ both differences $\gamma-\gamma_\pm(a,b,\beta,p_0+\kappa\gamma)$ have strictly positive derivative after shrinking the neighborhoods. Above $1/20$ the theorem for all $p$ applies.

## 5. Consequences and verification

* The [sharp criterion for varying incidence](PROFILES.md) proves exactly when bounds on upward and downward slopes ensure just one interval for every small profile. It also gives monotone analytic profiles with any prescribed finite positive number of intervals when the criterion fails.
* The [local inverse theorem](../observables/README.md) determines which parameter combinations the two endpoints, periods and marked states identify. The [two-endpoint analysis](../right-recovery/BOTH_ENDS.md) describes the attractor near each transition.
* The [figure script](figure.py) combines the endpoint enclosures with samples on the connected disk. Straight joins in the figure are illustrative. The earlier papers give the scope of their own calculations. The joined argument above supersedes their descriptions of remaining gaps on this line.

## 6. Reproduction

From the repository root, use Python 3.9 or later with assertions, a C++20 compiler supporting 128-bit signed and unsigned integers and 64-bit long, and GMP including its C++ interface. Set CXX and GMP_PREFIX if needed. The searches use IEEE binary64 with round-to-nearest, gradual underflow, no contraction and no fast math. The [combined driver](verify_line.py) accepts the following commands.

~~~sh
python3 -I -B last-gap/verify_line.py
python3 -I -B last-gap/verify_line.py --stage all --jobs 2
~~~

The default stage checks the [inherited files](earlier.sha256), all five new directories, the ordering of the joins, the figure, scalar estimates and rank tests using the stored derivative enclosures. It performs no orbit integration. The second command can take hours. To run the same work separately use stages `quick`, `lower`, `connection`, `right`, `longer`, `high` and `observables`. The maximum job count is three and each worker can use an additional proposal process. Direct verification generates fresh subdivisions. If the 40 saved trees are present in `trees/` and `extra-trees/` as in the offline kit, adding `--saved` reuses those proposed subdivisions. This skips the alternative-clock search at the upper fold. In both cases the fixed-point checks reconstruct the complete domains and propagate new intervals at every required leaf. Earlier independent checks of the disk, the lower endpoint and the two sensitivity calculations remain in the route.

See the individual guides in §2 and the [eight-rectangle guide](VALIDATION.md) for details. The integrated calculation checks the proof's numerical premises. Its mathematical implications require the written arguments.

The original [registered question](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/40df138ebc9826807c54e5fa3d291dab0bddc7f5/Statements/prion-general-incidence-global-stability.lean) asks a disjunction. [Taprooted](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) already supplied a periodic counterexample in written mathematics. We credit the equation to Gabriel, the example and chart to Taprooted, and [earlier numerical work](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453#issuecomment-7670454282) to 147as001. The contribution here is the mathematical classification on these lines and its proofs and calculations. It gives no classification for arbitrary rates and incidence, experimental conclusion, new Lean proof or claim of independent human peer review.
