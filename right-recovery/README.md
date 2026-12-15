# Global attraction returns at the second fold

[bdolan02](https://github.com/bdolan02) · Computer-assisted analysis of [Pierre Gabriel's autonomous limiting equations](https://doi.org/10.3934/mbe.2015.12.789) with OpenAI Codex (GPT-6)

Fix $\lambda=\mu=M_p=1$, $\delta=1/16384$, $\tau=1/8192$, $\omega=512$ and $p=0$ as in [Taprooted's counterexample](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). Vary only $\gamma>0$. A locally attracting equilibrium exists throughout. The question is when it attracts **every** positive initial state.

**The first interval of failure ends exactly at $\gamma_+\approx0.00213044560129024548$.** At this value a single periodic orbit remains. Immediately above it, through $171/80000=0.0021375$, every positive solution converges to equilibrium. This includes parameters arbitrarily close to the fold. The proof also excludes nonperiodic obstructions to convergence.

![The first interval of failure and the verified return of global attraction](recovery.svg)

## What the results cover

* [Recovery and the endpoint](THEOREM.md) prove the assertion at and after the upper fold. [An explicit count](PAIR.md) proves exactly two cycles on $10907/5120000\le\gamma<\gamma_+$. Every positive state approaches the equilibrium, the attracting cycle or the saddle cycle. The saddle's stable set separates the two attracting basins.
* [Persistence](ROBUSTNESS.md) allows small changes of normalized rates and small positive $p$. [The combined theorem](WINDOW.md) uses the [first loss](../fold-threshold/THEOREM.md) and [connection between folds](../fold-connection/README.md) to identify the **whole first connected component** of failure. In $0<\gamma\le.0021375$ this is exactly the closed interval $[\gamma_-,\gamma_+]$. Its endpoints move smoothly, and increasing $p$ slightly makes the interval shorter. The radius of persistence is unspecified.
* [The compact global attractor](DISK.md) is a disk of states at the upper fold and just inside the interval. [Both ends](BOTH_ENDS.md) give a similar disk with a square-root law for the Hausdorff distance in specified coordinates. At either fold the equilibrium is connected to the fold cycle by all the nonconstant, nonperiodic trajectories in this disk. On the adjacent side of global attraction only the equilibrium remains in it.
* [Convergence time](DELAY.md) diverges for some fixed initial states as $\gamma$ decreases to the upper fold from above. [The uniform formula](TRANSITION.md) gives the logarithmic correction and treats paths crossing either threshold, including positive changes in $p$ at either original endpoint.
* [Approach to the disk](RELAXATION.md) relates the timing and distance coefficients. At either fold their product divided by $\pi$ is the leading constant for the largest distance to the disk during a late return of a trajectory approaching the cycle algebraically.
* A [separate energy estimate](LARGE.md) gives global attraction for **every** $\gamma\ge1/20$ on the same fixed line. The only interval check in this result has an alternative [proof by six polynomials](POLYNOMIAL.md). A [further estimate](INCIDENCE.md) gives the same conclusion for **every $p\ge0$** at these rates and on the [explicit region](REGION.md) $a/b\ge512$, $b\le 2^{-23}$, $a+b\le514\cdot 2^{-23}$, $0\le\beta\le1/2$.

**Limits.** Any later loss of global attraction on the fixed line must be in $.0021375<\gamma<1/20$. Within the middle of the failure interval the continuation gives at least two periodic orbits. A global count of exactly two there remains open. The results concern a deterministic mathematical model and give no experimental or clinical inference.

The [shorter calculation for the rate region](SHORT_REGION.md) replaces the largest grid comparison with 23 polynomials of degree at most five. It uses the same energy and analytical bounds as the rectangle proof.

## Proof guide

1. [The maximum bound](TRAP.md) supplies a strict attracting neighborhood of the equilibrium and a necessary condition for every other compact invariant set. [The contact estimates](CONTACT.md) control how far such a set can extend.
2. [The finite exclusions](VALIDATION.md) force a crossing in a closed section window. Minimize a continuous piecewise affine function there. The calculation either gives a contradiction to minimality or identifies a predecessor in a much smaller region. [A separate integer verifier](fixed/README.md) checks the full calculation with untrusted step suggestions.
3. [The central return](CENTRAL.md) gives a strictly signed change except at the precise fold mark. At equality, iterating backwards from late near-minimum crossings excludes even nonperiodic connections avoiding the equilibrium. This is the key step beyond local bifurcation theory.
4. The two-cycle side uses [a corrected section function and a capture argument](PAIR.md). [A second graph](DISK.md) contains the early returns of all complete trajectories with relatively compact image. It supplies a global description of those trajectories.

## Reproduce

Use Python 3.9 or later, a C++20 compiler with signed 128-bit support and 64-bit long, GMP and GMPXX. No Python packages or network access are required. Use the repository root as working directory. Each check builds in temporary storage. One worker is the default. The full covers and integer reconstruction are substantially longer than the local calculations. Each worker of the integer reconstruction has a separate, usually waiting, proposal process.

~~~sh
shasum -a 256 -c right-recovery/SHA256SUMS
python3 -I -B right-recovery/verify.py --scope local --with-window
python3 -I -B right-recovery/relaxation.py --check
python3 -I -B right-recovery/large.py --check
python3 -I -B right-recovery/polynomial.py --check
python3 -I -B right-recovery/incidence.py --check
python3 -I -B right-recovery/region.py --check
python3 -I -B right-recovery/short_region.py --check
work=$(mktemp -d)
python3 -I -B right-recovery/verify.py --scope all --jobs 2 --with-window --save-trees "$work/trees"
python3 -I -B right-recovery/fixed/verify.py --jobs 2 --trees "$work/trees"
~~~

The first Python command is a shorter optional check. The next six compare the critical constants, check the large-exponent estimate in two ways and verify the estimates for all incidence exponents on the fixed line and the larger region. For a nonstandard GMP installation supply the installation prefix with the flag `--gmp-prefix` on the main driver. Specify the compiler through `CXX`. The [main driver](verify.py) checks the [eight earlier header digests](prior.sha256) before building. Default builds disable fast math and fused contraction. The binary64 sweeps require IEEE nearest rounding, gradual underflow and strict evaluation of the indicated operations. The [integer driver](fixed/verify.py) validates every decision on a dyadic lattice. It can generate the suggested trees itself if no directory is supplied. A different tree or transcript is a reproduction failure and should be investigated.

| Main scope | Calculation |
|---|---|
| `local` | Rational estimates, fold, return, graph derivatives, time, geometry and sensitivity |
| `primary` | Closed cover for maximum, contact and marked minimum |
| `alternate` | Same domains with a different clock, subdivisions and enclosure code |
| `pair` | Two extra marked covers using the shifted scalar |
| `all` | All four scopes |

Adding `--with-window` compares the [pinned earlier results](window.sha256), [directional time coefficients](timing.sha256) and both diagrams. With `local` or `all` it also rebuilds the lower-fold derivative and distance results. It checks the use of earlier certificates. To regenerate the earlier connection run `python3 -I -B fold-connection/verify.py --scope all --jobs 2`. The [first-loss verification guide](../fold-threshold/VERIFICATION.md) explains its earlier dependencies.

### Transcripts

| Check | Output |
|---|---|
| Global attraction for larger exponents | [energy comparison](large.txt), [polynomial coefficients](polynomial.txt), [all incidence exponents](incidence.txt), [explicit rate conditions](region.txt), [short polynomial comparison](short_region.txt) |
| Scalar and operator bounds | [trap](main.out), [extended trap](extended.out), [identities](algebra.out), [enclosures](bounds.txt), [capture](pair_bounds.txt) |
| Global covers | [primary](cover.txt), [other clock](rescaled/cover.txt), [extra marks](pair_marked.txt), [other extra marks](rescaled/pair_marked.txt), [integer check](fixed/cover.txt) |
| Returns | [fold and central chart](central.txt), [double-cycle chart](pair.txt), [lower chart](lower.txt) |
| Metric results | [upper](profile.txt), [lower](profile_lower.txt), [margins](disk_bounds.txt) |
| Time | [leading order](delay.txt), [cubic calculation](cubic_time.txt), [comparison](transition.txt), [critical distance](relaxation.txt) |
| Parameters | [derivatives](sensitivity.txt), [window](window.txt) |

## Credit and review

Gabriel introduced the model. Taprooted provided the earlier counterexample, rates and coordinate system. See also [147as001's numerical return work in the discussion](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). These threshold, global exclusion, attractor and timing results are contributions under [bdolan02](https://github.com/bdolan02), developed with OpenAI Codex (GPT-6) and separate AI reviews. Earlier repository calculations are identified where used. The arguments are computer-assisted written proofs. They have no Lean certification or external human peer review. No leaderboard credit or exclusive historical priority is claimed.
