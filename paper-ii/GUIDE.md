# From a question to its proof

[Paper II](../Paper-II.pdf) · [Supplement](README.md) · [Proof map](GUIDE.md) · [Verification](VERIFICATION.md)

## Start with the quantifiers

There is one true state. Each competitor has to explain every reading in the retained record using one trajectory. Its three starting coordinates can be any positive values. The outcome is one of three labels. A single wrong-label competitor proves that the observations do not yet decide the outcome. To give an upper time bound one must exclude **every** wrong-label competitor.

For the example at the mark take a fresh pair with full relative gap $`d=10^{-6}`$ in $`V`$ and an observation at time zero and every 64 units thereafter. Write $`b=\log(1.01)`$. Each allowed log error has magnitude at most $`b/2`$.

| First sample time | Question answered | Test |
|---:|---|---|
| 6,016 | Has the *other member of the pair* ceased to fit the exact record? | The absolute log gap first exceeds $`b/2`$. |
| 7,616 | Have the two specified starts ceased to admit a common noisy record? | The gap first exceeds $`b`$. It can fall again, as at 7,936. The earlier exclusion persists. |
| 9,216 | Does the centered record now force one destination? | All different labels have been excluded with allowance $`b/2`$. A wrong-label state still fits at 9,152. |
| 10,880 | Does every permitted record now force that destination? | All different labels have been excluded with allowance $`b`$. A wrong-label state still fits at 10,816. |

The two larger times each apply to either true sign. A reading at time $`64k`$ is reading number $`k+1`$. The two smaller times compare only the original pair. Equality with the allowed error is consistent with an observation. Figure 2 highlights the last three comparisons. See pages 4, 8 and 26 for the logic.

## Notation across the paper and earlier notes

| Paper II | Meaning |
|---|---|
| $`e,A,S`$ | Equilibrium, attracting cycle, saddle cycle. An orbit on the boundary has label $`S`$. |
| $`\Sigma`$ | Set of all positive starts with label $`S`$. The section curve is $`u=c(v)`$, also written $`H=h(y)`$. |
| $`\theta,f`$ | Where a **fresh** pair is created on $`S`$, in model units or as a fraction $`f=\theta/P`$. Elapsed time starts anew at each launch. |
| $`d,j`$ | Full gap relative to $`V_\theta`$, with $`j=+1`$ for the higher and $`j=-1`$ for the lower launch. Each individual change has relative size $`d/2`$. |
| $`T_1,T_2`$ | Centered time $`T_b^0`$ and guaranteed time $`T_b`$ in the notes. Here $`m=1,2`$ gives a comparison radius of $`mb/2`$. |
| $`D(X),D_0`$ | Physical distance to $`\Sigma`$ and horizontal distance to the graph on the projected section. $`D_0`$ in the timing rule uses the projection near $`P-\theta`$. At the reference phase the exact sample proof can also use the launch itself as a mark. |
| $`U,B`$ in §12 | Section offsets from the saddle mark. The supplement frequently writes $`V_c`$ for $`B`$. The original coordinate $`V`$ is different. |
| $`P,\Lambda,\nu`$ | Saddle period, growing and contracting multipliers. The transcripts sometimes use `mu` for $`\nu`$. The physical parameter $`\mu`$ equals one. |
| $`t,\sigma`$ | Model time and scaled time $`\sigma=t/128`$. Derivative and clock comparisons use this conversion. |

## Claim-by-claim evidence map

Paths below are relative to [this supplement](README.md) unless a link points to the earlier results. For core calculation `name` the transcript is `results/name.out`. The [core driver](verify.py) and [compilation rules](replay.py) identify the sources. Decision calculations are in [decision](decision). Its C++ sources generally share a stem with the corresponding `.out`, with the exception of `examples.cpp`, which produces a CSV table. The [study guide](VERIFICATION.md) lists exact inputs and dependencies.

### 1. Dynamics and side of the boundary, pages 3, 11–13 and 33–36

1. Start with [Paper I’s classification](../witness-count/README.md), [local return estimates](../witness-count/CHARTS.md) and [six covers](../witness-count/VALIDATION.md). These supply the exhaustive labels, compactness, orientation and global separator. The [Paper I driver](../witness-count/verify_all.py) is a separate check of the earlier numerical implications.
2. [Shooting for S](results/seed.out) and [for A](results/aseed.out) use `periodic-fold/verify.cpp` with the earlier starting boxes. [Tighter local bounds](results/charts.out) and the [time checks on all six domains](results/history.out) enter Lemma 7. Read the [half-orbit argument](review/max/REVIEW.md) with Appendix A. It excludes departures that later return to the saddle.
3. For Theorem 2, follow [the phase proof](PHASE_PROOF.md) through [the full 512 panels](results/phase.out), [curvature](results/bends.out) and [signed edges](results/edges.out). Certificate 9 uses the **first** pair of patches through `PASS both finite tangencies`. The later entries use wider patches. [Curvature and signed edges](review/max/BENDS.md).
4. Figure 3 uses the [interval table](tables/intervals.csv) at exponent six. The two response zeros are interior points of shared-outcome intervals. At an edge the corresponding signed launch has label $`S`$ and an infinite decision time.

### 2. Unknown initial states and shrinking errors, pages 4, 6, 14–19 and 37–38

[Inverse problem](INVERSE.md) gives the bounded-error interpretation and entry argument. [Precision](PRECISION.md) handles simultaneously small error and distance. It uses the [three output modes](results/modes.out), including a separate test for two distinct phases sampled half a turn apart.

For limiting records, combine the `complete turn w 252` bound in [spacing](results/spacing.out), the attracting-cycle velocity in `charts.out` and both period enclosures. Section 11.4 uses a short argument with 386 consecutive offsets. [Two rational checks](review/analysis/rotation_audit.py) verify that argument and a 1,024-offset alternative. No assumption on irrationality of the period ratio is needed. The sharp schedule restrictions in Appendix C concern uniform estimates as errors vanish.

### 3. A finite interval for each decision, pages 7, 20–25 and 39–41

Use [the universal decision proof](decision/UNIVERSAL.md), specifically its version using $`\Lambda^iD_0`$. The other version follows the true displacements one return at a time. The two can select different rows.

| Part of the argument | Evidence in the study |
|---|---|
| Distance to the nearer signed edge, initial displacement and growth | [displacement.out](decision/displacement.out), [growth.out](decision/growth.out), [flight.out](results/flight.out) and [window estimates](WINDOWS.md) |
| One competitor on the boundary through the lower time | [shadow.out](decision/shadow.out) and the six prefix checks in [margins.out](decision/margins.out) |
| Entry from an unbounded set of alternatives | [Twelve readings](decision/ENTRY.md) and [second derivation](review/analytic/uniform/PROOF.md) |
| Excluding other labels for every grid offset | [uniform.out](decision/uniform.out), `decision/fit.hpp`, `decision/match.hpp` and [rational margins](decision/margins.py) |

For specified inputs the exact interval has width at most 1,575 units. Its position on the time axis can be arbitrarily late. The table on page 8 rounds lower endpoints down and upper endpoints up. At the second response zero with `m = 2`, the exact offsets 1,215 and 2,790 come from row 2. The [tabulated enclosures](tables/decision_examples.csv) for both signs run from 47,344.142931 to 48,919.142932. Rounding out to whole units gives 47,344 and 48,920, a span of 1,576. A rounded phase, or a set of possible inputs spanning a row boundary, may require several such intervals.

### 4. Exact cases and the illustrations, pages 1–2, 8–9, 26 and 42

- Figures 1–2 use [record.out](decision/record.out). The [reader check](review/reader/read_check.py) uses rational log bounds to test every earlier sample, the two cutoffs, and the return below 1% at 7,936.
- See [the finite proof](decision/FINITE.md), [explicit competitors](decision/lower.out) and [exclusion at the next sample](decision/upper.out). Page 26 uses Lemma 14 with the observed value at 896 to give a short route into the starting box. The [arithmetic check](review/numerical/check_decisions.py) checks this substitution and the four printed witnesses.
- [Worked examples](decision/EXAMPLES.md) explain Figure 4A and the [2,080 rows](tables/decision_examples.csv). An [alternate calculation](review/max/examples/check.py) applies curvature directly at the two exact zeros. For the comparison over all future times, read [part 2 of the observation proof](OBSERVATIONS.md) with [quiet.out](results/quiet.out). The finite integration is followed by a contraction estimate.

### 5. Statistics over the full circle, pages 9 and 27–30

Follow [length](decision/LENGTH.md) and [the moving mean cutoff](decision/MEAN.md). The data flow is `fractions.cpp → fractions.out`, then `phase_length.py`, `durations.py` and `mean.py` with matching output stems. Figure 4B uses [late fractions](tables/late_fraction.csv). The fixed-gap averages are in [phase durations](tables/phase_duration.csv).

The paper uses 10,672 phase cells, 4,096 residue intervals and a moving cutoff of 32 turns. [An alternative argument](review/analytic/length/MEAN.md) handles singular cells by integration. The [alternate arithmetic check](review/numerical/check_phase.py) instead uses 18,784 cells, 2,048 residue intervals and a moving cutoff of 26 turns. They share the earlier flow enclosures. None derives a phase probability from the 128 evenly spaced examples.
