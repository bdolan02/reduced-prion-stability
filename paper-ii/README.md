# Paper II computational supplement

**[When Can We Identify the Outcome? Phase and Finite Observations in a Reduced Prion Model](../Paper-II.pdf)**

[Brandon R. Dolan](https://github.com/bdolan02) · 16 December 2026 · Computer-assisted mathematics

[Proof map by page](GUIDE.md) · [Verification instructions](VERIFICATION.md) · [Explore a phase](READER.md) · [All 61 output hashes](outputs.sha256)

How long can two signals look alike? A second question matters just as much. **Can we already tell where the observed trajectory is going?** Two starts can produce nearly identical signals forever and still leave only one possible destination. The distinction is visible in the [worked examples](decision/EXAMPLES.md).

The calculations use one fixed case of the [equations and parameters](HYPOTHESES.md), with $`p=0`$ and $`\gamma=1/640`$. Time is measured in model units. All observations are of $`Y=\log(2Q)`$. A competing trajectory can start at **any positive state** and must fit the entire record. The analysis concerns this deterministic mathematical model.

## Try one example

Keep the whole repository when you download it. The checks use [35 earlier inputs](VERIFICATION.md#what-the-checks-cover) outside this directory. From the repository root, run these commands with Python 3.9 or later. Both use only the standard library.

```sh
python3 -I -B paper-ii/estimate.py --phase root1 --gap 1e-6 --turns 20
python3 -I -B paper-ii/verify.py
```

The first command starts a fresh pair at the **first zero of the linear response**. The two values of $`V`$ differ by one part per million of the central value. Both trajectories approach the attracting cycle, and their $`Q`$ values stay within a factor of 1.001 for all future times. Each log reading may err by at most $`\log(1.01)/2`$.

| Question for either launch | Enclosure in model time |
|---|---:|
| When do exact readings rule out every other destination with that error allowance? | 44,855.409264 to 45,285.409265 |
| When is the destination guaranteed for **every** allowed record? | 46,442.654019 to 46,872.654020 |

These bounds apply to continuous readings or regular readings 64 units apart with any fixed offset. The last lines of the example report averages and the fraction of the phase circle still waiting after 20 turns. They refer to **all starting phases**. See [how to specify other phases](READER.md), including the exact edges at which the decision time is infinite.

The second command checks file integrity, arithmetic, enclosures and tables against the stored results. It does no new trajectory integrations. For a fresh run use [the manuscript or full replay](VERIFICATION.md#rebuild-the-calculations).

## Follow the argument

| Question | Derivation | Numerical evidence |
|---|---|---|
| Where does each launch go? | [Signed phase test](PHASE_PROOF.md) · [Local section](review/max/REVIEW.md) · [Curvature](review/max/BENDS.md) | [512 panels](results/phase.out) · [Signed edges](results/edges.out) |
| Can two signals stay close forever? | [Finite prefix and infinite tail](OBSERVATIONS.md) | [Eight all-time comparisons](results/quiet.out) |
| What changes when the error shrinks? | [Unknown initial states](INVERSE.md) · [Precision](PRECISION.md) · [Limiting signals](SPACING.md) | [Linear modes](results/modes.out) · [Rotation checks](review/analysis/rotation_audit.out) |
| Which sample first settles the outcome at the reference mark? | [Twelve readings](decision/ENTRY.md) · [Exact deciding samples](decision/FINITE.md) | [Alternatives](decision/lower.out) · [Exclusion](decision/upper.out) |
| How long must we wait at an arbitrary phase? | [Return clock](WINDOWS.md) · [All-phase rule](decision/UNIVERSAL.md) · [Examples](decision/EXAMPLES.md) | [2,080 worked cases](tables/decision_examples.csv) |
| How frequent are long waits? | [Phase length](decision/LENGTH.md) · [Means](decision/MEAN.md) · [Second derivation](review/analytic/length/MEAN.md) | [Late fractions](tables/late_fraction.csv) · [Average times](tables/phase_duration.csv) |

The [guide](GUIDE.md) connects these files to page numbers, figures and notation in the paper. The paths in §16.1 of the PDF start in this directory. The publication preserves the manuscript as approved, including its original draft wording.

## Scope and attribution

The equations are due to [Pierre Gabriel](https://doi.org/10.3934/mbe.2015.12.789). The example and coordinates come from [Taprooted](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). See also [147as001’s numerical observations](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453#issuecomment-7670454282). The dynamics and the orientation of the basins rely on [Paper I](../Paper-I.pdf), the [underlying classification](../witness-count/README.md) and its [dated corrections](../ERRATUM-2026-12-15.md).

Brandon R. Dolan directed this research. OpenAI Codex (GPT-6) assisted extensively with derivations, implementation, computation, internal review, figures and writing. Files under `review/` provide mathematical arguments and cross-checks from that process. They share some numerical inputs. Independent human mathematical review remains outstanding. The proof has no end-to-end Lean formalization.
