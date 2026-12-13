# Reproducible checks

The proofs are analytical for small rates. Their extensions to large rates cite prior results, including a [computer-assisted bound with separate instructions](https://github.com/bdolan02/reduced-prion-stability/blob/ab4bf3c7f1c0f1664cbab15b8bbef7f66694d20b/uniform-rates/strip/REPLAY.md). The programs here check specified algebraic identities, rational inequalities and numerical diagnostics. The quantified real-variable estimates and convergence arguments require reading the proofs. No Lean proof of the new results is supplied.

## Replay

From the directory containing this file, run the following with Python 3 and its standard library. The reference run used Python 3.9.6. Keep assertions enabled.

~~~sh
python3 -I -B verify.py
~~~

[The runner](verify.py) launches a separate interpreter for each of 14 checks. Every check has a saved text file of the same stem. A nonzero exit code or any byte difference stops the run. See the [expected transcript](replay.txt). Optionally verify the distribution with the following command in a checkout containing the manifest.

~~~sh
shasum -a 256 -c SHA256SUMS
~~~

For a single result run, for example, the following from this directory.

~~~sh
python3 -I -B review/two_exact.py
~~~

## What is checked

| Proof | Calculation |
|---|---|
| [ALL](analysis/ALL.md) | [Independent expansion](review/all_exact.py) of the derivative and kernel, with [112 and 38 monomials](review/all_exact.txt), plus rational coefficient comparisons. The unscaled energy derivative is multiplied by $D$ to clear denominators. |
| [LINEAR](analysis/LINEAR.md) | [Coefficient and obstruction checks](analysis/linear.py) and [independent calculation](review/proportional_exact.py) of the diagonal identity, signs and remaining coefficients. [Output](review/proportional_exact.txt) |
| [TWO](analysis/TWO.md) | [Taylor series bounds](analysis/two.py) and [independent check](review/two_exact.py) using rational powers and outward rounding. Its [output](review/two_exact.txt) includes 184 monomials for the derivative and 65 for the kernel with the correction coefficient left free. |
| [SHIFT](analysis/SHIFT.md) | [Shifted-energy expansion and alternative estimates](review/shift_exact.py). This script also supplies sparse polynomials to the other review scripts. |
| [SIGN](history/SIGN.md) and [LARGER_RATIO](history/LARGER_RATIO.md) | [Direct differentiation](history/identity.py) for a free coefficient and two specializations, with separate constant checks for [ratios up to one](history/sign.py) and [ratios at least one](history/ratio.py). |
| [QUADRATIC](averaging/QUADRATIC.md), [INTEGRATED](averaging/INTEGRATED.md) and [EXTENDED](averaging/EXTENDED.md) | [First derivative](averaging/quadratic.py), [integrated potential](averaging/integrated.py) and [extended coefficients](averaging/extended.py). The last two import the first script's arithmetic. |
| Five companion proofs in the previous two rows | [Independent identities and estimates](review/companions_exact.py) with [output](review/companions_exact.txt). |

A separately tasked AI reviewer checked the arguments, derived the identities and supplied the programs under the review directory. These checks supplement human review. A repeated run by the same program tests reproducibility only. All finite decimal constants used in the rational comparisons are converted from strings or exact ratios.

## Falsification tests

[The floating-point program](analysis/stress.py) uses seeds 140613 and 140614. For each of ALL and LINEAR it computes the potential from its definition by quadrature, takes a directional finite difference at 128 points, and compares it to the analytical derivative. The tolerance for scaled drift $d=-\mathcal E'/b$ is $10^{-5}\max(1,|d|)$. The two earlier obstruction states are evaluated at $n=600,1000,100000$.

Separately, 12,000 trial inputs per proof test the scalar inequality after removing the common square term. The program filters on $\lambda D\le2.1$ and accepts differences down to $-10^{-11}$ for roundoff. The [recorded output](analysis/stress.txt) reports 11,608 and 11,574 comparisons respectively. The formal choice $r=0$ can correspond to $x\le0$. These are tests of scalar inequalities, with no assumption that the sampled triples lie on orbits. No numerical trajectory is used as proof. Library and platform differences can affect floating-point transcripts.
