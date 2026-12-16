# Two histories can stay compatible after their destination is known

[Paper II](../../Paper-II.pdf) · [Supplement](../README.md) · [Proof map](../GUIDE.md) · [Verification](../VERIFICATION.md)

## The two zeros of the response

Set $`d=10^{-6}`$. At each of the two exact phases where the linear response to a change in $`V`$ vanishes, both copies converge to the attracting oscillation $`A`$. Their larger $`Q`$ divided by their smaller $`Q`$ stays below **1.001 for all time**, by the [separate all-time estimate](../OBSERVATIONS.md#2-finite-gaps-at-the-two-exceptional-phases). Thus a single record can fit both forever. Discriminating between the copies is unnecessary for naming their destination.

Take one copy at a time. The observer has $`\log(2Q)`$ with error at most $`b/2`$, $`b=\log(1.01)`$, and can fit **any positive initial state** to the data. Keep all earlier observations. Use continuous observations or a regular step of 64 with any offset. Each interval in the table applies separately to **both signs**. Times are measured from launch. The lower endpoint is a strict lower bound on the decision time, the upper one is sufficient.

| Exact start, phase shown rounded | Centered record, $`T_b^0`$ | Every admissible error pattern, $`T_b`$ |
|---|---:|---:|
| First zero, 41.1054363% | 44,855.409264 to 45,285.409265 | 46,442.654019 to 46,872.654020 |
| Second zero, 93.7599397% | 45,606.898176 to 46,036.898177 | 47,344.142931 to 48,919.142932 |

At the first zero the contributions of the two signs differ slightly. The two distances $`D_0`$ are each between $`9.6333\cdot10^{-10}`$ and $`9.6335\cdot10^{-10}`$. For the centered record the trigger first occurs at index 27 with $`1.71083<z<1.71087`$. For the uniform guarantee it first occurs at 28 with $`1.45759<z<1.45763`$. Both use row 4 of [the rule](UNIVERSAL.md#1-statement-and-use). Thus the lower endpoints come from $`28P-\theta_1+1065`$ and $`29P-\theta_1+1065`$. The upper endpoints replace 1,065 by 1,495. The second zero uses indices 28 and 29 with rows 4 and 2. The agreement of the intervals for the two signs does not assert identical decision times.

The observed signal at the exact zero can therefore settle the outcome of an unknown initial state even though it will never identify which of these two copies was observed. The [case at the mark](FINITE.md) instead gives exact sample numbers at which every alternative outcome disappears, with different destinations for the two copies.

## What is computed

The [table](../tables/decision_examples.csv) has 2,080 rows. It covers $`\theta=kP/128`$ for $`0\le k<128`$ and the two exact zeros, four gaps $`10^{-n}`$ with $`n=6,7,8,9`$, both signs, and $`m=1,2`$ for centered and uniform guarantees. Each row gives a rigorous application of the multiplier rule to an **exact** phase. An outward-rounded interval for that phase locates it. No assertion is made about every launch in the printed rounding interval. The proof of full phase coverage is [separate](UNIVERSAL.md). In particular all 128 evenly spaced phases miss both shared-outcome intervals.

[examples.cpp](examples.cpp) uses the [validated mark](../results/seed.out), the two [response roots and multiplier](../results/phase.out), and [graph curvature](../results/bends.out). It advances the unperturbed motion to the launch, changes $`H`$ by $`jV_a d/128`$ and continues for the remainder of one nominal period. For regular grid starts the full turn is divided into 384 equal steps. At the first zero the two portions use 160 and 240 steps, at the second 360 and 40. The integration uses order 27 with enclosing tubes in the pinned arithmetic. A two-sided bracket of radius .00030 in scaled time and the strictly decreasing $`x`$ coordinate justify interval Newton projection. The local mark is the one in the phase proof.

## Enclosing the graph without solving for every return

At the projected state write $`U=H-H_s`$, $`V_c=y-y_s-.403U`$. To compute $`D_0`$ we need $`U_c=c(v_s+V_c)-u_s`$ on the confined graph. It lies in $`[1.646,1.70]V_c`$. We also have

```math
 |U_c-p V_c|<7 V_c^2\quad(V_c\ne0),\qquad
 p=\frac{q}{1-.403 q},\quad q=h'(y_s).
```

Indeed, on the graph set $`N=U_c-pV_c`$. By the [Hessian calculation](UNIVERSAL.md#3-why-the-initial-distance-alone-suffices),

```math
 |N_{\rm next}-\Lambda N|\le
 (1.452\cdot1.70^2+2\cdot3.552\cdot1.70+4.501)V_c^2/2 .
```

The graph iterates stay in that calculation's rectangle. Their second coordinate differences from the saddle contract by .054 or better. Divide by successive powers of $`\Lambda`$ and sum over the forward orbit. The terminal term tends to zero, so the coefficient is at most

```math
 \frac{1.452\cdot1.70^2+2\cdot3.552\cdot1.70+4.501}
      {2(\Lambda-.054^2)}<7 .
```

For $`V_c=0`$ both coordinates vanish. Whenever the current interval for $`Y_c=V_c+.403U_c`$ lies inside $`[-10^{-5},10^{-5}]`$, Taylor's formula in the original graph coordinate further gives

```math
 U_c=pV_c+\frac{h''(\xi)Y_c^2}{2(1-.403q)}
```

with $`\xi`$ between $`y_s`$ and $`y_s+Y_c`$. Intersecting the intervals several times retains the same true point. Thus $`D_0=|U-U_c|`$. The sign before taking absolute value gives the eventual label. The computation checks every sign, and every trigger lies in one definite row. Only the final display is rounded to six decimals in time.

## Reproduction

From `paper-ii/` run

```sh
python3 -I -B decision/check_examples.py
python3 -I -B decision/check_examples.py --full --ubsan
python3 -I -B review/max/examples/check.py
```

The first command checks [input hashes](example-pins.sha256), all keys, edge and label comparisons, distances, indices, row selection and clock rounding with rational arithmetic. The second recomputes the flow enclosures in a clean stage with undefined-behavior checks. The last is a [separate calculation](../review/max/examples/check.py) using a different derivation of all 32 exact-root rows directly from the second-derivative enclosures. It uses the existing enclosures. The checks do not constitute independent human peer review or a formal proof.
