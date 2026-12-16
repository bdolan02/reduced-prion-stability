# A phase average to within half a turn, for every gap

[Paper II](../../Paper-II.pdf) · [Supplement](../README.md) · [Proof map](../GUIDE.md) · [Verification](../VERIFICATION.md)

## 1. The estimate

Take the [fixed experiment](../HYPOTHESES.md) and the observation test of [the timing theorem](UNIVERSAL.md#1-statement-and-use). Fix either sign and a continuous record or a regular step of 64 with any fixed offset. Keep the complete record of $`Y=\log(2Q)`$ with pointwise error at most $`\log(1.01)/2`$. The results also apply to any fixed schedule containing such a grid. Write $`T_1`$ for the time infimum on the centered record and $`T_2`$ for a guarantee against every permitted error sequence. Any positive starting state is a competitor.

For $`m=1,2`$ and **every** $`0<d\le10^{-6}`$ use

```math
  \xi=\log_\Lambda\!\frac{m}{1000d},\qquad
  \overline{T}_m=\int_0^1 T_m(fP)\,df.
```

The integral is with respect to normalized length in time phase. The two infinite values for the specified sign have measure zero. This is an average over launch phases, never an average over observation errors. The [tail theorem](LENGTH.md) proves finiteness. With $`P`$ and $`\Lambda`$ the exact saddle period and growing multiplier,

```math
 \boxed{\quad \left|\frac{\overline T_m}{P}-(\xi-5.90)\right|<.5 .\quad} \tag{1}
```

This rule needs no trajectory integration by the reader. It concerns the mean. A particular launch can take much longer. Rounding $`\Lambda`$ before taking arbitrarily large logarithms can defeat the uniform accuracy. For the four tabled gaps see [individual bounds](../tables/phase_duration.csv).

There are two routes to (1). The first uses a sequence of shrinking powers and a movable truncation. Its computed interval for $`\overline T_m/P-\xi`$ lies strictly between $`-6.363`$ and $`-5.417`$. The [separately developed proof](../review/analytic/length/MEAN.md) uses logarithmic integrals on the two panels containing zeros and a different subdivision on all other panels. Its interval lies strictly between $`-6.385`$ and $`-5.404`$. Both calculations use the same validated flow bounds and the same one-revolution theorem. Each suffices for (1).

## 2. Direct calculation for every gap

Put $`J=\lfloor\xi\rfloor\ge12`$, $`\alpha=\xi-J\in[0,1)`$, $`a=\Lambda^\alpha`$, $`\delta=D_0/d`$. For $`i=J+j`$ the row variable of the multiplier rule is

```math
 z=\delta\Lambda^j/a .
```

The index $`j`$ may be negative. We bound $`T_m/P-J`$ truncated above at $`K=32`$. List $`j=K-1,K-2,\ldots,-10`$, each with the four thresholds $`q=1.02,1.13,1.31,1.41`$ in increasing order. The cutoffs $`q/\Lambda^j`$ in this order are strictly increasing. None for $`j\le-10`$ is active since $`\delta<192`$ and $`192/\Lambda^{10}<1.02`$. There is no omission of an earlier nonnegative return. If no cutoff is active, the time after truncation is exactly $`K`$. This includes the two infinite cases.

The last cutoff with $`q/\Lambda^j\le\delta/a`$ gives $`j`$ and the row. The lower and upper time bounds are then

```math
 \min(K,j+1-f+L/P),\qquad \min(K,j+1-f+U/P) .
```

Both decrease in the weak sense down the list. Equality with a cutoff activates that row. Use the whole-cell bounds on $`\delta`$ from [the phase-length calculation](LENGTH.md#4-whole-circle-calculations). To obtain a lower time choose the upper $`\delta`$, the smaller cutoffs, the larger $`f,P`$ and the smaller $`a`$. For the upper time do the opposite. To make a cutoff smaller take the **larger** of the two endpoint values of $`\Lambda^j`$. For $`j<0`$ that uses the smaller multiplier. All orderings are tested after outward bounding.

[mean.py](mean.py) subdivides $`\alpha`$ into 4,096 equal intervals. Compute lower and upper bounds for $`\Lambda^{k/4096}`$ by twelve successive square roots of the multiplier followed by successive multiplication, with directed rounding on a grid of $`10^{-30}`$. Each operation on the integer grid is rounded down for a lower bound and up for an upper bound. At each phase cell the upper or lower time is nondecreasing with $`a`$. Start at $`a=1`$. For each active rank defined by cutoff $`c`$, the first grid value of $`a`$ **strictly greater** than $`\delta/c`$ deactivates that rank. The scan sums each change in the cell's rounded time multiplied by its integer weight. The preceding rank then applies, with all simultaneous changes included. This yields the two weighted averages at all grid endpoints. Time rounding uses $`10^{-10}`$ of a turn. For residue interval $`[k/G,(k+1)/G]`$, $`G=4096`$, take the lower mean at $`k/G`$ minus $`(k+1)/G`$ and the upper mean at $`(k+1)/G`$ minus $`k/G`$.

The omitted positive excess has mean at most

```math
 \sum_{n\ge J+K} M_n
 \le .0107\,\Lambda^{2-K}\frac{\Lambda}{\Lambda-1}<10^{-8}.
```

Indeed $`x_{J+K}=\Lambda^{1+\alpha-K}\le\Lambda^{2-K}<.2`$ in [the tail theorem](LENGTH.md#1-a-result-in-phase-length). This moving cutoff is the reason the error bound holds down to arbitrarily small $`d`$. Add this allowance only to the upper mean. The [arithmetic transcript](mean.out) bounds both extremes over the residue intervals.

## 3. What does a guarantee for every error pattern cost?

At **each** phase off the two edges for the specified sign, using the same observation schedule for the two tests,

```math
 P-1510 < T_2-T_1 < 2P+280 .
```

The interval lies within $`(77.24,3454.49)`$ in original time. On a regular grid of step 64 without extra readings this requires at least two and at most 53 additional sample intervals. At the [reference mark](FINITE.md) the exact difference is 26 such intervals for $`d=10^{-6}`$ and offset zero. The comparison is between a guarantee and a centered record. It does not say that every actual error sequence delays inference.

To verify the bound use the multiplier trigger with the same $`D_0`$ for both tests. As $`\Lambda<2<\Lambda^2`$, the second index exceeds the first by $`k=1`$ or $`2`$. Write $`z_2=z_1\Lambda^k/2`$. Both belong to $`[1.02,1.02\Lambda)`$. Intersect each of the four possible first rows with the scaled range of each possible second row, retaining endpoint overlaps.

| Change in index | Possible pairs of row numbers |
|---:|---|
| 1 | (2,1), (3,1), (3,2), (4,2), (4,3), (4,4) |
| 2 | (1,4), (2,4) |

For rows $`p,q`$ subtract the guaranteed intervals to obtain strict bounds $`kP+L_q-U_p`$ and $`kP+U_q-L_p`$. The minimum lower endpoint comes from (3,2) with $`k=1`$. The largest upper endpoint comes from (2,4) with $`k=2`$. The [first nine lines of the check](mean.out) enumerate the cases. For the grid the two finite horizons must be observation times because a full prefix is retained and the schedule is locally finite.

## 4. Reproduction and limits

Run `python3 -I -B decision/check_length.py` from `paper-ii/` to reproduce the rational calculations and compare their outputs. The [second mean proof](../review/analytic/length/MEAN.md) uses an independent integration argument. The [other calculation](../review/numerical/check_phase.py) uses a different partition of the phase circle. Its inputs include the same period, multiplier, global classification and detector enclosures. This is evidence within computer-assisted mathematics. It supplies neither a new experimental timescale nor an independent reconstruction of the underlying basin proof.
