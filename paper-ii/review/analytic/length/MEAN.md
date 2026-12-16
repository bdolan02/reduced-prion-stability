# A uniform bound on the mean duration for all gaps

[Paper II](../../../../Paper-II.pdf) · [Supplement](../../../README.md) · [Proof map](../../../GUIDE.md) · [Verification](../../../VERIFICATION.md)

Assume [the multiplier rule](../../../decision/UNIVERSAL.md) and the [panel enclosures](../../../decision/fractions.out). For either sign, either error convention, any allowed **fixed** schedule and every $`0<d\le10^{-6}`$, put

```math
 \xi=\log_\Lambda\frac{m}{1000d},\qquad
 \bar t=\int_0^1 \frac{T(f)}{P}\,df.
```

Then

```math
 \boxed{\quad \xi-6.3841 < \bar t < \xi-5.4045 .\quad}
```

The width is $`.9796`$ periods. In particular the mean can be bounded without a cutoff in the number of turns. The estimates for specific gaps in [the timing table](../../../tables/phase_duration.csv) can be tighter.

## Normalization

Write $`\delta=D_0/d`$, $`\rho=\xi-\lfloor\xi\rfloor`$, $`a=\Lambda^\rho`$. Away from the two signed edges define $`q=i-\lfloor\xi\rfloor`$ for the trigger index $`i`$. It is the smallest integer with

```math
 z=\delta\Lambda^q/a\ \ge 1.02 .
```

Indeed $`\delta<192`$ and $`m/(1000d)\ge1000`$, so the unrestricted minimum in $`i`$ is positive. Write $`c_0,\ldots,c_3=(1.02,1.13,1.31,1.41)`$ for the row starts. With $`R(z)`$ either list $`L`$ or $`U`$ from the timing rule, the two enclosures for $`T/P-\xi`$ are

```math
  1-f + J_R(a,\delta)-\rho,\qquad
  J_R=q+R(z)/P .
```

The mean of $`1-f`$ on the full interval is exactly $`1/2`$.

## Regular panels

Take $`w=F/(jd)`$ for sign $`j`$ as in [the length proof](../../../decision/LENGTH.md). Write $`A,B`$ for the continuous piecewise affine primitives, zero at phase zero, of the panelwise lower and upper bounds for $`w'`$. Then $`w-A`$ is nondecreasing and $`w-B`$ nonincreasing. At each internal node intersect the two adjacent enclosures of $`w`$. The two ends of the unit interval have separate bounds.

On each quarter of a panel, bound $`w-A`$ from below by the largest node lower bound on $`w-A`$ to its left, and from above by the smallest node upper bound to its right. Reverse the directions for $`w-B`$. Add the corresponding range of $`A`$ or $`B`$ on the quarter. The two enclosed roots, where $`w=0`$, supply two additional comparisons by the same inequalities. Intersect all these bounds with the original panel value interval. On the 510 panels other than 210 and 480 these intervals omit zero. Enclose $`\delta`$ by dividing $`|w|`$ by $`[.590,.602]`$ and clipping at 192. The 2,040 resulting bounds in [bounds.py](bounds.py) all lie within $`(.410,189)`$.

For fixed $`\delta`$, $`J_R`$ increases by jumps as $`a`$ increases. For every integer $`k`$ the four jumps occur just **after** the respective thresholds $`\delta\Lambda^k/c_h`$. Their sizes are

```math
  (R_{h-1}-R_h)/P\quad(h=3,2,1),\qquad
  1+(R_3-R_0)/P\quad(h=0).
```

Here $`R_h`$ denotes the entry for row $`h`$. The last jump changes the index from $`k`$ to $`k+1`$. All four sizes are positive and their sum is one. Equality at the threshold keeps the old value, since $`z=c_h`$ belongs to row $`h`$.

The program sums jumps starting at $`-10+R_3/P`$ and taking $`k=-10,\ldots,3`$. Indeed $`192\Lambda^{-11}<1.02`$, and $`\delta\Lambda^4>1.41(1+721/1024)`$ on regular panels. The range $`1\le a<\Lambda`$ lies in the 721 consecutive cells with endpoints $`a_h=1+h/1024`$. Lower bounds use $`R=L`$, the upper endpoint for $`P`$, and the upper endpoint for every threshold, including the sign-dependent power of $`\Lambda`$. Upper bounds use $`U`$ and opposite choices. First replacing $`P`$ in $`J_R`$ is valid since $`R>0`$. All jumps still have positive sizes after replacement. On a grid cell the lower sum uses its left endpoint and the upper sum its right. For each threshold $`v`$ the first grid index strictly past it is $`\max(0,1+\lfloor1024(v-1)\rfloor)`$. For the separate term $`-\rho=-\log(a)/\log\Lambda`$ use the opposite ends of the same cell.

## Two singular panels

Write $`h=1/512`$ and $`e`$ for the actual signed root in the panel. With $`\ell\le |w'|\le u`$, a constant derivative sign gives

```math
  \frac{\ell |f-e|}{.602}\le\delta\le\frac{u h}{.590}.
```

Use $`q-\rho=\log_\Lambda(z/\delta)`$, $`1.02\le z<1.02\Lambda`$. The panel average of $`-\log |f-e|`$ is at most $`1+\log(2/h)`$ by integrating on both sides of $`e`$ and maximizing at the midpoint. Thus the two panel-average bounds for $`J_R-\rho`$ are

```math
 \frac{1065}{P}+\frac{\log(1.02\cdot.590/(h u))}{\log\Lambda},
 \qquad
 \frac{2850}{P}+\frac{1+\log(1.02\Lambda\cdot2\cdot.602/(h\ell))}{\log\Lambda}.
```

This also justifies absolute integrability in these panels, disregarding their two exceptional points.

## Exact checks

For each amplitude cell combine the weighted regular and singular contributions and add $`1/2`$. Taking the minimum lower and maximum upper bound over all amplitude cells gives [the output](bounds.out)

```math
 [-6.384023179009,-5.404514638509].
```

The [program](bounds.py) uses rational bounds for $`\Lambda,P`$ and reduces each logarithm by powers of two to $`1\le y\le2`$. Use $`v=(y-1)/(y+1)`$ in $`2\sum_{s=0}^{13}v^{2s+1}/(2s+1)`$ with tail in $`[0,2v^{29}/(29(1-v^2))]`$. No floating comparison, numerical quadrature or simulation enters this calculation. Run `python3 -I -B paper-ii/verify.py` from the root to check the inputs and reproduce the calculation.
