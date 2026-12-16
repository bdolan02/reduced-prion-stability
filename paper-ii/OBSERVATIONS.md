# All-time comparison at the response zeros

[Paper II](../Paper-II.pdf) · [Supplement](README.md) · [Proof map](GUIDE.md) · [Verification](VERIFICATION.md)

Use the [fresh launches](HYPOTHESES.md) with $`Y=y=\log(2Q)`$ and $`\log B=|y_+-y_-|`$. This is the all-time comparison of **two specified signals**, cited as part 2 on page 32. [Deciding their outcome](decision/EXAMPLES.md) requires a different comparison.

## 2. Finite gaps at the two exceptional phases

The phases $`\theta_1,\theta_2`$ in [the phase theorem](PHASE_PROOF.md) are zeros of the normal response. Both signs there approach $`A`$. Two trajectories approaching the same periodic orbit can retain a phase offset, so the common destination does not by itself prove the absence of an earlier or later discrepancy.

For the four fixed gaps $`d=10^{-6},10^{-7},10^{-8},10^{-9}`$, the [all-time calculation](results/quiet.out) bounds the supremum of $`\log B`$ by $`379d`$ at $`\theta_1`$ and $`41d`$ at $`\theta_2`$. These slightly relaxed envelopes are read from the individual checks. A lower witness at an identified finite time in each run gives $`\sup\log B>373d`$ and $`>39d`$, respectively. The lower witnesses need not be maxima. In every case $`B<1.001`$ throughout the future. Only these eight pairs have this particular numerical certificate.

### Covering the finite prefix

[quiet.cpp](quiet.cpp) starts from the angle enclosures proved in [phase.cpp](phase.cpp). It integrates to the time midpoint from the exact saddle enclosure followed by a small two-sided correction covering the entire phase bracket. It then applies the signed $`H`$ changes. Both states are observed on the same physical clock.

[enclosure.hpp](enclosure.hpp) implements a direction-preserving block integrator. A block is 32 panels of four original units each. The center and full spatial jet are advanced using Picard tubes, dyadic interval endpoints and Taylor remainders. The center and jet orders are 32 and 16 respectively. The jet's state enclosure starts at the enclosing box, so its tube also contains the center's trajectory. At the block boundary the state error is represented by a sum of directed segments with independent coefficients in $`[-1,1]`$. Transport every direction by the midpoint Jacobian. Bound the interval Jacobian defect times the old componentwise radii, the center step error and the dyadic rounding cost by three new axial segments. This is the mean value theorem on the entire block, retaining cancellations in each propagated direction.

On each panel the two Taylor polynomials for $`y`$ are subtracted on the **same** normalized time interval $`[0,1]`$. The last coefficient is the interval enclosure of the order-$`n`$ derivative divided by $`n!`$ over the full tube. The all-time program tests an upper bound over the entire panel, splitting into eight pieces when the bound would raise the running maximum. Lower witnesses use the actual panel starts.

### Covering every remaining time

On the attracting section put

```math
 u_A=H+5.929316478,\qquad v_A=y+10.088796993-1.308u_A,
 \qquad \|(u_A,v_A)\|_*=\max(|u_A|,4|v_A|).
```

Let $`D_A`$ be the closed ball of radius $`.0019`$ in this norm. It is contained in the [small attracting tile](results/charts.out). The absolute derivative row bounds for its return give a Lipschitz constant below $`.64`$ in this norm. The fixed mark has norm below $`4\cdot10^{-9}`$, so $`.64\cdot.0019+1.64\cdot4\cdot10^{-9}<.0019`$ proves invariance. The entire larger tile need not be invariant.

On that tile the interval jets and final slab give bounds in scaled time

```math
  |y'|<3.18,\qquad
  \|D_{\rm mark}y\|_{*,{\rm dual}}<4.83,\qquad
  \|D_{\rm mark}\mathcal T\|_{*,{\rm dual}}<1.23 .
```

The middle derivative is at fixed flight time. The last is the implicit return derivative using $`-Dx/x'`$ at the mark. For two certified entries into $`D_A`$ at nearby times let $`m_0`$ be their section distance and $`h_0`$ the absolute **scaled** time mismatch. The $`j`$th subsequent mark difference is at most $`.64^j m_0`$. The difference of mark times is at most $`h_0+1.23m_0/(1-.64)`$ by summation.

For any common time after both entries, choose the flight index and fraction along one trajectory. Compare to the corresponding fraction of the same indexed flight of the other. Varying the initial marked point along its segment in $`D_A`$, the derivative of $`y`$ at that fraction is bounded by $`4.83+3.18\cdot1.23`$. The remaining time shift along the other trajectory is at most $`h_0+1.23m_0/(1-.64)`$, since the time of a fractional point interpolates the two endpoint times. Both times lie on that trajectory's post-entry tail. This proves the permanent bound

```math
 |y_+-y_-|
 \le 3.18h_0+\left(4.83+3.18\cdot1.23(1+1/.36)\right)m_0
 \le 3.18h_0+20m_0 .
```

The timing bracket is within $`.026`$ scaled units of the tested panel start. Its latest time is at most 3.328 original units after that start. The dense check covers the entire four-unit panel, leaving no gap between the prefix and the infinite tail.

The [arithmetic check](review/numerical/check_decisions.py) combines the stored entry and prefix estimates with these tail bounds. A finite integration alone would leave the infinite tail unproved.
