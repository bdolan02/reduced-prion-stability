# A second calculation of the threshold

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

Run from this directory with Python 3.9 or later, C++20 and assertions enabled.

~~~sh
python3 -I -B verify.py --jobs 3
~~~

This implements both stages of [the theorem](../THEOREM.md). It uses the same analytical reduction, including the earlier graph estimates. It does not consume a single accepted leaf or step from the first implementation. The [checker](verify.py) looks up the unchanged [cubic arithmetic](../../upper-strip/rescaled/cubic.hpp) and [original comparisons](../../upper-strip/rescaled/criteria.hpp) in the previous interval. The [transcript](cover.txt) is regenerated in a fresh build.

## 1. A second clock

Use the [reciprocal-free flow](../../upper-strip/rescaled/README.md) with $ds/d\xi=1+mK$. The [step code](dynamics.hpp) uses exactly the same majorant through order 14 as the preceding calculation. Decision constants use IEEE binary64 under the [same assumptions](../../upper-strip/VALIDATION.md). Step magnitudes and signs can now depend polynomially on the input. For each point they are fixed in the normalized time variable. In a signed step of length $h$ use $\lVert h\rVert$ in the first-exit and absolute coefficient bounds and the signed model in the actual time convolution. Any halving precedes the enclosure used for the accepted step.

In these units the first-return time claim requires a separate clock enclosure. Throughout the validated tube $|\Delta y|\le.5$ and thus $K\le e^{.5}K_0$ with $K_0$ the initial model norm. Therefore the change in $s$ lies within
$$
 m e^{.5}K_0\lVert h\rVert
$$
of $h$, in either direction. We accumulate the model $h$ with rounding charges and add $1.67mK_0\lVert h\rVert$ plus the positive floor to its error, using $e^{.5}<1.66$. The crossing projection enlarges the time error as well. The central test requires the entire resulting interval inside $(0,13.75)$.

## 2. Distinct decisions

The [additional comparisons](extra.hpp) use $\ell(H)=.52H-7.396495$ in integer arithmetic with charged divisions. To rule out an impending peak use $U=K-H+mE$ and $D=1+mK$. Instead of dividing by $D$ test $U>0$ and
$$
 52(x-M_0)D^2+U^2>0
$$
under the same additional hypotheses, with $M_0$ the starting maximum or $95/32$. A projection proposes up to five signed time corrections with a scalar velocity estimate and the current residual polynomial. The duration has zero proposed error because its coefficients are free choices. The state still includes the entire incoming error. The test of $|x+1|<1/16$ in the padded box uses the [same monotonic projection argument](../VALIDATION.md) and inflates $H,y,s$ by the full residual bound.

The transfer from a maximum tests a mark in the interior with either branch $H-\alpha v<-31/8$, enclosing $v$ with error $.0000801$ about $t_0$. In the marked calculation the piecewise penalty is zero, a polynomial or a symmetric interval about zero enclosing both possibilities. The strict comparison uses both possible input slopes whenever needed and tries both output slopes. It can evaluate the change in $v$ by direct subtraction, by the common linear tail, or by checking both endpoint choices for the secant deviation from $.52$ in $[-.01105,.01105]$. With the two values $w,v$ in the sum $w+v$ held fixed, the difference formula in [§4](../VALIDATION.md) is affine in that deviation. Therefore the endpoint checks suffice. The central case alternatively tests $|H+4.05|<.029999$, $|t_0|<.007915$ at the projected point, the elapsed bounds and $6400\gamma>5.25$.

## 3. Coverage

The [driver](recheck.cpp) stores each interval by integer endpoints times $2^{-44}$ and verifies exact midpoint parity before subdivision. The first ten roots cover the two outer surfaces. The next ten cover $\mathcal W$ using the different $H$ boundaries
$$
 (-84,-76,-70,-66,-64,-62,-60,-56,-52,-48,-40)/16.
$$
All 20 roots include the entire scaled interval $[65/2,1061/32]$. The driver visits the upper child first, counts every split and accumulates the exact dyadic weights. An unresolved box or failed limit terminates verification. The Python driver verifies the original grid, root identifiers, counts and transcript.

| Stage | Leaves | Main step attempts | Greatest depth |
|---|---:|---:|---:|
| Outer | 21,025 | 3,107,159 | 27 |
| Marked | 5,608 | 1,493,494 | 36 |

There are 70 transfers to marks, 4,645 strict marked decreases and 43 central predecessor tests. The proof concerns the same parameter interval including the fold, subject to the equality case of the analytic drift. No rate of convergence is deduced from these counts.
