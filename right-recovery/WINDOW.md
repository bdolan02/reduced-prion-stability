# The first interval of failure and how its width changes

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

This corollary combines **three** results for [Gabriel's limiting ODE](https://doi.org/10.3934/mbe.2015.12.789), starting from the parameters of [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). Its middle interval uses the [fold connection and disk](../fold-connection/README.md). [Recovery on the right](THEOREM.md) can be proved independently of that connection.

Write $\theta=(a,b,\beta,p)$ as in [ROBUSTNESS.md](ROBUSTNESS.md), and use the normalized equilibrium $(1,1,1)$. Let $\mathcal F_\theta$ consist of $\gamma>0$ for which the equilibrium fails to attract all positive solutions. Local exponential stability holds throughout the ranges considered here.

**Theorem.** On a relative neighborhood of $\theta_0=(1/16384,1/8404992,256/513,0)$ there are smooth functions $\gamma_-(\theta)<\gamma_+(\theta)$ such that

$$
  \boxed{\mathcal F_\theta\cap (0,171/80000]=
         [\gamma_-(\theta),\gamma_+(\theta)].}                     \tag{1}
$$

This is the first connected component of the failure set on each such line. It contains the example level $1/640$. The full line may have other components above $171/80000$. On all these lines the [large-exponent bound](LARGE.md) and its [extension to all incidence exponents](INCIDENCE.md) confine those to $(171/80000,1/20)$ after shrinking the common neighborhood if needed. At the central point,

$$
 \begin{aligned}
 .000828765891437608503154&<\gamma_-<.000828765891437608503155,\\
 .002130445601290245481065&<\gamma_+<.002130445601290245481067,\\
 .001301679709852636977911&<\gamma_+-\gamma_-<.001301679709852636977912 .
 \end{aligned}
$$

At either endpoint exactly one nonconstant positive periodic orbit exists. It is the only nonempty compact invariant set in the positive octant avoiding equilibrium there. Throughout the interior there are at least two cycles, one attracting and one of saddle type. These are the only two from the lower fold up through [the earlier bound](../fold-threshold/TWO_CYCLES.md) $67897/81920000$, and from [the new bound](PAIR.md) $10907/5120000$ up to the upper fold, always excluding the folds themselves. [Both ends](BOTH_ENDS.md) admit a description of the compact global attractor. An exact count throughout the interior would require an additional global exclusion.

## 1. Identifying the same thresholds

The [first-loss theorem](../fold-threshold/NEARBY.md) gives global attraction for every positive $\gamma$ below a smooth lower fold. The [disk theorem](../fold-connection/surface/README.md) and its [persistence proof](../fold-connection/ROBUSTNESS.md) give a curve of folds with two simple zeros in $p$ and nonzero slopes there as a function of $\gamma$. For nearby normalized rates and sufficiently small fixed $p\ge0$ the two crossings persist. The disk supplies a positive periodic orbit at both crossings and the two indicated cycles at each intermediate level. The lower crossing is identified with the first-loss fold in the persistence proof by the common simple augmented zero.

At the upper crossing the seed $(H_f,y_f,L_f,0,r_f)$ in [the curve calculation](../fold-connection/right.txt) is byte-identical to [the present seed](right.txt). Both tests use radius $10^{-22}$ on the free variables, with $s=640p=0$ at the zero. More precisely the five-variable augmented system imposes $s=0$, and eliminating that coordinate gives exactly the four-variable system of [CENTRAL §1](CENTRAL.md). The unique zeros agree. Choice of time, transverse coordinates and normalization agree there. The derivative of the reduced four-variable system has nonzero determinant. Hence for small parameter changes the two descriptions define the same continued upper fold by uniqueness in the implicit function theorem. This also follows from monotone inversion of the decreasing fold graph.

[ROBUSTNESS.md](ROBUSTNESS.md) gives global attraction from strictly above that fold through $171/80000$. Intersect the parameter neighborhoods and shrink so that $1/640$ lies strictly between the crossings and the upper crossing is strictly below $171/80000$. These three pieces prove (1). Both endpoints lie in the failure set because of their cycles. The lower and upper counting theorems give the endpoint and adjacent counts. The width enclosure uses the original fold cubes before outward decimal rounding.

## 2. Sensitivities of the global boundary

Hold the other normalized coordinates fixed. Use $A=16384a,\ B=8404992b$ and write $W_\gamma=\gamma_+-\gamma_-$. Here $W_\gamma$ denotes an interval length. At $(A,B,\beta,p)=(1,1,256/513,0)$ the following intervals enclose the derivatives.

| Coordinate | $\partial\gamma_-$ | $\partial\gamma_+$ | $\partial W_\gamma$ |
|---|---|---|---|
| $A$ | $[.0008174934137,.0008174934138]$ | $[.0002562002241,.0002562002242]$ | $[-.0005612931897,-.0005612931895]$ |
| $B$ | $[.0002554127901,.0002554127902]$ | $[-.0002427622976,-.0002427622975]$ | $[-.0004981750878,-.0004981750876]$ |
| $\beta$ | $[.0007544874474,.0007544874475]$ | $[.0051021522948,.0051021522949]$ | $[.0043476648473,.0043476648475]$ |
| $p$ | $[.0789582559160,.0789582559161]$ | $[-.0412399933203,-.0412399933202]$ | $[-.1201982492364,-.1201982492362]$ |

By smooth dependence the signs persist on a sufficiently small relative rectangle. The width strictly decreases as any one of $A,B,p$ increases and strictly increases with $\beta$. In particular, every sufficiently small positive $p$ at the central rates restores global attraction **at the old upper endpoint** and also at the old lower endpoint. No explicit positive radius for these statements is claimed.

The [first column](../fold-threshold/sensitivity.txt) uses the [earlier derivative proof](../fold-threshold/SENSITIVITY.md). For the second, use its smooth parameter-dependent chart in time $m\mu t$, with $m=1/128$,

$$
 x=\log(n/257),\quad y=\log(z/257),\quad
 E=e^x,\quad H=(w/(257/513)-1)/m+mBE ,
$$

where $(w,n,z)$ are the normalized states in [ROBUSTNESS.md](ROBUSTNESS.md). The shear is a smooth invertible change of coordinates even for varying $B$. It fixes the same section $x=-1$. Put

$$
 O=128(256-513\beta)/257,\quad K=65664\beta e^{y+p(x-y)},\quad M=O+K .
$$

Then

$$
 x'=\frac{H-BE/128-M}{1+M/128},\quad
 H'=(256A+B)/257-AH/128-B(1-A/16384)E,\quad
 y'=128(e^{(r/6400)(x-y)}-1).
$$

These follow from the normalized equations by substitution. In $H'$ the added derivative $mBE x'$ cancels the incidence term. Let $G$ be the closing residual at time $L$ and denote partial derivatives by subscripts. At the fold $\det[G_H,G_y,G_L]=0$, $B_0=\det[G_y,G_L,G_r]>0$. Differentiating $G=0$ along the fold in a parameter $\zeta$ and taking a determinant gives

$$
                 \partial_\zeta\gamma_+
        =-\frac{\det[G_y,G_L,G_\zeta]}{6400 B_0}.
$$

The unknown mark displacement drops out by the first determinant identity. The formula is unaffected by the parameter-dependent section coordinates, since it differentiates the level on a curve of true closing solutions.

[sensitivity.cpp](sensitivity.cpp) uses the same field and Taylor recurrences as [the lower-fold code](../fold-threshold/sensitivity.cpp) on the right cube, reading the five-token seed, checking zero $p$ and the opposite sign of $B_0$. The initial state is $(-1,H,y)$ with zero parameter derivatives at fixed section coordinates. The three first derivatives in each augmented state correspond to $(A,B,r)$ or $(\beta,p,r)$. Time coefficients follow by series multiplication and division, with $E'=Ex'$, $K'=K(y'+p(x'-y'))$ and $(e^{\gamma(x-y)})'=\gamma e^{\gamma(x-y)}(x'-y')$. The constant offset $O$ enters only at order zero. A strict Picard enclosure of each panel for the state and all derivative slots supplies a uniform Taylor remainder via the same recurrence. The $r$ column is cross-checked against the section calculation. The [outputs](sensitivity.txt) use 288 panels at order 40 and 320 at order 42. Both give the indicated enclosures. Width derivatives are interval differences.

An additional consistency check uses $s=640p$, $r=6400\gamma$ and [the earlier slope](../fold-connection/right.out) $s'_f(r_f)\in[-2.424830654638,-2.424830654637]$. Inversion gives

$$
 \partial_p\gamma_+=\frac1{10s'_f(r_f)}
 \in[-.04123999332027,-.04123999332024].
$$

In particular at fixed $\gamma=\gamma_+(\theta_0)-d$ for $d>0$ small, the local transition as $p$ increases occurs at $p_{\rm crit}=-10s'_f(r_f)d+O(d^2)$. The linear coefficient is between $24.24830654637$ and $24.24830654638$. For sufficiently small nonnegative $p$ in a common neighborhood there are two cycles below this transition, one at equality and global attraction above it, by the local count at the upper crossing.

## 3. Fixed powers near zero

For the ray $p=\kappa\gamma$ with $\kappa\ge0$ sufficiently small, throughout $0<\gamma\le171/80000$ we remain in the neighborhood of (1). For either endpoint function the difference $\gamma-\gamma_\pm(a,b,\beta,\kappa\gamma)$ has derivative $1-\kappa\partial_p\gamma_\pm>0$ after shrinking the neighborhoods, and its unique zero continues smoothly from $\kappa=0$. Thus the same closed-interval description holds on these rays with the moving endpoints. This is a statement for sufficiently small real powers, with no conclusion at a positive integer power.

At zero the endpoint derivatives in $\kappa$ are $\gamma_\pm\partial_p\gamma_\pm$ by differentiation. At the central rates the width derivative in $\kappa$ belongs to $[-.0001532974717172,-.0001532974717168]$.

[window.py](window.py) checks the [four input digests](window.sha256), anchor identity, exact differences, products and inverse slope. Its [output](window.txt) uses rational arithmetic. These comparisons rely on the earlier proofs for the interpretation of those inputs. They do not revalidate the whole disk or the lower exclusion.
