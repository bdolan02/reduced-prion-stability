# How many exponents give a prescribed period?

[bdolan02](https://github.com/bdolan02) · Computer-assisted mathematics with OpenAI Codex (GPT-6)

Consider the [disk of periodic solutions](../fold-connection/surface/README.md) of [Gabriel's autonomous system](https://doi.org/10.3934/mbe.2015.12.789) at the rates of [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). Vary $\gamma>0$ and $p\ge0$. Every cycle below is nonconstant and positive, counted up to time shift and repetition. Its **least period** $T$ uses the original time. The two-dimensional disk parametrizes cycles at different parameters.

The [earlier range proof](../fold-connection/periods/README.md) locates the shortest and longest cycles. Here we determine all turning points of the period on every level of $p$. We first work within that component. On the $p=0$ line [the complete count](../interior-count/README.md) applies, so the inverse counts there are global in the open octant.

## 1. The period on each loop

Let $p_m$ be the [maximum fold height](../fold-connection/README.md). For $0\le p<p_m$ write $T_-(p),T_+(p)$ for the least periods at the smaller and larger fold exponents. Write $T_{\rm lo}(p),T_{\rm hi}(p)$ for the least and greatest periods on the level circle. Then
$$
             T_{\rm lo}<T_-<T_+<T_{\rm hi}.
$$
There is exactly one minimum, on the saddle arc, and exactly one maximum, on the attracting arc. Both are nondegenerate. There are no other period critical points on the circle, including at the two folds.

For a given period the second and third columns show the stability types at the **smaller** and **larger** $\gamma$ when there are two choices. At an extreme there is just one choice.

| Prescribed least period | First solution | Second solution |
|---|---|---|
| $T_{\rm lo}$ | Saddle | |
| $(T_{\rm lo},T_-)$ | Saddle | Saddle |
| $T_-$ | Lower fold | Saddle |
| $(T_-,T_+)$ | Attracting | Saddle |
| $T_+$ | Attracting | Upper fold |
| $(T_+,T_{\rm hi})$ | Attracting | Attracting |
| $T_{\rm hi}$ | Attracting | |

Other periods are absent. At $p=p_m$ there is just the peak cycle. For $p>p_m$ the component is empty. As $p$ increases toward $p_m$, both the period of the minimum and its $\gamma$ coordinate strictly increase. Both the period of the maximum and its $\gamma$ coordinate strictly decrease. All four limits are the corresponding coordinates at the peak.

## 2. A derivative at fixed period

Use the [shooting notation](../fold-connection/README.md#1-the-marked-equations)
$$
 r=6400\gamma,\quad s=640p,\quad L=T/128,\qquad
 (a,b,c,d,e)=(G_H,G_y,G_L,G_s,G_r).
$$
Here $G=0$ expresses closure of one marked orbit. All derivatives in column notation hold the other shooting variables fixed. Put
$$
 D=\det[a,b,c],\quad C=\det[a,b,d],\quad K=\det[a,b,e] .
$$

On the solution disk $C=B_s L_H<0$ by the [period derivative test](../fold-connection/QUANTITATIVE.md), with $B_s=\det[b,c,d]>0$. The marked coordinates $(H,r)$ may therefore be replaced smoothly by $(L,r)$. This change is injective because each fixed-$r$ interval has $L_H<0$ throughout. It extends locally across the boundary. Denote the value of $s$ in these coordinates by $\sigma(L,r)$.

By Cramer's rule with unknowns $H,y,s$,
$$
              \sigma_r=-K/C,\qquad \sigma_L=-D/C .
$$
To differentiate $K$ on the surface use the two determinants
$$
     J_j=\det\frac{\partial(G,K)}{\partial(H,y,s,j)},\qquad j=r,L .
$$
The final variable in each determinant varies while the other one of $r,L$ is held fixed. Add to the last column the first three multiplied by the corresponding implicit derivatives. Its top three entries become zero. Thus $\partial_j K$ **on the surface** equals $J_j/C$. In particular at $K=0$,
$$
        \sigma_{rr}=-J_r/C^2,\qquad \sigma_{rL}=-J_L/C^2.
$$

The [uniform checks](turns.txt) give the implication
$$
       K=0 \quad\Longrightarrow\quad
       J_r>0,\qquad \frac12<\frac{-J_L}{J_r}<4.                   \tag{1}
$$
The test holds even at the top, where $D=K=0$. Fixing the period avoids division by $D$ at this point. We do not assume concavity of the entire height function.

## 3. Critical points and inverse counts

The [signed disk coordinates](../fold-connection/surface/README.md#4-global-coordinates-on-this-component) give $s=s_m-u^2-v^2$. In particular $ds\ne0$ on every subtop circle including the boundary. On such a circle a critical point of $L$ is equivalent to $\sigma_r=0$. Thus $K=0$ and $D\ne0$ there. A fold, where $D=0$, cannot be a period critical point on a subtop circle.

At a critical point the circle is locally a graph $L(r)$. Differentiating $\sigma(L(r),r)=s$ twice gives
$$
           L''(r)=-\sigma_{rr}/\sigma_L=-J_r/(CD).
$$
By [the stability classification](../fold-connection/surface/README.md) the saddle arc has $D>0$, so every critical point on it is a strict nondegenerate minimum. The attracting arc has $D<0$, so every critical point there is a strict nondegenerate maximum. Each arc is a graph over an open interval of $r$. Two minima on the first arc would force an intervening local maximum. The reversed argument applies to the second arc. Compactness of the circle gives both extrema, proving uniqueness.

The saddle period decreases then increases in increasing $r$, and the attracting period increases then decreases. The [strict increase along the fold curve](../fold-connection/README.md) gives $T_-<T_+$. These facts give the counts in §1. In the mixed case the attracting solution has smaller $r$ for periods just above $T_-$, since it starts at the left endpoint there. The solutions vary continuously and cannot exchange order because $(L,r)$ is injective. The same order at $T_+$ follows by continuity and distinctness. This proves the table including the folds.

## 4. The second parametrization of the disk

Write $L_0=T_{\rm lo}(0)/128$, $L_1=T_{\rm hi}(0)/128$ and let $L_m$ be the scaled period at the peak. The projection of the disk into the $(L,r)$ plane is an embedded smooth closed disk. At fixed $L_0<L<L_1$ the line of that period cuts its boundary in exactly two transverse points by §3 at $s=0$. Thus its intersection with the disk is a single closed interval. Indeed the boundary is a Jordan curve and the bounded side is entered at the first crossing and left at the second. At either extreme there is just one point.

On each such interval $\sigma$ vanishes at the two ends and is positive inside. All its critical points in $r$ are strict maxima by (1), so there is a unique one. Put
$$
       r_*(L)=\operatorname*{argmax}_r\sigma(L,r),\qquad
       m(L)=\sigma(L,r_*(L)).
$$
Use the sole point at $L_0,L_1$. These points also satisfy $K=0$ by §3. The critical graph is continuous by compactness and uniqueness of the zero of $K$ in each fiber, including the two ends. By $\sigma_{rr}<0$ it is smooth, with local extensions at the ends. The height is strictly increasing in $r$ to the left of this graph and strictly decreasing to the right. The derivatives are
$$
       r_*'(L)=-J_L/J_r,\qquad m'(L)=\sigma_L(L,r_*(L))=-D/C.
$$
In particular $r_*$ is strictly increasing by (1). This sign requires a mixed derivative estimate in addition to the test for turning points. In the original coordinates it gives
$$
             1/1638400<d\gamma_*/dT<1/204800 .
$$

**Quantitative separation.** There is a sharper consequence of the same [intervals](turns.txt). On each of the 49 rows requiring the curvature test, let $j$ be the displayed upper bound for $J_r$ and let $a,b$ be the displayed lower bounds for $-2J_L-J_r,4J_r+J_L$, respectively. The smallest ratios $a/j,b/j$ are $76849951/72363265$ and $3500624/17591141$ in rows 195 and 673, numbering from one. They exceed $1.06$ and $.19$. These are exact comparisons of outward bounds, also checked by [the integrated driver](../interior-count/verify_all.py). Consequently
$$
             1.03<r_*'(L)<3.81,\qquad
             1.03<819200\,\frac{d\gamma_*}{dT}<3.81 .
$$
Indeed $2r_*'-1\ge a/j$ and $4-r_*'\ge b/j$.

The [longest cycle](../fold-connection/periods/stationary.out) gives $r_*(L_1)<13.11$ and $L_1>14.98$. Since $L-r_*(L)$ decreases, it is positive everywhere on this arc. Hence $L/r_*(L)$ decreases strictly as well. In particular
$$
       \frac{d\log\gamma_*}{d\log T}
          =\frac{Lr_*'(L)}{r_*(L)}
          >1.03\,\frac{14.98}{13.11}>\frac76.
$$
Thus $T/\gamma$ strictly decreases on the arc in order of increasing period. For each fixed $0\le p<p_m$, denote the exponents at the minimum and maximum periods by $\gamma_{\rm lo}$ and $\gamma_{\rm hi}$. Integrating the logarithmic inequality gives
$$
       \frac{\gamma_{\rm hi}}{\gamma_{\rm lo}}
         >\left(\frac{T_{\rm hi}}{T_{\rm lo}}\right)^{7/6}.
$$
These are the exponents at the two period extrema, which are both strictly between the fold exponents.

The only stationary point of $m$ is $L_m$, since there both first derivatives of $\sigma$ vanish. The signed disk chart gives a negative definite Hessian at this unique peak, so $m''(L_m)<0$ by restriction to the critical graph. Thus $m$ goes strictly up from zero to $s_m$ and strictly down to zero. Inverting on the two sides gives the periods of the minimum and maximum at fixed $s$, with derivatives $dL/ds=-C/D$. Composing with the increasing $r_*$ proves all the strict motions in §1. In particular along a fixed subtop loop the exponent minimizing the period is smaller than the exponent at the peak, which is smaller than the exponent maximizing the period.

Here is a second signed chart analogous to the [original one](../fold-connection/surface/README.md#4-global-coordinates-on-this-component). Set
$$
 w=\operatorname{sgn}(r-r_*(L))\sqrt{m(L)-\sigma(L,r)},\qquad
 z=\operatorname{sgn}(L-L_m)\sqrt{s_m-m(L)} .
$$
Take each coordinate to be zero when its radicand vanishes. By Taylor's formula with integral remainder the first radicand divided by $(r-r_*(L))^2$ is smooth and positive near that graph. The same holds for the second divided by $(L-L_m)^2$ near the peak. Thus $w_r,z_L>0$ even at the respective zeros, and the formulas are smooth in local extensions at every point. At fixed $L$, $w$ covers exactly $[-\sqrt{m(L)},\sqrt{m(L)}]$. The second coordinate ranges over $[-\sqrt{s_m},\sqrt{s_m}]$. These are smooth disk coordinates and
$$
                s=s_m-w^2-z^2.
$$
Reflection $(w,z)\mapsto(-w,z)$ exchanges the two solutions with common $p,T$, fixing precisely the critical arc. This is a smooth involution in the marked-solution coordinates, including where the two choices meet.

## 5. The global result on the original line

![Number and type of periodic orbits, with three prescribed periods](count.svg)

The lines in the [diagram](figure.py) join verified samples. The derivative and coverage proofs give the counts between samples.

For $p=0$ the [global exclusion theorem](../interior-count/README.md) and the counts on this disk agree at **every** $\gamma>0$. Thus they describe every periodic orbit in the open octant on that line. The [earlier period enclosures](../fold-connection/periods/stationary.out) now give the full range of least periods, approximately
$$
        T_{\rm lo}(0)\approx1484.08889100714,\qquad T_{\rm hi}(0)\approx1918.74382816167
$$
with the displayed numbers rounded. Each extreme occurs at just one exponent. Every strict intermediate value occurs at exactly two.

Here are [direct enclosures](examples.txt) for three prescribed **exact** periods. The displayed exponents are rounded. The two entries of each row have different exponents while the model rates are fixed.

| $T$ | Smaller $\gamma$ | Larger $\gamma$ |
|---:|---|---|
| 1500 | 0.000878709264, saddle | 0.001194776998, saddle |
| 1700 | 0.001053468628, attracting | 0.001859522874, saddle |
| 1900 | 0.001866494721, attracting | 0.002126456652, attracting |

**Repetitions.** Suppose $T$ may be any period, including a multiple of the least period. Let $c_p(t)$ denote the count in §1 for least period $t$, and write $a=T_{\rm lo}(p), b=T_{\rm hi}(p)$ here only. For a subtop $p$ the number of cycles in the component with $T$ as a period is
$$
        \sum_{k=\lceil T/b\rceil}^{\lfloor T/a\rfloor} c_p(T/k)
           =2T(1/a-1/b)+O(1)
$$
as $T$ tends to infinity for fixed $p$. Every nonconstant periodic orbit has a unique least period, and at most two terms can correspond to extrema. Different summands need not count distinct parameter values. The available periods are precisely $\bigcup_{k\ge1}[ka,kb]$. Neighboring intervals meet when $k(b-a)\ge a$, so they cover the entire ray starting at $\lceil a/(b-a)\rceil a$. At $p=0$ the enclosures give $3<a/(b-a)<4$. The ray starts at four times the minimum period. At the peak the only periods are multiples of that single cycle's least period.

**Nearby parameters.** The conclusions about the component, the count by type, the critical graph and the two signed charts persist under small changes of the three fixed normalized parameters of [the disk persistence theorem](../fold-connection/ROBUSTNESS.md). For varying time scale use periods in the time $\mu t$. Indeed the marked solutions and their derivatives continue on a finite covering by smooth charts. On the compact central disk $L_H<0$ uniformly and the three strict inequalities in (1) hold on the compact zero set. Equivalently, at zeros of $\sigma_r$ the curvature is strictly negative and $-\sigma_{rL}/\sigma_{rr}$ lies strictly between $1/2$ and $4$. Failure arbitrarily nearby would give a limiting violation on the central disk by compactness and smooth dependence. The proof above therefore applies again. The [global classification near the original line](../interior-count/README.md) ensures there are no cycles off this component for sufficiently small $p\ge0$ and sufficiently close normalized rates. Here the two folds in the global count and on the component coincide by their local continuation and uniqueness. No explicit neighborhood is given. At larger $p$ these conclusions on the component leave open other components.

**Sampling.** The [sampling theorem](SAMPLING.md) classifies the empirical measures for regular observations of every positive solution. It gives a sharp error estimate at each fold and shows exactly when the observation averages need not converge. For an interval of 1700, the two examples at that period are the only cycles on this line giving identical states on every subsequent sample if started on the cycle.

## 6. Verification

The [driver](verify.py) uses [these pinned inputs](inputs.sha256) from the earlier proofs. In a temporary copy it replaces the mode-3 incidence direction by the exponent direction. In the shot initialization before rescaling, slot 3 in mode 3 now differentiates $r$, so $g[3]=1/6400$ after rescaling and $p[3]=0$. The same change applies to the initial values used to enclose the whole tube. The three directions are $H,y,r$. The slots called column 3 and $B_s$ by the inherited mode 3 therefore refer to $G_r$ and $\det[b,c,e]$ in this auxiliary call. Only the derivative column is needed from them. Mode 4 retains $H,y,s,r$ and all second derivatives. The value of $s$ in the equations still varies over the whole input box in both calls. See the [enclosure and arithmetic proof](../fold-connection/ARITHMETIC.md).

**Tiles.** The [test](test.cpp) covers the same 693 closed rectangles in the same order as the [surface proof](../fold-connection/surface/README.md), with the full free radii $10^{-8}$ on $y,L,s$. Every solution on that disk is thus covered. The bivariate polynomial degree is eight, with 180 panels and time series remainder of order 23. Test $K$ using the first derivatives. If its enclosure contains zero, evaluate all second derivatives on the same full cube. As a consistency diagnostic the two enclosures of $K$ must intersect. For the actual second-derivative check both first and second derivatives come from mode 4. In the column corresponding to $k$, the last entry used for $J_j$ is
$$
             \det[G_{Hk},b,e]+\det[a,G_{yk},e]+\det[a,b,G_{rk}].
$$
The columns are $H,y,s,j$ in that order. The tests require $C<0,\ J_r>0,\ J_L<0$ and strictly positive lower endpoints of $-2J_L-J_r$ and $4J_r+J_L$. These last two expressions are formed in polynomial arithmetic before taking ranges. This verifies (1) without differentiation of an approximate solution polynomial.

**Examples.** Each [seed](seeds.txt) gives a prescribed exact integer $T$, a one-based tile number and decimal centers of $H,y,r$. The [point verifier](examples.cpp) fixes $L=T/128$ and $s=0$. It checks the three coordinates on a cube of radius $10^{-22}$ about the decimal centers. The full cube is required to lie in the indicated free surface box. For clarity, if the tile data are the integers $a,b,c,d,e$ following the flags, the normalized coordinates are
$$
      u=(20000r-a-b)/(b-a),\qquad v=(10^8 H-c-du)/e.
$$
The verifier requires their magnitudes to be less than one and the discrepancies of $y,L,s$ from the tile predictors to be strictly within $10^{-8}$. This uses the same monomial order and divisor $10^{17}$ as [the patch reader](../fold-connection/surface/patch.hpp).

Compute $G$ at the exact center and enclose its derivative in $(H,y,r)$ on the box using 340 panels and remainder order 40. The derivative columns over the box also enclose the average columns on every chord. The determinant $K$ avoids zero, and each component of the inverse of **any such mean matrix** times the center residual has absolute value strictly below the radius by Cramer's rule. Subtract this vector from the center, using the mean on the segment to the variable point. This gives a continuous self-map of the closed cube. A Brouwer fixed point is a zero by the integral mean formula. Two zeros would contradict invertibility of the mean matrix on their chord. This proves existence and uniqueness in each box. The mark, positivity and absence of a shorter return use the [same panel and crossing argument](../fold-connection/ARITHMETIC.md). The sign of $D$, the inequality $D>2H$ and the [multiplier test](../fold-connection/surface/README.md) give the reported type. The two exponent intervals at each period are disjoint. These six local existence checks do not depend on the global number of inverse solutions.

**Run from the repository root** with Python 3.9 or newer, C++20, 64-bit long, signed and unsigned 128-bit integers and GMP with C++ bindings. Use CXX and GMP_PREFIX as needed.

~~~sh
python3 -I -B period-fibers/verify.py --examples-only
python3 -I -B period-fibers/verify.py --jobs 2
~~~

The full run also verifies the examples, compares the complete per-tile outputs and may take hours. Use the optional flag `--guard` with a compiler supporting the additional signed arithmetic checks. The original surface, range, and whole-space calculations are separate prerequisites for the corresponding conclusions. This is a computer-assisted written proof with no claim of formalization or independent human review.
