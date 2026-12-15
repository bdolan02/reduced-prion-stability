# Periods at fixed power and along convex profiles

[bdolan02](https://github.com/bdolan02) · Computer-assisted mathematics with OpenAI Codex (GPT-6)

The [period theorem](../period-fibers/README.md) treats constant incidence exponents $p$. Another natural choice in [Gabriel's limiting equations](https://doi.org/10.3934/mbe.2015.12.789) keeps the power $p/\gamma$ of $W$ fixed. Both choices and every affine profile $p=p_0+\kappa\gamma$ with $p_0,\kappa\ge0$ have the same inverse period counts. We prove this on [the component of periodic solutions](../fold-connection/surface/README.md) through [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). Section 5 specifies when the counts also hold in the whole open octant. All parameter paths here compare separate autonomous equations.

## 1. The count for a prescribed shape

Use the earlier scales $r=6400\gamma$, $s=640p$, $L=T/128$ with $T$ the least positive period at $\mu=1$. Write $I=[r_-,r_+]$ for the projection of the component onto the $r$ axis. Let $h$ be positive and smooth on $I$, with
$$
                   h''\ge0,\qquad 0\le rh'\le h .
$$
For $\eta\ge0$ consider the profile $s=\eta h(r)$. Thus $h=1$ keeps $p$ fixed and $h=r/10$ keeps the power $\eta=p/\gamma$ fixed. Any nonzero nonnegative affine choice is obtained by an affine $h$. For a nonlinear example use $h=a+br+cr^2$ with $a>0$, $b,c\ge0$ and $cr_+^2\le a$.

Let $s_f(r)$ be the [fold height](../fold-connection/README.md) on the component. Define
$$
              f(r)=s_f(r)/h(r),\qquad \eta_c=\max_I f.
$$
The maximum is unique, at a point $r_c$. Write $L_c$ for the corresponding period coordinate. The maximizing exponent lies between the [fixed-power maximizer](../fold-connection/POWER.md) and the maximum of $s_f$, inclusively.

* For $\eta>\eta_c$ the component contributes no orbit. At equality there is just the limiting fold orbit. For $0\le\eta<\eta_c$ there is one circle of periodic solutions. There is a single fold orbit at either end of its exponent interval. Between the two ends there are exactly two orbits, one attracting and one saddle.
* On that circle the period has a unique nondegenerate minimum on the saddle arc and a unique nondegenerate maximum on the attracting arc. At each extreme there is one exponent. Every strictly intermediate least period occurs at exactly two distinct exponents, with the stability types and ordering of [the inverse table](../period-fibers/README.md#1-the-period-on-each-loop).
* As $\eta$ increases to $\eta_c$, the minimum period and the exponent attaining it increase strictly. The maximum period and the exponent attaining it decrease strictly. The two pairs meet at $(L_c,r_c)$ in the scaled coordinates.

For fixed power the critical value $\eta_c$ is the [previously enclosed threshold](../fold-connection/power.out), approximately $4.75376736118$. A statement at a general power refers to this component.

## 2. The fold projection

Let $A_h=h s_f'-h's_f$. Up to $r=6.3$ the [fixed-power argument](../fold-connection/POWER.md) gives $rs_f'-s_f>0$. Thus $A_h>0$ since $rh'\le h$. On the rest of $I$,
$$
                A_h'=h s_f''-h''s_f<0
$$
by the certified strict concavity there and $s_f\ge0$. At the right endpoint $A_h<0$. Since $f'=A_h/h^2$, the maximum is quadratic, with strict derivative signs elsewhere. Before the fixed-power maximizer $A_h>0$, and beyond the maximum of $s_f$ it is negative. This proves the location statement.

Write $F=s/h(r)$ on the disk and use the original [signed coordinate](../fold-connection/surface/README.md#4-global-coordinates-on-this-component) $u$ with $u^2=s_f(r)-s$. The coordinates
$$
       u/\sqrt{h(r)},\qquad
       \operatorname{sgn}(r-r_c)\sqrt{\eta_c-f(r)}
$$
give a smooth closed disk on which $F$ is $\eta_c$ minus the sum of the squares. Indeed at fixed $r$ the first coordinate covers $[-\sqrt f,\sqrt f]$. The second is strictly increasing with positive derivative, including at $r_c$ by Taylor division by $(r-r_c)^2$. Here and below a signed square root takes the value zero at the sign change. This proves the circle and orbit counts. On a subtop circle the differential of $F$ does not vanish. At the peak its Hessian is negative definite.

## 3. A common derivative bound

Use the [marked determinant notation](../period-fibers/README.md#2-a-derivative-at-fixed-period) and the disk coordinates $(L,r)$. Write $s=\sigma(L,r)$, $B=-C>0$, and
$$
 J_{j,X}=\det\frac{\partial(G,X)}{\partial(H,y,s,j)}
          \qquad (j=r,L,\quad X=C,K).
$$
The total derivative of $X$ on the solution surface in direction $j$ is $J_{j,X}/C$. Define
$$
 \begin{aligned}
 U&=K J_{r,C}-C J_{r,K},\\
 V&=C J_{L,K}-K J_{L,C},\\
 W_0&=r V-D C^2.
 \end{aligned}
$$
Then
$$
 \sigma_L=D/B,\qquad \sigma_r=K/B,\qquad
 \sigma_{rr}=-U/B^3,\qquad \sigma_{rL}=V/B^3 .
$$
The [band checks](band.txt) prove
$$
            0\le\sigma_r\le s/r
                  \quad\Longrightarrow\quad U>0,\ V>0,\ W_0>0.        \tag{1}
$$
The band suffices simultaneously for all the profiles above. In fact, put $q=h'/h$. At any zero of $F_r$ one has $\sigma_r=q\sigma$ with $0\le q\le1/r$. At that point
$$
       F_{rr}=(\sigma_{rr}-Fh'')/h<0,\qquad
       F_{rL}=(\sigma_{rL}-q\sigma_L)/h>0.                            \tag{2}
$$
For the second inequality the numerator times $B^3$ is $V-q D C^2$, positive at both endpoints of the allowed range of $q$ by (1).

**Period projection.** The [geometry of the disk](../period-fibers/README.md#4-the-second-parametrization-of-the-disk) gives one closed interval of $r$ at any strictly intermediate $L$ in the original range, with $F=0$ at its two ends and positive in between. At either extreme of that range the interval is a point with $K=0$ and $F=0$. By (2) every stationary value at fixed $L$ is a strict maximum, hence there is a unique maximizing point $r_h(L)$ in each interval. It is continuous by compactness and uniqueness of the zero of $F_r$ and smooth by (2), including by extension at either end. The height $m_h(L)=F(L,r_h(L))$ satisfies
$$
             r_h'=-F_{rL}/F_{rr}>0,\qquad m_h'=D/(Bh).
$$
There is just one zero of $m_h'$, at $L_c$, and $m_h''(L_c)<0$ by the negative definite Hessian. The height increases strictly from zero to $\eta_c$ and decreases strictly to zero again.

Consequently a second smooth pair of disk coordinates is
$$
 \operatorname{sgn}(r-r_h(L))\sqrt{m_h(L)-F(L,r)},\qquad
 \operatorname{sgn}(L-L_c)\sqrt{\eta_c-m_h(L)} .
$$
To see smoothness divide the radicands near their zeros by $(r-r_h(L))^2$ and $(L-L_c)^2$, respectively. The quotients extend smoothly and positively by Taylor's formula. At fixed $L$ the first coordinate ranges between the two signed square roots of $m_h(L)$, with strictly positive derivative in $r$. The second increases with positive derivative over the full diameter. Again $F$ is $\eta_c$ minus the sum of squares.

This proves the inverse counts. The extrema are nondegenerate since on a subtop circle $F_r=0$ implies $F_L\ne0$ and then $L''=-F_{rr}/F_L$. The signs of $D$ give a minimum on the saddle arc and a maximum on the attracting arc. A fold is not a period critical point on these circles. The two fold periods are ordered by the strict increase along the fold. Each arc is a graph over $r$, and the two solutions of equal period cannot exchange order by injectivity of $(L,r)$. This gives the same table as for constant $p$. Inverting $m_h$ on the two sides and using $r_h'>0$ proves the strict motion in §1.

## 4. Comparing profiles

Write $g_i=\eta_i h_i$ for two profiles admitting cycles on the disk. Suppose $g_1\ge g_0$ pointwise. The filled regions $\sigma\ge g_i$ nest. Consequently the two extreme periods move inward weakly, and strictly under strict pointwise order. Indeed $L$ is a coordinate and cannot have an extremum in the interior of the larger region. The same argument applies to the two fold exponents using $r$.

For the exponents **at the period extrema**, let $\Delta=g_1-g_0$. A sufficient condition for the same inward order is
$$
                      0\le r\Delta'\le\Delta .                        \tag{3}
$$
This includes increasing one or both of the nonnegative affine coefficients $p_0,\kappa$ while keeping the other nondecreasing. Interpolate by $g_t=g_0+t\Delta$, $0\le t\le1$. All intermediate profiles satisfy the shape conditions or are zero. Their filled regions are nonempty. Along either ordinary extremum differentiate $\sigma=g_t$ and $\sigma_r=g_t'$ to get
$$
 \frac{dL}{dt}=\frac{\Delta}{\sigma_L},\qquad
 \frac{dr}{dt}=\frac{\sigma_{rL}\Delta/\sigma_L-\Delta'}{g_t''-\sigma_{rr}} .
$$
The denominator in the second expression is positive by (1). At the minimum $\sigma_L>0$ and $\sigma_{rL}>\sigma_L/r$ by $W_0>0$. At the maximum $\sigma_L<0$ and $\sigma_{rL}>0$. Thus the lower extremizing exponent increases weakly and the upper decreases weakly. Both motions are strict under (3) and strict pointwise order. If the last level is a singleton, the endpoint comparison follows by compactness and nesting. If an earlier level is already a singleton, all higher feasible levels have that same singleton.

**Why pointwise order is insufficient.** Take $g_0=a+br$ with both coefficients positive and sufficiently small. At its minimum-period point choose $N>\sigma_{rL}/\sigma_L$ and set
$$
                g_t=g_0+t\exp(N(r-r_+)).
$$
For sufficiently small $t>0$ the profile is increasing and convex, $g_t-rg_t'>0$ by the original uniform margin $a$, and the circle persists. Both value and slope increased everywhere, but the derivative formula gives $dr/dt<0$ initially at the minimum. Its period increases while its exponent decreases. Replacing the perturbation by $\exp(-Nr)$ for sufficiently large $N$ gives $dr/dt>0$ initially at the maximum while preserving the shape conditions for small $t$. In this second example the slope decreases.

At a given $L$ the most permissive exponent for the amplitude depends on the logarithmic derivative instead. If $h_1'/h_1\ge h_0'/h_0$, then $r_{h_1}(L)\le r_{h_0}(L)$. Indeed $(\sigma/h_1)_r\le0$ at the old maximizer. Uniqueness and the derivative signs give the claim, with equality at either extreme of $L$. In particular the extremizing graph for every allowed shape lies between those for fixed power and fixed $p$.

## 5. Scope and persistence

The compact disk and its smooth charts persist for [nearby normalized rates](../fold-connection/ROBUSTNESS.md). The strict signs on the closed band in (1) persist as well. Otherwise a sequence of violating points would limit to a violation on the original disk. The strict fold estimates $rs_f'-s_f>0$ through $6.3$ and $s_f''<0$ thereafter persist on the moving intervals, by the same argument. The proof works in one neighborhood for every shape meeting the stated hypotheses on its corresponding interval. If the time scale varies, compare periods in the time $\mu t$.

To make these counts global use [the full line classification](../interior-count/README.md#5-basins-disks-and-nearby-equations) at sufficiently close normalized rates. Require $p(\gamma)\ge0$ uniformly sufficiently small on $0<\gamma\le1/20$ and nonnegative elsewhere, with the stated shape on the fold interval. For small $p$ the moving endpoints are the continuations of the two disk folds. They agree near the ends by local uniqueness, and the middle between those neighborhoods lies below the fold height for small enough $p$. Hence all cycles in the indicated range lie on this component. The [large-exponent theorem](../right-recovery/REGION.md) gives global attraction for the remaining exponents, regardless of the nonnegative value of $p$. This includes small nonnegative affine coefficients. For shapes satisfying the hypotheses on all $0<r\le320$ and normalized by $h(10)=1$, monotonicity of $h$ and nonincrease of $h/r$ give $h\le32$ there. Thus one sufficiently small amplitude works for all these shapes. No explicit radius or amplitude bound is given.

## 6. Verification

Use the validated [surface](../fold-connection/surface/README.md) and [period](../period-fibers/README.md#6-verification) enclosures first. The [screening calculation](verify.py) pairs every one of the 693 original tiles with the corresponding row of [the surface transcript](../fold-connection/surface/tiles.out) and [the first derivative tests](../period-fibers/turns.txt). Each displayed lower endpoint is rounded down and each upper endpoint up by [the interval formatter](../periodic-fold/validate.hpp). The code uses exact rational arithmetic on these decimals.

On a physical solution $s\ge0$ and $B=-C<3 B_s/2$ by the [period derivative estimate](../fold-connection/QUANTITATIVE.md), where $B_s=\det[b,c,d]>0$. Let $s_{\rm up}$ be the constant term of the tile's predictor for $s$ plus the sum of absolute values of all its other coefficients and the entire free radius $10^{-8}$. This bounds $s$ from above on the tile. The program may skip the second derivatives only if $s_{\rm up}<0$, the upper bound for $K$ is negative, or
$$
                 K_{\rm low}\,r_{\rm low}>
                      \tfrac32(B_s)_{\rm up}\,s_{\rm up}.
$$
All three possibilities rule out the band, which requires $K\ge0$ and $rK\le B\cdot s$.

Every other tile uses [band.cpp](band.cpp). It evaluates the original mode 4 with all first and second derivatives on the full free cube, degree eight, 180 panels and order 23. It forms $C,D,K$ and the four bordered determinants. For the last row of the latter it differentiates all three columns of $X$ by the product rule. The expressions $U,V,W_0$ are computed as bivariate models before taking ranges. All three lower endpoints must be strictly positive on the tile. The checker also requires $C<0$ and that the two computed enclosures of $K$ overlap. This uses the same [arithmetic bounds](../fold-connection/ARITHMETIC.md). The screening and determinant rows must agree exactly with [the supplied table](band.txt).

From the extracted root use Python 3.9 or newer, C++20 with 64-bit long, 128-bit integers and GMP with GMPXX. Set CXX and GMP_PREFIX if necessary.

~~~sh
python3 -I -B period-paths/verify.py --screen
python3 -I -B period-paths/verify.py --jobs 2
~~~

The first command checks the selection of tiles using prior enclosures. The second also computes all selected derivatives. The optional flag `--guard` adds compiler checks for signed overflow, shifts and division by zero. This is a computer-assisted mathematical argument with no claim of formal verification or external human review.
