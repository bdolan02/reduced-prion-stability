# A uniform entrance-time formula across the basin boundary

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

This note sharpens [the delay theorem](DELAY.md) for [Gabriel's limiting equations](https://doi.org/10.3934/mbe.2015.12.789) on the line through [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). The return map near a fold gives an inverse square root in the passage time. The next term depends on both the cubic return coefficient and the variation of the period. The global step uses the exclusion of every other compact invariant set disjoint from the equilibrium [at the threshold](THEOREM.md#4-what-happens-at-the-fold).

## Statement

Use the same sufficiently small attracting neighborhood $N$, first entrance time $\tau_\gamma(b)$, fold basins $B_e,B_c$, fast set $S$, and constant $C$ as in [the delay theorem](DELAY.md#theorem). Write $g=\gamma_f-\gamma>0$. There is a smooth real function $\sigma$ of the initial state, positive on $B_e$, negative on $B_c$, with zero set $S$ and nonvanishing differential on $S$. Uniformly on each compact set $K$ of positive initial states, as $g\downarrow0$,
$$
 \boxed{\displaystyle
 \tau_\gamma(b)=
 \frac{C}{\sqrt g}\left(\frac12-\frac1\pi\arctan\frac{\sigma(b)}{\sqrt g}\right)
 +J_t\log\frac{1}{g+\sigma(b)^2}+O_K(1) .} \tag{1}
$$
Here $280.13870220<C<280.13870221$ and
$$
 784.11560127<J_t<784.11560128 .
$$
The logarithm is natural. The bounded error has no numerical bound asserted here. The choice of $\sigma$ away from $S$ is nonunique. Its sign and first derivative on $S$ are fixed by the construction. In particular $S$ is a smooth embedded surface, closed relative to the positive octant.

The following values of $\tau_\gamma$ hold up to a bounded additive error for each fixed state.

| Fold behavior of the initial state | Entrance time below the fold up to $O(1)$ |
|---|---:|
| $B_e$ · equilibrium | $0$ |
| $S$ · exponential approach to the cycle | $C/(2\sqrt g)+J_t\log(1/g)$ |
| $B_c$ · algebraic approach to the cycle | $C/\sqrt g$ |

For a fixed nonempty compact set take the largest applicable entry for the supremum, also up to $O_K(1)$. For a moving initial point in a compact set with $\sigma(b)/\sqrt g\to z$, the limit of $\sqrt g\,\tau_\gamma(b)$ is $C(1/2-\arctan(z)/\pi)$, including the limits at $z=\pm\infty$. Thus a starting point can tend to the fast set and still give any fraction of the full leading delay. For example, near any point of $S$ the submersion property realizes all finite $z$ by taking $\sigma=z\sqrt g$ and the infinite limits by taking $\sigma=\pm g^{1/4}$.

These statements also hold on each fixed sufficiently nearby normalized line in [the neighborhood theorem](NEARBY.md), with the corresponding constants and time $\mu t$. The numerical bounds are only for the central line.

## 1. Straightening the fast set

Take the smooth family of section maps of [the delay proof](DELAY.md#1-coordinates-and-constants), $\Delta=6400g$. Use initial eigenvector coordinates $(u,v)$ with multipliers $1,\lambda$, $|\lambda|<1$, and positive coefficients $A,B$ in that proof. At $\Delta=0$ write the map as
$$
 (u,v)\longmapsto (u+f(u,v),\ \lambda v+j(u,v)),
$$
where the values and first derivatives of $f,j$ vanish at the origin. We construct local coordinates that make the first derivative in the neutral direction equal to one along the entire fast curve.

First construct a smooth graph $u=s(v)$ of exponentially convergent points. Fix $|\lambda|<r<1$. For a small prescribed $v_0$, consider sequences $z_n=(u_n,v_n)$ with norm $\sup_{n\ge0}r^{-n}\|z_n\|_\infty$ in a small closed ball. Update all entries simultaneously by
$$
 \widetilde u_n=-\sum_{k=n}^\infty f(z_k),\qquad
 \widetilde v_0=v_0,\quad \widetilde v_{n+1}=\lambda v_n+j(z_n).
$$
With a common derivative bound $\epsilon$ on $f,j$, the Lipschitz constant is at most $\max(\epsilon/(1-r),(|\lambda|+\epsilon)/r)<1$ for a sufficiently small ball. The prescribed coordinate is within the ball and the other updated coordinates have norm bounded by this factor times the radius. The fixed sequence is a true orbit by subtraction. This operator is smooth on a slightly larger open ball. Derivatives of the pointwise terms of order $k\ge1$ are bounded on unit directions by a constant times $r^{kn}$ at index $n$, which also controls the summed tails and the Taylor remainders. The identity minus its sequence derivative has a bounded inverse by a geometric series. The implicit function theorem gives smooth dependence on $v_0$. Thus $u_0=s(v_0)$ is smooth, $s(0)=s'(0)=0$ by linearization, and shifting the sequence gives invariance on a smaller interval.

Write $\widehat u=u-s(v)$. At $\widehat u=0$ the map on $v$ is a contraction $v\mapsto h(v)$ near zero. Let $c(v)$ denote the derivative of $\widehat u_+$ with respect to $\widehat u$ there, so $c(0)=1$ and $c>0$. Set
$$
 M(v)=\exp\left(\sum_{n\ge0}\log c(h^n(v))\right),\qquad U=M(v)\widehat u .
$$
This function is smooth near zero. For any $\sup|h'|<r_1<1$ on a small closed interval, $h^n$ and every fixed positive derivative order of $h^n$ are $O(r_1^n)$ there. For a higher derivative use induction, since the new highest derivative is multiplied by $h'(h^n)$ and the remaining terms have at least two lower derivative factors, hence are $O(r_1^{2n})$. This gives convergence with all derivatives. Now $M(0)=1$ and $M(v)=c(v)M(h(v))$. Consequently at $\Delta=0$, $U_+=0$ and $\partial_U U_+=1$ along $U=0$.

The coordinate change is independent of $\Delta$ and tangent to the identity. Put
$$
 s_0=U^2+\Delta,\qquad F(U)=AU^2+B\Delta,\qquad A,B>0 .
$$
Taylor expansion, using the exact two identities along $U=0$ at $\Delta=0$, yields a cubic coefficient $A_3$ such that
$$
 \begin{aligned}
 d:=U_+-U &= F(U)+ A_3 U^3+
    O(s_0^2+|v|s_0+\Delta|U|),\\
 |v_+|&\le q|v|+K_0s_0,\quad |\lambda|<q<1,\\
 P_\Delta(U,v)&=T_f+P_u U+O(s_0+|v|).
 \end{aligned} \tag{2}
$$
The coefficients $A,B,P_u$ are unchanged. In particular, the parameter error is $O(\Delta(|U|+|v|+\Delta))$ by smoothness. The constant $K_0$ and the small rectangle can be chosen afresh.

## 2. Duration up to a bounded error

Choose a sufficiently small square $\max(|U|,|v|)\le h_0$ and then $0\le\Delta\ll h_0^2$. By (2), $d$ lies between two positive multiples of $s_0$ for $s_0>0$. There is no transverse exit since $q h_0+K_0(h_0^2+\Delta)<h_0$. Each start in a smaller disk exits through $U\ge h_0$ in finite time for $\Delta>0$. The overshoot is $O(h_0^2+\Delta)$ inside the enlarged section domain. For $\Delta=0$ the sign of $U$ is preserved. Negative starts approach the origin algebraically by $d\asymp U^2$, positive starts exit, and zero starts approach exponentially. On the negative side, the reciprocal increment bounds give $|U_n|\asymp 1/n$, and the second inequality of (2) gives $v_n=O(n^{-2})$ by geometric convolution.

The argument of [§3 of the delay proof](DELAY.md#3-departures-enter-the-equilibrium-neighborhood-in-bounded-time) applies in these coordinates because the local arcs have compact closure avoiding $\overline N$, and the exit is bounded away from the central cycle. To recall the quantifiers, if arbitrarily small starting disks and ranges of $\Delta$ allowed unbounded times after exit, exits from starts tending to the origin with $\Delta\to0$ would limit to an off-cycle point with a compact past avoiding the equilibrium. A future tending to the fold cycle is then impossible by the global classification. Finite entrance into $N$ persists, a contradiction. We fix the resulting small starting disk and parameter interval. This also identifies the signs at zero parameter with the stated basins.

For a passage from $U_i$ in this disk to $U_j\ge h_0$ let $s_n=U_n^2+\Delta$. In what follows $\Delta>0$. The following three sums are bounded uniformly over all starts there.
$$
 \sum_{n=i}^{j-1}s_n=O(1),\quad
 \sum_{n=i}^{j-1}|v_n|=O(1),\quad
 \sum_{n=i}^{j-1}\frac{\Delta |U_n|}{s_n}=O(1). \tag{3}
$$
The first follows by summing $d\ge c_1s_0$ and the second by geometric decay with this summable forcing. For the last one, throughout a step starting at $U$, $x^2+\Delta$ is comparable to $s_0$ and $|U|\le |x|+O(s_0)$. Since $d\asymp s_0$, comparison with the integral on that step reduces the sum to a constant times
$$
 \int_{\mathbb R}\left(\frac{\Delta |x|}{(x^2+\Delta)^2}
              +\frac{\Delta}{x^2+\Delta}\right)dx=1+\pi\sqrt\Delta.
$$
On each step Taylor expansion of the integral gives
$$
 \begin{aligned}
 \int_U^{U+d}\frac{dx}{F(x)}
 &=\frac{d}{F(U)}-\frac{F'(U)d^2}{2F(U)^2}+O(s_0)\\
 &=1+(A_3/A-A)U+
    O\left(s_0+|v|+\frac{\Delta |U|}{s_0}\right),\\
 \log F(U+d)-\log F(U)&=2AU+O(s_0+|v|).
 \end{aligned} \tag{4}
$$
Indeed $(1/F)''=O(s_0^{-2})$ and $(\log F)''=O(s_0^{-1})$ on the step. Also $d/F(U)=1+O(\sqrt{s_0}+|v|)$ and $U^3/F(U)=U/A+O(\Delta |U|/s_0)$. The term $-AU$ in the integral comes from using a discrete return map.

Set
$$
 J_t=\frac{P_u+T_f(A-A_3/A)}{2A}.
$$
Equations (2)–(4) show that the total elapsed time along these arcs equals
$$
 T_f\int_{U_i}^{U_j}\frac{dx}{F(x)}
      +J_t\log\frac{F(U_j)}{F(U_i)}+O(1).
$$
The exit coordinate is bounded above and bounded away from zero. Replacing it by $+\infty$ in the integral costs $O(1)$, and the upper logarithm is bounded. Integration gives (1) with $\sigma=\sqrt{A/B}\,U_i/80$ for an initial section point. Here $F(U_i)=6400B(g+\sigma^2)$, and the time from exit to $N$ is bounded. The arcs miss $N$ so that a prior entrance cannot shorten the time.

## 3. Initial conditions in the entire octant

Fix a state tending to the fold cycle at equality and choose a positive finite time at which it crosses the section in the small starting disk. Use this particular crossing, continued by transversality, on a neighborhood of the state and for small $\Delta$. It occurs at a uniformly bounded time. No earlier entrance into the positively invariant $N$ can occur. The local choice of $\sigma$ uses the crossing at **equality**. The new crossing changes $U_i$ by $O(\Delta)$ uniformly after shrinking the neighborhood. Writing $\mathcal H_g$ for the two explicit terms of (1) gives
$$
 \mathcal H_g'(\sigma)=-\frac{C/\pi+2J_t\sigma}{g+\sigma^2}.
$$
This is $O(1/g)$ on a bounded interval, so the substitution costs only $O(1)$. The local function has nonzero differential at its zeros since the transverse hitting map has rank two. In fact the map there is projection along the flow after a finite-time local diffeomorphism. At a state in $B_e$ take the constant local function $1$, since a finite entrance into $N$ persists on a neighborhood. These arguments cover the octant.

Two such local functions agree to first order at every common zero. The two fold crossings differ by finitely many returns near the fixed orbit, allowing zero returns if the times coincide. This relation between hitting maps persists on a neighborhood of the zero by transversality and uniqueness. In the straightened coordinates the transverse derivative along $U=0$ equals one at every step. Hence the functions have identical differentials there. In this comparison both marks of the fast orbit stay in the chosen local square thereafter, and the successive local crossings are precisely the returns used above.

Take a smooth locally finite partition of unity subordinate to these open neighborhoods and average the local functions with it. This gives a smooth $\sigma$ with the stated zero set, differential and signs. Near any zero it differs from a chosen local function $\sigma_0$ by $O(\sigma_0^2)$ by Taylor expansion in submersion coordinates. The intervening values have magnitude comparable to $|\sigma_0|$. The derivative bound there improves to $O(1/(g+\sigma_0^2))$, so the change in (1) is again bounded. Around a nonzero point, both choices stay away from zero and have the same sign, and the difference of the two expressions is bounded. A finite subcover gives the uniform remainder on compact sets. For a different sufficiently small entrance neighborhood, use a smaller and a larger common Lyapunov sublevel. Their entrance times differ by a bounded amount, by uniform exponential decay in the larger sublevel.

If $K\subset B_e$, the entrance times are uniformly bounded by compactness. If $K$ meets $S$ and misses $B_c$, the two principal terms in (1) are largest at $\sigma=0$ since $J_t>0$. If $K$ meets $B_c$, a fixed negative value gives the claimed lower bound on the supremum. For the upper bound write $z=|\sigma|+\sqrt g$. The deficit of the arctangent term from $C/\sqrt g$ is at least $c_2/z$ for a constant $c_2>0$, using $\arctan x\ge c_3\min(x,1)$ for $x\ge0$. The logarithmic term is at most $J_t\log(2/z^2)$. Their combined excess over $C/\sqrt g$ is therefore bounded above. This proves the compact supremum statement.

## 4. Computing the cubic coefficient

At $\Delta=0$, a curve tangent to the neutral direction and invariant through degree three can be constructed formally in $(U,v)$ by setting $v=v_2U^2+v_3U^3$. At each of degrees two and three the coefficient equation has nonzero factor $1-\lambda$. On this curve the first coordinate of the return is $U+AU^2+A_3U^3+O(U^4)$ by (2). The two coefficients do not change under $U=t+c_2t^2+c_3t^3+O(t^4)$, by direct substitution in the conjugacy. Thus on the central line we may compute them with $t=H-H_f$, whose tangent agrees with $U$ by the coordinate choice in [the delay proof](DELAY.md#1-coordinates-and-constants).

Use the earlier shooting residual $G$ and its columns $a,b,c,d$ at the fold, in variables $(H,y,L,r)$. Hold $r=r_f$. Set
$$
 H=H_f+t,\quad y=y_f+kt+k_2t^2+k_3t^3,\quad
 L=L_f+\ell_1t+\ell_2t^2+\ell_3t^3 .
$$
Write $p=(0,1,k)^\top$, $\mathcal M=[b,c,-p]$. First solve $a+bk+c\ell_1=0$ by adjoining the parameter column $d$ with coefficient zero. Thus
$$
 k=-\frac{\det[a,c,d]}{\det[b,c,d]},\qquad
 \ell_1=\frac{\det[a,b,d]}{\det[b,c,d]},\qquad P_u=128\ell_1.
$$
The next equations express the return to the curve at $t_+=t+At^2+A_3t^3$ through order three. Let $g_j$ be the coefficient of $t^j$ in $G$ using the already determined terms of degree below $j$ only. Then
$$
 \mathcal M(k_2,\ell_2,A)^\top=-g_2,\qquad
 \mathcal M(k_3,\ell_3,A_3)^\top=-g_3+(0,0,2k_2 A)^\top .
$$
The last component accounts for $k_2(t_+^2-t^2)$. Similarly the first-order parameter calculation with $\Delta=r_f-r$ gives $B=\det[b,c,d]/\det\mathcal M$, as in [the delay calculation](DELAY.md#1-coordinates-and-constants). Indeed eliminate the time column $c$ from the other columns by projection along the velocity. In the section coordinates $H$ and $y-kH$, the projected $b$ has second coordinate $\lambda-1$, since the return derivative is triangular with its first column $(1,0)^\top$. The projected $-p$ has coordinates $(-1,0)^\top$. Expanding along the time column gives $\det\mathcal M=c_x(1-\lambda)$.

The [program](profile.cpp) checks that both linear systems are nonsingular and uses interval Taylor coefficients with denominator $2^{224}$. The [earlier contraction calculation](../periodic-fold/point.txt) for the four fold equations bounds each row of the fixed point map on the radius $10^{-22}$ cube by $10^{-12}$ times that radius about the same center. The fixed point therefore lies within $10^{-34}$ of the center. Here we take the looser radius $10^{-30}$, also rounding the center outwards.

For $g_2,g_3$ the program uses ordinary coefficients modulo $t^4$, multiplying by convolution, dividing recursively by matching products, and using $(\exp u)'=u'\exp u$ for exponentials. The panel duration is itself a polynomial in $t$. In each panel normalized to $[0,1]$ we enclose all twelve state coefficients by strict Picard inclusion for the field multiplied by this duration. The Taylor recurrence of [the fold proof](../periodic-fold/PROOF.md) is then applied over this coefficient algebra. A final coefficient of order $N$ evaluated on the entire tube bounds the remainder after order $N-1$ in normalized time, component by component. The two calculations use $(288,40)$ and $(320,42)$ for panels and order. Both [transcripts](profile.txt) give
$$
 -.0202001305\le A_3\le-.0202001304,\qquad
 784.1156012751\le J_t\le784.1156012752 .
$$

Smooth dependence of the fold and its simple eigendirections gives smooth dependence of the coefficients, which require only finite derivatives. Near the central line $J_t$ remains positive. The expansion concerns time in the limiting equations only. It does not specify experimental times or a measured biological response.
