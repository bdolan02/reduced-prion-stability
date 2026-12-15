# Uniform settling time across the boundary between basins

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

The [settling-time law](DELAY.md) gives limits on compact sets. Here we resolve initial states moving across the boundary, compute the next logarithmic term, and allow a smooth transverse change of **any** normalized parameters. This extends the [lower-fold profile argument](../fold-threshold/PROFILE.md) to the upper fold and to transverse paths at both ends. We use the [equations and fixed rates](THEOREM.md) of [Gabriel](https://doi.org/10.3934/mbe.2015.12.789) on the line of [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). The general saddle-node delay exponent is classical, see [Kuehn](https://arxiv.org/abs/0807.1546).

## Result

Take either endpoint at the central rates. Write $\theta=(a,b,\beta,p)$ as in [ROBUSTNESS.md](ROBUSTNESS.md), and let $\Gamma(\theta)$ be that continued fold. Consider a smooth path $(\theta(z),\gamma(z))$ starting at this point at $z=0$, admissible for small $z\ge0$. Define

$$
 g(z)=\begin{cases}
  \gamma(z)-\Gamma(\theta(z)) &\text{at the upper fold},\\
  \Gamma(\theta(z))-\gamma(z) &\text{at the lower fold}.
 \end{cases}
$$

Assume $d=g'(0)>0$. On this side global attraction holds for sufficiently small $z>0$, by the two endpoint theorems. Measure time in units $\mu t$, equal to original time on the example line. Use any fixed smooth identification of initial coordinates through the family, agreeing with the central coordinates at zero. Take the first entrance time $\tau_z(b)$ into a sufficiently small common quadratic Lyapunov sublevel about the normalized equilibrium, as in [DELAY.md](DELAY.md). Here $b$ denotes an initial state.

**Theorem.** There is a smooth function $\sigma$ of the initial state, depending on the chosen central fold but independent of the transverse path. It is positive on the equilibrium basin $B_e$ at the fold, negative on the open basin $B_c$ of algebraic approach to the fold cycle and zero precisely on the set $S$ of exponential approach, with nonzero differential on $S$. On every compact set $K$ of positive states, uniformly for $b\in K$ as $z\downarrow0$,

$$
 \boxed{\displaystyle
 \tau_z(b)=\frac{C}{\sqrt{d z}}\left(\frac12-\frac1\pi
 \arctan\frac{\sigma(b)}{\sqrt{d z}}\right)
       +J_t\log\frac{1}{d z+\sigma(b)^2}+O_K(1).}                   \tag{1}
$$

The bounded error may depend on the path, the neighborhood and $K$. The logarithm is natural. The coefficients in this formula describe time, distinct from the distance coefficients of [BOTH_ENDS.md](BOTH_ENDS.md).

| Endpoint | $C$ | $J_t$ |
|---|---|---|
| Lower | $(280.13870220,280.13870221)$ | $(784.11560127,784.11560128)$ |
| Upper | $(375.97121362,375.97121363)$ | $(211.23895162627,211.23895162628)$ |

For fixed $b$ in $B_c$ the time is $C/\sqrt{dz}+O(1)$. For $b\in S$ it is $C/(2\sqrt{dz})+J_t\log(1/z)+O(1)$. For $b\in B_e$ it stays bounded. For a moving point in a compact set with $\sigma(b)/\sqrt{d z}\to u$, the limit of $\sqrt{d z}\,\tau_z(b)$ is $C(1/2-\arctan(u)/\pi)$.

**Changing the incidence exponent alone.** Hold the three other normalized coordinates fixed and fix $\gamma$ at either original endpoint. Take $z=p$. By [the boundary derivatives](WINDOW.md) both transverse speeds are positive. The [exact comparisons](transition.txt) give

$$
 \begin{array}{c|c|c}
   &d & C/\sqrt d\\ \hline
 \text{lower} & [.0789582559160,.0789582559161] &
 (996.9522066820,996.9522066827)\\
 \text{upper} & [.0412399933202,.0412399933203] &
 (1851.3788630714,1851.3788630738).
 \end{array}
$$

In particular a fixed initial state on the old fold cycle has **half** the tabulated leading coefficient and the stated logarithmic term. There is no numerical range of $p$ or uniform error constant asserted by this limit.

## 1. Path reduction

Work in the eigenvector coordinates $(u,v)$ at the selected fold, with neutral initial direction $(0,1,k)$ in the common section chart and first coordinate the normalized left eigenvector. At the upper fold these are the coordinates of [DELAY §1](DELAY.md), and at the lower use the [earlier convention](../fold-threshold/DELAY.md). With $r=6400\gamma$ the positive coefficient $B$ is the first-coordinate derivative of the return at the origin with respect to $r$ at the upper end and $-r$ at the lower. Write $A>0$ for the neutral quadratic coefficient, $T_f$ for the period and $P_u$ for the neutral derivative of the return time, both in $\mu t$ units.

The return map $F_{\theta,\gamma}$ at a moving fold has a smooth fixed mark $m(\theta)$. Its derivative at the central mark in our basis is $\operatorname{diag}(1,\lambda)$, $|\lambda|<1$. Differentiate
$$
           F_{\theta,\Gamma(\theta)}(m(\theta))=m(\theta)
$$
along the parameter path at zero. Projection onto the first coordinate cancels the derivative of $m$. Therefore the first component of the derivative of $F_{\theta(z),\gamma(z)}(0,0)$ is exactly $6400dB$. With $\Delta=6400d z$, the coefficient in front of $\Delta$ is $B$ for every allowed path. The other component is allowed an arbitrary $O(\Delta)$ term. The section, changes of input variables and time coordinates can be fixed as in [ROBUSTNESS.md](ROBUSTNESS.md). Smooth changes of those identifications give only $O(z)$ shifts of any chosen transverse entrance.

## 2. Passage through the return rectangle

We detail the transfer of the [first-loss profile proof, §§1–3](../fold-threshold/PROFILE.md). At $\Delta=0$, let $u=s(v)$ be the smooth local fast curve, $h$ the return restricted to it, and $c(v)$ the derivative transverse to it in coordinate $u-s(v)$. Near zero, $c(0)=1$, $c>0$ and $h$ contracts. These facts follow from the same weighted sequence contraction as in that proof. Explicitly, for the nonlinear remainders $f,j$ of the two components at zero parameter, iterate
$$
 \widetilde u_n=-\sum_{\ell=n}^{\infty}f(u_\ell,v_\ell),\qquad
 \widetilde v_0=v_{\rm initial},\quad
 \widetilde v_{n+1}=\lambda v_n+j(u_n,v_n).
$$
With weight $\rho^{-n}$, $|\lambda|<\rho<1$, small Lipschitz constant $\eta$ of both remainders bounds the contraction factor by $\max(\eta/(1-\rho),(|\lambda|+\eta)/\rho)$. Smoothness follows from the implicit function theorem on this space since derivatives of any positive order $k$ on unit directions at index $n$ are $O(\rho^{kn})$. The initial coordinate $u_0=s(v_{\rm initial})$ has $s(0)=s'(0)=0$.

Use the path-independent coordinate
$$
 U=(u-s(v))\exp\Big(\sum_{n\ge0}\log c(h^n(v))\Big).
$$
The sum converges with all derivatives because $h^n$ and each of its positive-order derivatives decay geometrically on a smaller interval, by the chain rule and induction on derivative order. The product identity makes $U_+=0,\ \partial_U U_+=1$ exactly on $U=0,\Delta=0$. Thus writing $D=U^2+\Delta,\ F=AU^2+B\Delta$, Taylor expansion gives
$$
 \begin{aligned}
 U_+-U&=F+A_3U^3+O(D^2+|v|D+\Delta|U|),\\
 |v_+|&\le q|v|+K_0D,\qquad |\lambda|<q<1,\\
 P_\Delta&=T_f+P_u U+O(D+|v|).
 \end{aligned}                                                     \tag{2}
$$

The coefficients $A,A_3,T_f,P_u$ use the **zero-parameter** return. The parameter-dependent error here uses smoothness along the path and the derivative calculation in §1. The coordinate change is tangent to the identity and uses only the fold map.

In a sufficiently small square $U_+-U$ is between positive multiples of $D$ when $D>0$. There is no vertical exit for sufficiently small $\Delta$. At $\Delta=0$ the negative side tends to zero with $|U_n|\asymp1/n$, the zero set tends exponentially and the positive side exits. At positive $\Delta$ all sufficiently close starts exit through the positive side. The exit coordinate stays bounded above and away from zero. Every such exit reaches the common small neighborhood in bounded additional time after shrinking the starting disk and range of parameters. The [compactness argument at recovery](DELAY.md) applies to any of the paths here. Otherwise exits for starts tending to zero and $z\to0$ would limit to an off-cycle point with a whole past in the closed local tube, avoiding equilibrium. A future approaching the fold cycle would violate the global classification at the central parameter, while a finite entrance to the open sublevel persists. The same argument at the lower endpoint uses [its global classification](../fold-threshold/THEOREM.md).

With $\Delta>0$, until exit the sums of $D$, $|v|$ and $\Delta |U|/D$ are bounded uniformly. The first two follow by telescoping and geometric convolution. For the last, compare each step of size comparable to $D$ with the integral of $\Delta |x|/(x^2+\Delta)^2+\Delta/(x^2+\Delta)$ on that step, using $|U|\le |x|+O(D)$. The entire line integral is $1+\pi\sqrt{\Delta}$. On each step Taylor expansion as in the earlier profile gives
$$
 \int_U^{U_+}\frac{dx}{F(x)}
 =1+(A_3/A-A)U+O(D+|v|+\Delta|U|/D),\quad
 \log\frac{F(U_+)}{F(U)}=2AU+O(D+|v|).
$$
Here $F(x)=Ax^2+B\Delta$. The second-order correction in the discrete integral contributes $-AU$. Matching the return time in (2) and summing yields
$$
 J_t=\frac{P_u+T_f(A-A_3/A)}{2A},\qquad
 C=\frac{\pi T_f}{80\sqrt{AB}} .
$$
The exit contributes a bounded error if replaced by infinity in the integral, and a bounded upper logarithm. Evaluation at the initial crossing gives (1) with $\sigma=\sqrt{A/B}\,U/80$ there.

## 3. Global dependence on the initial state

For each initial state approaching the cycle at equality, choose a finite future hit in the small disk at equality. Use the resulting $\sigma$ as a function of nearby states. The hit is transverse and its continuation differs by $O(\Delta)$ on the given path, which changes (1) by a bounded amount since its derivative in $\sigma$ is
$$
                 -\frac{C/\pi+2J_t\sigma}{d z+\sigma^2}.
$$
No earlier entrance into the invariant sublevel can be followed by this hit. Near an initial state in $B_e$ use the constant 1, since a finite entrance persists. These choices use only zero-parameter data. They have common signs and, at each zero, identical nonvanishing differentials. This follows from transversality, the rank-two hitting map and the unit derivative of the successive transverse returns on $U=0$. The local choices can be glued by a smooth, locally finite partition of unity. Near each zero the resulting function differs from a given local choice $\sigma_0$ by $O(\sigma_0^2)$ by the common first-order data. The derivative bound above gives a bounded change also after this gluing. Away from zero the signs suffice. Choose the local crossings for this gluing first on the reference path with fixed $\theta$ and unit outward change of $\gamma$. For any other path the passage rectangle may need to be smaller. Use later zero-parameter hits in that smaller disk if necessary. At every common zero they have the same transverse differential as the original choices, by the finite-return identity just proved. The same $O(\sigma_0^2)$ argument transfers the local formula to the one fixed global $\sigma$. A finite subcover on each compact set proves the claimed uniformity for each path individually.

## 4. Verification of the logarithmic coefficient

Use the [earlier cubic construction](../fold-threshold/PROFILE.md) with residual columns $a,b,c,d_0$ in $H,y,L,r$ and the upper orientation. In this paragraph $d_0$ denotes a column. At $\Delta=0$ solve for a curve invariant to cubic order. In $(U,v)$ the second component can be solved successively since each new coefficient has nonzero factor $1-\lambda$. On that curve the neutral displacement is $AU^2+A_3U^3+O(U^4)$ by (2). A scalar conjugacy tangent to the identity preserves both coefficients, by matching powers through order three. Thus one can use $t=H-H_f$ as curve parameter and write
$$
 y=y_f+kt+k_2t^2+k_3t^3,\quad L=L_f+\ell_1t+\ell_2t^2+\ell_3t^3,\quad
 t_+=t+At^2+A_3t^3 .
$$
Put $\mathcal M=[b,c,-(0,1,k)^T]$ and $B_0=\det[b,c,d_0]$. Let $g_j$ be the degree-$j$ coefficient of the three closing residuals with only the lower orders of $y,L$ supplied. Matching through degree three gives
$$
 \mathcal M(k_2,\ell_2,A)^T=-g_2,\qquad
 \mathcal M(k_3,\ell_3,A_3)^T=-g_3+(0,0,2k_2A)^T .
$$
The last summand comes from the degree-three part of $k_2(t_+^2-t^2)$. The new parameter coefficient is $B=-B_0/\det\mathcal M$, since the recovery direction increases $r$. The determinant equals $c_x(1-\lambda)$ by eliminating the time column as in [DELAY §1](DELAY.md).

In [cubic_time.cpp](cubic_time.cpp) the interval derivative over the certified radius $10^{-22}$ box encloses the mean derivative from the seed to its unique root. Recompute the residual at the seed with 352 panels and order 52, solve that interval-enclosed linear system by determinants and subtract the full correction interval. The resulting coordinate widths are below $10^{-34}$. This step uses the [original existence proof](CENTRAL.md) and does not assume that changing the radius around a rounded center preserves a zero. The two integrations with 288 panels of order 40 and 320 of order 42 then bound the ordinary cubic coefficients. The [output](cubic_time.txt) gives $.09245034808262\le A_3\le.09245034808263$ and the upper logarithmic coefficient in the table. The [comparison script](transition.py) uses exact rational products and the [earlier outputs](timing.sha256) for the lower constants. It tests the endpoints for $C/\sqrt d$ by squaring the positive inequalities.
