# A small-exponent interval without a floor on a

Companion to [Uniform stability regions](UNIFORM_RATES.md). Same autonomous equations, positive parameters, $R_0>1$ and notation, except that we impose no lower bound on $\gamma$.

**Theorem.** For every $B>0$ there is $g(B)>0$ such that for all $a>0$, $b\ge B$, $\beta\in[0,1)$, $p\ge0$ and $0<\gamma\le g(B)$ the endemic equilibrium is Lyapunov stable and attracts every positive solution.

The proof extends [the previous compactness argument](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/COMPACT.md) to a vanishing lower rate. The new estimates couple the maximum of $z$ to a logarithmic comparison for $x$. The argument below establishes existence. The [fourth-power](POLYNOMIAL.md) and [cubic](CUBIC.md) refinements give an explicit choice $g(B)=\max(10^{-7}B^4,10^{-9}B^3)$.

## 1. Bounds from an average and an excursion

Use the earlier [large-coupling result](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/DIVIDED.md), [preliminary cases](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/NOTE.md) and [positive orbit bounds](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/FILTERS.md). We may assume $B\le b\le1$, $0<a<1$, $0<\gamma<1-p\le1$ and $\beta>0$. For $a$ above any fixed positive threshold the [previous theorem](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/COMPACT.md) applies for sufficiently small $\gamma$. We work first with $0<a,\gamma\le B/100$.

Set $X=\max(1,\max_K x)$, $Z=\max(1,\max_K z)$, $M=\max(1,\max_K y)$ on the compact positive omega-limit set $K$. The maxima of $x$ and $S=x+b y$ give $X\le1+b/a$ and $M\le1+X/b$ as before. At a maximum of $z$ on a complete trajectory, write $\langle\cdot\rangle$ for the past average with density $\gamma e^{-\gamma u}$ on $u\ge0$. Then $y=z$, $z^\gamma=\langle y^\gamma\rangle$ and $z\le\langle y\rangle$ by concavity. Integrating the derivative $S'=a+b-a x-b y$ gives
$$
 \gamma S=a+b+(\gamma-a)\langle x\rangle-b(1-\gamma)\langle y\rangle .
$$
Thus $bZ\le a+b+\gamma X$ (also true for $Z=1$), so
$$
 aZ\le a+[a^2+\gamma(a+b)]/b < b/8.
$$

While $y\le1/4$, $V=S-b/4$ satisfies $V\le x$ and $V'\ge a(1-V)+3b/4$. For $V\le2Z$, this implies $V'\ge b/2$. Within $4Z/b$ time units after an entrance, $x\ge V\ge2Z>D$ for the rest of the excursion. The infinite-past case follows by comparison from arbitrarily early times using boundedness. Hence $\min_K y\ge e^{-4Z/b}/4$ as in the [first comparison](UNIFORM_RATES.md#1-equations-and-the-common-upper-bound-on-x). For $x>2Z$, the function $x-b\log y$ has strictly negative derivative because $D\le\max(Z,y)$ gives $(1+y)P\ge x/Z>2$. Comparing its maximum on $K$ to its value where $x$ is maximal yields
$$
 X\le6Z+b\log(4M)\le6(1+a/b+\gamma X/b)+\log(8X)+1 .
$$
The right side is at most $6.06+0.06X+5\sqrt X$, so $X\le100$. In particular $Z\le 1+1/100+100/100\le3$.

We have common upper and positive lower bounds on $y,z$ depending only on $B$. At the minimum of $x$ use $x=(a+b)/(a+b y/D)$ and the common bounds on $y,D$ to conclude that $x$ is also bounded away from zero. These bounds are valid uniformly as $a,\gamma$ approach zero and as $\beta$ approaches either endpoint.

## 2. Restoring the slow variable

For clarity, the [frozen-coordinate argument](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/SLOW.md) works on this entire box. At each fixed $z$ solve
$$
 aD(Y,z)+bY=a+b,\quad X_f=D(Y,z),\qquad
 D(q,z)=\alpha+\beta q^p z^{1-p}.
$$
The unique root lies in $(1/2,1+a/b]$, since $D(1/2,z)\le3$, $a\le b/100$ and the derivative in $Y$ is at least $B$. The graph and its positive lower bounds extend to $a=0$ and both endpoints of saturation, with $Y_z\le0$, $Y(1)=1$ and bounded first derivatives. Enlarge the $z$ range to include one if needed.

Put $U=x/X_f$, $v=y/Y$, $D_f=D(y,z)/X_f$, $\xi=x-X_f$, $\zeta=y-Y$, $n=\xi+b\zeta$. The energy
$$
 E=X_f L(U)+b\int_Y^y\left(q-\frac Y{X_f}D(q,z)\right)\frac{dq}{q}
$$
has fixed-$z$ derivative
$$
 -(a+b)(U-1)^2/U-bY(D_f-1)(v/D_f-1).
$$
The second term is nonpositive because both $D(q,z)$ and $q/D(q,z)$ are nondecreasing. Also $n'=-n+(1-a)\xi$ at fixed $z$. Adding a small uniform multiple of $n^2$ yields $\widetilde E$ with fixed derivative at most $-c\rho^2$ where $\rho^2=\xi^2+\zeta^2$ and $c>0$. Indeed $(n^2)'\le-n^2+\xi^2$ and $b\ge B$. Bounded mixed derivatives on the enlarged compact box give $|\widetilde E_z|\le C\rho$ since the derivative vanishes on the graph.

Write $z'=\gamma k_\gamma(y,z)(y-z)$ with
$$
 k_\gamma(y,z)=\int_0^1[1+t(y/z-1)]^{\gamma-1}\,dt
$$
bounded above and away from zero uniformly, including at $\gamma=0$. Since $(z-1)(Y-z)\le-(z-1)^2$ and $|Y-z|\le C_1|z-1|$, we obtain
$$
 \left(\widetilde E+\tfrac12(z-1)^2\right)'
 \le -c\rho^2+C_2\gamma[\rho^2+\rho|z-1|]-c_3\gamma(z-1)^2 .
$$
The square inequality absorbs the mixed term for sufficiently small positive $\gamma$, uniformly in the other parameters. A minimum on $K$ gives equilibrium. Combining this interval with the previous one for $a\ge B/100$ proves the theorem.

## 3. Consequence for any sequence escaping the previous bounds

**Combined theorem.** Given any $\eta>0$ there is an $\epsilon>0$ such that in the autonomous problem
$$
 \max(a,b,\gamma)\ge\eta,\qquad
 \min(b,\gamma,\beta,1-\beta)\le\epsilon
$$
imply global asymptotic stability in the positive octant, for all $p\ge0$.

For $a\ge\eta$ use [COMPACT](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/COMPACT.md) and [SMALL_UNIFORM](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/SMALL_UNIFORM.md), taking a smaller floor if necessary. For $b\ge\eta$ and $\gamma\le g(\eta)$ the theorem just proved applies. In all remaining cases $\gamma\ge\min(\eta,g(\eta))$ and [the uniform-rate theorem](UNIFORM_RATES.md) applies, choosing a reciprocal integer below that floor. Take $\epsilon$ below this floor and below all the other finitely many positive widths.

Thus if a sequence of counterexamples has $\min(b,\gamma,\beta,1-\beta)\to0$, then $a,b,\gamma\to0$ simultaneously. This is a necessary condition for such a sequence. It does not rule out an interior counterexample, or even a sequence with $a\to0$ alone and the four quantities in the minimum bounded below.
