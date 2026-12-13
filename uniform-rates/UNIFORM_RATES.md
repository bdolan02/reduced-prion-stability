# Uniform stability regions down to arbitrarily small positive rates

Research draft · 13 December 2026 · OpenAI Codex (GPT-6) with separate AI review

## Theorem

Consider the autonomous moment system in [Gabriel (2015), equations (13)–(18)](https://arxiv.org/abs/1406.1807) with the positive parameters and conventions of [the normalization](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/NOTE.md#1-statement-and-normalization), $R_0>1$. Set $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. Fix any integer $k\ge2$ and assume $\gamma\ge1/k$.

There are constants $\epsilon_0,\epsilon_1,b_0>0$ depending only on $k$ such that for **every** $a>0$, $b>0$, $p\ge0$ and $0\le\beta<1$, the positive endemic equilibrium is Lyapunov stable and attracts every positive solution if any one of the following holds.

$$
 \boxed{\quad \beta\le\epsilon_0\qquad\text{or}\qquad
 b\le b_0\qquad\text{or}\qquad \beta\ge1-\epsilon_1 .\quad} \tag{1}
$$

One explicit choice for the first constant is
$$
 X_0=1600k^2,\qquad B_k=k^2\left(2+\frac{(2X_0)^{k-2}}4\right),
 \qquad \epsilon_0=\frac1{8X_0(2B_k+1)}.
$$
The other two constants are existence bounds. The result covers all strips $1/(n+1)\le a\le1/n$ at once in these regions. It places no lower bound on $a$ and gives no uniform convergence speed. It is complementary to [the fixed-rate-floor theorem](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/COMPACT.md), which allows $\gamma$ to approach zero. The unrestricted question remains open.

## 1. Equations and the common upper bound on x

Use the normalized coordinates $x=V/V_\ast$, $z=Q/Q_\ast$, $y=z W_{\rm original}^{1/\gamma}$ and time scaled by $\mu$. The map is a diffeomorphism on the positive octant. By [the earlier results](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/NOTE.md) and [the large-coupling bound](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/DIVIDED.md), it suffices to assume
$$
 0<a<1,\quad 0<b\le1,\quad 0<\beta<1,\quad
 1/k\le\gamma<d=1-p\le1.
$$
Set $\alpha=1-\beta$, $r=y^p z^d$, $D(q)=\alpha+\beta q$, $D=D(r)$, $P=x/D$, $w=(y/z)^\gamma$, $h=P-1$, $j=w-1$, $s=d/\gamma$, $t=p/\gamma$. We use
$$
 x'=a(1-x)+b(1-yP),\quad (\log y)'=h,\quad
 (\log z)'=j,\quad (\log w)'=\gamma(P-w).
$$
By [the positive orbit and local stability estimates](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/FILTERS.md), each positive solution is global, its omega-limit set $K$ is compact in the positive orthant, and each point of $K$ is on a complete trajectory there. It suffices to show that $K$ contains the equilibrium. All extrema below are taken on $K$. Time derivatives at smooth extrema vanish by completeness.

Write $X=\max(1,\max_K x)$, $M=\max(1,\max_K y,\max_K z)$, $m=\min_K y$, and $S=x+b y$. At a maximum of $S$, the identity $S'=a(1-x)+b(1-y)$ gives $S=(1-a)x+a+b\le X+b$. At extrema of $z$ we have $y=z$. Thus
$$
 M\le1+X/b,\qquad \min_K z\ge m.
$$
For $0<q\le1/4$ and $y\le q$, put $V=S-bq$. Then $V\le x$ and
$$
 V'\ge a(1-V)+b(1-q).
$$
For $q=1/4$, starting at the entrance $y=q$, one has $V>0$ and $V$ reaches at least one within $2/b$ units if the excursion persists. While $z\ge1/2$, $(\log z)'\le 2^{-1/k}-1\le-1/(2k)$ by concavity of $1-2^{-u}$ on $[0,1]$. Thus $z\le1/2$ within $2k\log(2M)$ units and stays there. Once both bounds hold, $x>D$ and $y$ increases. An excursion extending indefinitely into the past would give the same bounds throughout by comparison from the arbitrarily distant past, excluding a minimum there. Using $h\ge-1$ from entrance to a minimum gives
$$
 m\ge \tfrac14\exp[-2/b-2k\log(2M)]. \tag{2}
$$

The next comparison prevents an unbounded rise of $x$ during a low excursion of $y$. Define
$$
 U=x-b\log y+4k b\max\{\log(z/4),0\}.
$$
On $x>4k$ the derivative of $U$ divided by $b$ is at most
$$
 2-(1+y)P+4k\,{\bf1}_{z>4}(w-1).
$$
It is strictly negative. For $z\le4$ use $D\le\max(4,y)$ and $(1+y)P\ge x/4$. For $z>4$ and $y/z\le1/2$ the correction is at most $-2$. For $1/2\le y/z<1$ one has $yP\ge x/2$ there. For $y\ge z>4$, use $yP\ge x(y/z)^d\ge xw$. The function is locally Lipschitz and the derivative formula holds almost everywhere along trajectories, including level sets. A maximum on $K$ cannot have $x>4k$, by integrating on a short past interval.

Comparing this maximum to the value at a maximum of $x$ and using (2) gives, when $X>4k$,
$$
 X\le4k+2+b\log(4M)+6kb\log(2M)
 \le4k+2+(1+6k)(\log(8X)+1).
$$
Here $M\le2X/b$ and $b\log(1/b)\le1$. Since $\log X\le\sqrt X$ for $X\ge1$, the last expression is at most $40k\sqrt X$. We have proved $X\le X_0$ uniformly even as $b/a$ diverges.

## 2. Weak saturation for every coupling

Let $\beta\le\epsilon_0$, so $\alpha\ge1/2$. At a maximum of $w$, $w=P\le 2 X_0$. Write $L(u)=u-1-\log u$, $Q=(x-1)^2/x$, $G(u)=u(u-1)/D(u)$, $T_s(w)=w^s-1-sj$, and $B_t(w)=\int_1^w v^{t-1}\,dv$. Use the energy from [LIMITS, criterion C](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/LIMITS.md#a-test-independent-of-the-rate-sum),
$$
 F=\frac{L(x)}b+\alpha L(y)
 +\beta\int_z^y (q-q^p z^d)\frac{dq}{q}
 +\beta s\int_1^zG(q)\frac{dq}{q}.
$$
Its logarithmic $y,z$ derivatives are $y-D$ and $\beta s(G(z)-zB_t(w))$. Substitution, using $y=r w^s$ and $r=z w^t$, yields
$$
 F'=-(1+a/b)Q-\beta E,\qquad
 E=\frac{\alpha(r-1)^2}{D}+G(r)T_s(w)+s[G(r)-G(z)+zB_t(w)]j.
$$
This identity has no restriction on $t$ or on $b/a$.

For $1\le s\le k$ and $0<w\le 2X_0$ we have $0\le T_s(w)\le k^2 (2X_0)^{k-2} j^2/2$. Above one this follows from the second derivative, and below one integrate $s(1-u^{s-1})\le s\max(1,s-1)(1-u)$ from $w$ to one. Also $G\ge-1/(4\alpha)$. The term $zB_t(w)j$ is nonnegative. Since $G$ is nonnegative and increasing on $[1,\infty)$ and negative below one, $[G(r)-G(z)]j$ can be negative only when both $r,z<1$. There $|r-z|\le k|j|$ by $r-z=r(1-w^{-t})$ above $w=1$ and $z-r=z(1-w^t)$ below. Since $G''(u)=2\alpha/D(u)^3$ and $G'(0)=-1/\alpha$, it follows that
$$
 E\ge\alpha(r-1)^2/D-B_k j^2 .
$$

Put $c=2 B_k+1$. Add the lag energy $\beta c L(w)/\gamma$ to $F$. Its derivative is $\beta c j(h-j)\le\beta c(h^2-j^2)/2$. Use
$$
 h^2\le 2X_0Q/\alpha^2+2\beta^2(r-1)^2/(\alpha D).
$$
The total drift is bounded above by
$$
 -(1-4\beta c X_0)Q-\beta(\alpha-2c\beta^2)(r-1)^2/D-\beta j^2/2.
$$
Both parentheses are positive by the choice of $\epsilon_0$. A minimum on $K$ forces $x=r=w=1$, giving the first assertion.

## 3. A uniform bound on the ratio w, including strong saturation

Assume $\beta\ge\epsilon_0$. In this section $c,C$ denote positive constants depending only on $k$ and $\epsilon_0$, which may change between occurrences. Set
$$
 W=\max(2,\max_K w),\quad J=1+\log W,\quad A=a+b,\quad D_z=\alpha+\beta z.
$$
We first allow powers of $W$ in the state bounds. At a minimum of $x$ use $y/D\le w^s/\beta$. At a maximum of $y$ use $D=x$ and $y=rw^s$. At a minimum of $w$ use $w=P$. These give successively
$$
 \min_K x\ge\epsilon_0 W^{-k},\qquad
 M\le X_0 W^k/\epsilon_0,\qquad
 \min_K w\ge c W^{-2k}. \tag{3}
$$
For the first bound use $x=(a+b)/(a+b y/D)$. For the last use $D\le M$.

**Short past at any point where $w\le2$.** Use subscript $u$ for the value $u$ units in the past. Positivity of $P$ and integration of the linear equation for $z^\gamma$ give
$$
 y_u\le y e^u,\qquad
 z_u^\gamma=e^{\gamma u}\left(z^\gamma-\int_0^u \gamma e^{-\gamma v} y_v^\gamma\,dv\right)
 \ge e^{\gamma u}(z^\gamma-\gamma u y^\gamma).
$$
It follows that $w_u\le4$ for $0\le u\le1/4$. On this interval $x'\ge A-Cx$ in forward time with $C=1+4^k/\epsilon_0$. Thus $x\ge c_1 A$ at the current point for $c_1=(1-\exp(-C/4))/C$. For $0\le u\le c_1/2$, $x_u\ge x-Au\ge x/2$ since $x'\le A$. Moreover $z_u\le z e^u$ and $D_u\le e^u D\le e^u 2^k D_z$, since $r=z w^t$. Integrating $(\log w)'=\gamma(P-w)$ over this fixed short interval, the total logarithmic increase is at most $C J$ by (3), whereas $P_u\ge c x/D_z$ and $w_u\le4$. Consequently
$$
 x/D_z\le C J \quad\text{when }w\le2.
$$
At a minimum of $z$ use $w=1$, (3) and $x\ge c_1 A$. This gives
$$
 B:=\min_K D_z\ \ge\ c(A+W^{-k})/J. \tag{4}
$$

**Length of a high excursion.** It suffices to consider $\alpha\le1/8$, since otherwise $W\le 8X_0$ by $w=P$ at its maximum. If $\alpha\le B/2$, (4) gives $\min_K z\ge B/2$, whence $\log(M/\min_K z)\le C J$. If $\alpha>B/2$, we instead have $\log(M/\alpha)\le C J$. Apply the excursion comparison of Section 1 with $q=\alpha/4$. While $V\le2\alpha$ we have $V'\ge3A/4$, so after $4\alpha/A$ units $x\ge V\ge2\alpha$ for the rest of the excursion. While $z\ge\alpha$, $(\log z)'\le-1/(2k)$. After at most $2k\log(M/\alpha)$ units we have $z\le\alpha$, hence $D\le\alpha+\beta\alpha<2\alpha$. As in (2), a minimum cannot occur after both comparisons apply, so
$$
 \min_K z\ge m\ge(\alpha/4)\exp[-4\alpha/A-2k\log(M/\alpha)].
$$
In either case every interval with $w>2$ has length at most $C(J+\alpha/A)$, since $(\log z)'>1$ there.

At any point with $w>2$, go back to its most recent crossing of two. The crossing exists because $z$ stays in a compact positive interval on the complete trajectory. From then on $D_z$ increases, $D\ge D_z$ and $x'\le A$. Thus
$$
 \frac{x}{D}\le\frac{x}{D_z}\le C J+C\frac{A J+\alpha}{B}\le C J^2
$$
by (4) and $\alpha\le B$. At a maximum above two we have $W=P$, giving $W\le C(1+\log W)^2$. This bounds $W$ by a finite constant $W_0$ depending only on $k$. Take $W_0\ge2$. Equation (3) gives a common upper bound $M_0$ for $M$ and a strictly positive lower bound for $x$. The proof allows arbitrary relative sizes of $a,b$ and $\alpha$.

## 4. Small coupling independently of the rate

Retain $\beta\ge\epsilon_0$. We first separate $x$ uniformly from $\alpha$ when $b$ is small. Set $\delta=\epsilon_0 W_0^{-k}/4$. Whenever $y\ge1$, we have $D\ge\alpha+4\delta$ by $r=y/w^s$. At a minimum of $S$ suppose $x\le\alpha+\delta$. Then $y\ge1$ since $S'=0$. As long as $x\le1$, $-x'\le b X_0 W_0^k/\epsilon_0$ by $y/D\le W_0^k/\epsilon_0$. Choose a fixed
$$
 T>(1+4\delta)\log(M_0)/(2\delta).
$$
For sufficiently small $b>0$ this backward growth bound ensures $x_u\le\alpha+2\delta<1$ for $0\le u\le T$, by first contact. While $y_u\ge1$, we have
$$
 \frac{d}{du}\log y_u=1-P_u\ge 2\delta/(1+4\delta)>0.
$$
This keeps $y_u\ge1$ and forces $y_T>M_0$, a contradiction. Thus $\min_K S>\alpha+\delta$ and $x\ge\min_K S-bM_0\ge\alpha+\delta/2$ after further reducing the bound on $b$.

For $y\le\delta/8$, the time to reach $z\le\delta/4$ is at most $2k\log(4M_0/\delta)$. Then $D\le\alpha+\delta/4<x$. As before, this proves a common positive lower bound on $y,z$. All estimates below apply on a common compact positive box, with $x-\alpha\ge\delta/2$. They extend continuously to $\beta=1$ on that box.

**Fast variables at fixed $x$.** Let
$$
 Y=(x-\alpha)/\beta,\quad q=y/Y,\quad v=z/Y,\quad
 \sigma=\beta Y/x,\quad D_f(u)=1-\sigma+\sigma u,\quad R_f=q^p v^d .
$$
Then $P=1/D_f(R_f)$, $w=(q/v)^\gamma$, and $h=P-1$. With $x$ held fixed the pair $y,z$ has equilibrium $Y,Y$. Use the rescaled [fast energy](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/COUPLING.md#the-limiting-equations)
$$
 U_f=\frac{L(q^\gamma)}{\gamma}
 +\sigma\int_1^v\frac{u^d-1}{D_f(u^d)}u^{\gamma-1}\,du .
$$
Here and below a subscript “fixed” means the directional derivative with the $x$ component of the field set to zero. Direct differentiation gives
$$
 -U'_{f,\mathrm{fixed}}=
 \frac{\sigma(R_f-v^d)(q^\gamma-1)}{D_f(R_f) D_f(v^d)}
 +\frac{\sigma(v^d-1)(v^\gamma-1)}{D_f(v^d)}
 \ \ge\ c(v-1)^2 .
$$
The first term is nonnegative, and $\sigma,d,\gamma$ have uniform positive lower bounds. Also
$$
 \left(\frac{L(w)}{\gamma}\right)'=j(h-j)\le C|j||v-1|-j^2 .
$$
Indeed $h=-\sigma(R_f-1)/D_f(R_f)$ and $(R_f-v)j\ge0$ because $R_f=v(q/v)^p$. For a sufficiently small fixed $\tau>0$, $U_\ast=U_f+\tau L(w)/\gamma$ has fixed derivative at most $-c_2\rho^2$, where $\rho^2=(y-Y)^2+(z-Y)^2$ and $c_2>0$. This follows by the square inequality and the mean value bounds comparing $|j|$ to $|q-v|$ on the common positive box. The partial derivative $\partial_x U_\ast$ vanishes on the graph $y=z=Y$. Bounded mixed derivatives on the box enlarged to include this graph give $|\partial_x U_\ast|\le C\rho$.

**Restoring the first equation.** Put $\xi=x-1$ and $l=a+b/\beta$. Then
$$
 x'=-l\xi+b(Y-yP),\qquad |Y-yP|\le C_1\rho .
$$
The bound follows by smoothness and vanishing on the graph. Choose $b\le\epsilon_0$, so $b\le l\le2$. For $H=U_\ast+\kappa\xi^2$ this gives
$$
 H'\le -c_2\rho^2-2\kappa l\xi^2+C C_1 b\rho^2+
 (C l+2\kappa C_1 b)|\xi|\rho .
$$
Bound the last term by $\kappa l\xi^2+[C^2l/(2\kappa)+2\kappa C_1^2 b^2/l]\rho^2$. First choose $\kappa$ large, then take $b_0>0$ small enough for all preceding estimates and strict negativity away from equilibrium. Only $k$ determines these choices. At a minimum of $H$ on $K$ we get the equilibrium. This proves the second alternative of (1), including all $a$ arbitrarily close to zero.

## 5. Strong saturation and the remaining boundary

It remains to treat $b\ge b_0$, $\beta\ge\epsilon_0$. Equation (2) and Section 3 now give a common compact positive box. Suppose the last conclusion in (1) fails for a sequence $\beta\to1$. Pass to converging parameters, allowing $a=0$ at the limit but retaining $b\ge b_0$ and $d\ge\gamma\ge1/k$.

At $\beta=1$ the proof of [COMPACT, Section 4](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/COMPACT.md#4-an-energy-at-the-auxiliary-boundary) still applies at $a=0$. In detail, on a compact positive invariant set let $u=\log x$, $u'=(a+b)/x-a-bw^s$ and $w_\ast(x)^s=((a+b)/x-a)/b$. The right side is positive at a maximum of $x$ by the differential equation, hence throughout the set and along the interval from $x$ to one. Let $\Phi(x,w)=w-1+(a+b)\log(w)/(\gamma x)$. With $u'$ interpreted as the specified function of state, the energy
$$
 L(P)+sL(w)-\frac{u'\log w+b(w^s\log w-w^s/s)}{\gamma}
 -\int_1^x\Phi(v,w_\ast(v))\,\frac{dv}{v}
$$
has derivative
$$
 [\Phi(x,w)-\Phi(x,w_\ast(x))]u'-p h^2-d j^2\le0.
$$
Use $(\log P)'=u'-ph-dj$, $u''=-(a+b)u'/x-b(w^s)'$ and $(\log w)'=\gamma(h-j)$. The two factors in the first product have opposite signs unless $u'=0$. A minimum orbit has $u'=0$ and $w=1$ throughout. Then $h=0$ and $x=y=z=1$. Thus any such set contains the equilibrium.

The limit equilibrium has a common attracting neighborhood for nearby parameters. Indeed the characteristic coefficients are
$$
 c_1=a+b+\gamma+p\beta,\quad c_2=(a+b)\gamma+ap\beta+b+\beta\gamma,
 \quad c_3=\gamma(a\beta+b).
$$
At the limit these are positive and $c_1c_2>c_3$ even for $a=0$ because $b,\gamma>0$. The cubic Hurwitz criterion applies. For the limiting Jacobian $J_0$, the positive definite matrix $\int_0^\infty e^{J_0^\top s}e^{J_0 s}\,ds$ gives a quadratic function with strictly negative derivative off equilibrium on a small common ball, by continuity of the derivative of the field. A small common sublevel is attracting and invariant. Thus each counterexample's limit set avoids this neighborhood. Complete trajectories through those sets have a subsequence converging uniformly on bounded time intervals by the common box and the uniform field bounds. The limit solves the limiting equations by passage through their integral form. Its compact omega-limit set avoids the neighborhood, contradicting the preceding paragraph. This proves the last assertion.

**What remains.** At a fixed positive exponent floor any counterexample must now have $b\ge b_0$ and $\epsilon_0\le\beta\le1-\epsilon_1$. The possible face $a=0$ in the closure of this smaller parameter box is still important. It is outside the problem itself. The argument does not bound the three widths away from zero as $k\to\infty$. No conclusion for the full growth-fragmentation PDE or for clinical disease is inferred.
