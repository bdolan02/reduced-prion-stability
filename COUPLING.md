# Compactness at small coupling

Fix $a>0$, $0<\alpha<1$, $\beta=1-\alpha$ and $0<\gamma_*\le1$. In the normalized autonomous ODE there exists $b_*>0$ such that the equilibrium is globally asymptotically stable for all $0<b<b_*$, all $0\le p\le1$ and all $\gamma_*\le\gamma\le1$. The cutoff may depend on $a,\alpha,\gamma_*$. This concerns a different boundary from [the small-$\gamma$ argument](SLOW.md).

## Uniform interior bounds for complete trajectories

Use the compact positive omega-limit sets $K$ of [the earlier filter argument](FILTERS.md). For $0<b\le1$, put $R=(1+1/a)/\alpha$. At a maximum of $x$ on $K$, $x'=0$ gives $x\le1+b/a$. Thus $(\log y)'\le R-1$. Put the maximum $M$ of $y$ on $K$ at time zero on a complete trajectory. Then

$$
y(-u)\ge M e^{-(R-1)u},\qquad
z(0)^\gamma=\int_0^\infty\gamma e^{-\gamma u}y(-u)^\gamma\,du
\ge M^\gamma/R.
$$

Since $x(0)=D(y(0),z(0))$,

$$
 M R^{-1/\gamma_*}\le M R^{-(1-p)/\gamma}\le r(0)
 \le1+b/(a\beta).
$$

Thus $y,z\le B=(1+1/(a\beta))R^{1/\gamma_*}$, the latter also following at a maximum of $z$. At the minimum of $x$ we have $x\ge a/(a+bB/\alpha)$. This also gives $x\to1$ uniformly on $K$ as $b\to0$.

Fix $0<e<1/4$ and $D_*=1-\beta(1-2e)<1$. For all sufficiently small $b$, $x>D_*$ everywhere on $K$. While $y\le e$ and $z\ge2e$, $(\log z)'\le2^{-\gamma_*}-1<0$. A common time $T>\log(B/(2e))/(1-2^{-\gamma_*})$ therefore forces $z\le2e$ if $y\le e$ during that interval. At a minimum of $y$ this cannot have occurred on the preceding interval since then $D\le D_*<x$. The estimate $(\log y)'\ge-1$ gives $\min_K y\ge e\exp(-T)$, and the minimum of $z$ obeys the same bound.

## The limiting equations

Take any sequence $b_n\downarrow0$, $p_n\to p\in[0,1]$ and $\gamma_n\to\gamma\in[\gamma_*,1]$. The complete trajectories through arbitrary points of their sets $K_n$ have convergent subsequences on every bounded time interval by the common compact box, uniform derivative bounds, diagonal extraction and the integral form of the ODE. Any such limit is a full interior trajectory with compact closure, $x=1$, $b=0$ and

$$
 (\log y)'=-\beta(r-1)/D,\qquad
 z^{\gamma-1}z'=y^\gamma-z^\gamma .
$$

Set $G(t)=t^\gamma-1$, $r_1=z^{1-p}$, $D_1=\alpha+\beta r_1$. The energy obtained by removing the filter primitive in [the rescaled argument](NOTE.md) is

$$
 U=\int_1^y G(q)\frac{dq}{q}
 +\beta\int_1^z\frac{q^{1-p}-1}{\alpha+\beta q^{1-p}}q^{\gamma-1}\,dq .
$$

For $p<1$ this is nonnegative with unique zero at $y=z=1$. Its derivative is

$$
 -D U'/\beta=(r-r_1)G(y)/D_1+(D/D_1)(r_1-1)G(z)\ge0.
$$

The second summand forces $z=1$ on any orbit of constant energy, and then $z'=0$ forces $y=1$. This includes $p=0$, where $r=r_1=z$ and $-D U'/\beta=(z-1)(z^\gamma-1)$ gives precisely that condition on $z$. On the compact closure of the limiting full trajectory every point admits a full trajectory in the closure by the same extraction applied to time translates. A maximum of $U$ there has constant energy on its negative-time semiorbit, forcing the maximum to be zero.

At $p=1$ the scalar equation $(\log y)'=-\beta(y-1)/D$ gives $y=1$ on any interior complete trajectory with compact closure, by taking extrema on the closure. Then $(z^\gamma)'=\gamma(1-z^\gamma)$ forces $z=1$ throughout since any nonzero deviation grows without bound in negative time. Thus every subsequential limit is the equilibrium. If some points of $K_n$ remained a fixed positive distance from it, choosing these as the time-zero points would contradict this conclusion. Therefore $\sup_{u\in K_n}\|u-(1,1,1)\|\to0$.

## Uniform local stability along the sequence

The limiting Jacobian at $b=0$ is Hurwitz. Its characteristic polynomial is

$$
 (s+a)\left(s^2+(\gamma+p\beta)s+\gamma\beta\right).
$$

For this limiting matrix $J$ set $Q=\int_0^\infty e^{J^{\mathsf T} t}e^{Jt}\,dt$. It is positive definite and $J^{\mathsf T} Q+QJ=-I$. In centered coordinates $u=(x-1,y-1,z-1)$, continuity of the field and its state derivative in all parameters gives $(u^{\mathsf T} Q u)'\le-\|u\|^2/2$ on a common ball for all large $n$. A fixed small sublevel inside that ball is attractive and Lyapunov stable. The sets $K_n$ eventually lie in this neighborhood, so each original orbit eventually enters it and converges. If the claimed uniform $b_*$ did not exist, a sequence of counterexamples with $b_n\to0$ would have such convergent subsequences of $p_n,\gamma_n$, a contradiction.

This proof provides no uniform threshold if $\gamma_*\downarrow0$ or $\alpha$ approaches a boundary.
