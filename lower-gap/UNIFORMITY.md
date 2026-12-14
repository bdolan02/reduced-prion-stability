# How the best convergence multiplier depends on the initial set

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

Use the [same autonomous equations and fixed parameters](EXTENSION.md) with $0<\gamma\le1/1250$. All times in this note are original times. The [sharp exponent](RATE.md) satisfies $\rho(\gamma)=257\gamma+O(\gamma^2)$ as $\gamma\downarrow0$. Even allowing the rate to decrease in this way, estimates in the original variables $(V,W,Q)$ need care.

For a compact set $K\subset(0,\infty)^3$ containing at least one point different from the equilibrium $e=(V_*,1,Q_*)$, let
$$
 C_K(\gamma)=\sup_{\xi\in K\setminus\{e\},\ t\ge0}
 \frac{e^{\rho(\gamma)t}\|\phi_\gamma(t,\xi)-e\|_2}{\|\xi-e\|_2}.
$$
This is finite at every fixed parameter by the rate theorem. Put $w=\max_{\xi\in K} W_0$, where $\xi=(V_0,W_0,Q_0)$.

**Theorem.** As $\gamma\downarrow0$ the following alternatives are exhaustive.

1. If $W_0=1$ throughout $K$, then $1\le C_K(\gamma)=O_K(1)$.
2. If $w\le1$ and some point has $W_0<1$, then $C_K(\gamma)$ is bounded above and below by positive constants depending on $K$ times $\gamma^{-257}$.
3. If $w>1$, put $s_*=1-1/w$ and $c_*=\log w-s_*>0$. Then
$$
 \lim_{\gamma\downarrow0} e^{-c_*/\gamma} C_K(\gamma)
 = e^{257s_*}
   \max_{\xi\in K,\ W_0=w}\frac{Q_0}{\|\xi-e\|_2}.
 \tag{1}
$$

In particular a single compact-set multiplier works down to arbitrarily small **positive** exponents precisely for compact sets contained in $W_0=1$. The degenerate set $\{e\}$ satisfies every estimate trivially. The word “best” refers to the multiplier at the specified rate, in the specified norm. This result concerns a singular coordinate change in an abstract system of ODEs.

## 1. Uniform local control in regular coordinates

Use the chart in the earlier [energy proof](../periodic-fold/ENERGY.md). Here $x=V/V_*$, $z=Q/Q_*$, $y=W^{1/\gamma}z$, $u=\log y$, $v=\log z$, $a=1/16384$, $b=a/513$, $\beta=256/513$, $\alpha=1-\beta$, $D(v)=\alpha+\beta e^v$, and $X=1+b/a$. Thus
$$
 x'=a+b-ax-b e^u x/D(v),\qquad u'=x/D(v)-1,\qquad
 v'=e^{\gamma(u-v)}-1. \tag{2}
$$
The inverse uses $W=e^{\gamma(u-v)}$. In this chart the field is smooth up to $\gamma=0$. Write $p=(x-1,u,v)$, and let $N_\gamma(p)$ be its nonlinear remainder after subtraction of the linear part. On a fixed small ball, uniformly for small positive $\gamma$, $\|N_\gamma\|\le C\|p\|^2$ and the last component is $O(\gamma^2\|p\|^2)$.

The slow real eigenvalue is $-\rho(\gamma)$ for small $\gamma$. Its spectral projection $\Pi_\gamma$ varies smoothly at zero, since all three eigenvalues stay simple there. At zero the range of the linearization is the plane of zero last component. Explicitly, $\Pi_0(p)=v(\beta,-256,1)$. Hence $\|\Pi_\gamma N_\gamma(p)\|\le C\gamma\|p\|^2$. The other two modes have real parts at most $-\kappa<0$, with $\rho<\kappa/2$ for all sufficiently small $\gamma$. Their projections are bounded as well. For $U(t)=\sup_{0\le s\le t}e^{\rho s}\|p(s)\|$, variation of constants yields
$$
 U(t)\le B\|p(0)\|+
 C\left(\frac{\gamma}{\rho}+\frac1{\kappa-\rho}\right)U(t)^2.
$$
For the first convolution integrate $\gamma e^{-\rho s}$ and for the second integrate $e^{-(\kappa-\rho)(t-s)}e^{-\rho s}$. The coefficient stays bounded. A first-contact argument at $2B\|p(0)\|$ proves the exact exponential estimate on a fixed ball with a uniform multiplier. The inverse chart is uniformly Lipschitz there. In particular for $d=\|\xi-e\|_2\le c\gamma$, with some fixed small $c>0$, the original ratio in the definition of $C_K$ is at most $C/\gamma$, since the initial chart distance is at most $Cd/\gamma$. For $W_0=1$ the initial chart distance near equilibrium is at most $Cd$.

## 2. From normalized compact sets to the local ball

We prove a uniform bound on the **entry time** into that ball from any fixed compact set in the chart $(x,u,v)$, with $x>0$. Constants throughout may depend on the chosen compact set, and never on sufficiently small $\gamma$. The bound is $O(1/\gamma)$.

Indeed $S=x+by$ satisfies $S'+S=a+b+(1-a)x$. With $\bar x\ge\max(X,x(0))$ we have $x\le\bar x$ by comparison, hence $S'+S\le\bar x$. Also $u',v'\ge-1$ and $(z^\gamma)'=\gamma(y^\gamma-z^\gamma)$. Thus $x,y,z$ are bounded above for these starts. After a bounded time
$$
 x\le X+.0001,\qquad u\le16.
 \tag{3}
$$
Use $x(t)\le X+(x(0)-X)_+e^{-at}$ and the linear inequality for $S$ with successively smaller excess over $X$ in the bound for $x$. Here $(X+.0001)/b<e^{16}$.

While $v\ge.02$ after (3), $u'\le-\delta_0$ for a fixed $\delta_0>0$, since $D(.02)>X+.0001$. At elapsed time $\tau$ on such a segment,
$$
 v'\le\exp(\gamma(16-\delta_0\tau))-1 .
$$
Consequently $v$ reaches $.02$ or below in time $O(1/\sqrt\gamma)$ if initially above. To see this, after $32/\delta_0$ and up to $L/\sqrt\gamma$ the upper bound is at most $-\gamma\delta_0\tau/4$ for fixed $L$ and sufficiently small $\gamma$. Its integrated drop exceeds the fixed initial excess for sufficiently large $L$. On any subsequent excursion above $.02$ the rise is at most $(16/\delta_0)(e^{16\gamma}-1)<.02$, since $u$ then becomes nonpositive. Thus at a time $t_1=O(1/\sqrt\gamma)$ and thereafter $v\le.04$. At $t_1$ also $u\ge-C/\sqrt\gamma$ and $v\ge-C$. The latter follows by integrating $v'\ge\gamma(u-v)$ with $u(t)\ge u(0)-t$.

We now use the earlier [energy identity and pointwise estimates, Sections 3–6](../periodic-fold/ENERGY.md). All bounds there use only $u\le16$, $v\le.068$ and $0<\gamma\le 1/131328$ after the chart and constants are fixed. In particular there is a constant $c_0>0$ independent of small $\gamma$ such that
$$
 -\mathcal E'\ge c_0 \big[u(e^u-1)+v(e^v-1)\big]. \tag{4}
$$
Indeed the earlier coefficient $K$ is $513D\ge513\alpha$ and $C$ there is $\beta(e^v-1)$. At $t_1$, $|\mathcal E|\le C/\gamma$. In the notation of that proof, $B,r$ are $O(1+\gamma^{-1/2})$. For $s$ between $u$ and $v$, $q_s=O(\gamma(1+|s|))$ and $R(s)=O(1+|s|)$, so $F_s$ is bounded. The remaining integral has bounded length and integrand $O(1+1/\gamma)$. This accounts for all terms. For each fixed $\gamma$ the energy tends to zero by the earlier small-exponent theorem. Integrating (4) therefore bounds the integral of its nonnegative bracket from $t_1$ to infinity by $C/\gamma$.

Among the first $\lceil L/\gamma\rceil$ unit intervals after $t_1$, one has integral at most $C/L$. On its middle half, $|u|,|v|$ are arbitrarily small for sufficiently large fixed $L$. Indeed each derivative is at least $-1$. A positive value at least $\epsilon$ persists above $\epsilon/2$ for length $\min(1/4,\epsilon/2)$ forwards and a negative value at most $-\epsilon$ persists below $-\epsilon/2$ for that length backwards. Either gives a strictly positive lower bound on the integral. The mean value theorem on the middle half now gives a point with $|u'|\le4\epsilon$ and thus $x=D(v)(1+u')$ close to 1. This proves the claimed entry. It uses the previous small-exponent theorem alone for the asymptotic limit.

## 3. Entering from a fixed compact set of original states

Return to $\xi\in K$. Write $s=\gamma t$ and $w_0=W_0$. The inequalities $y'\ge-y$ and $S'+S\le\bar x$ give
$$
 z_0 w_0^{1/\gamma}e^{-t}\le y(t)\le z_0 w_0^{1/\gamma}e^{-t}+\bar x/b,
 \qquad z_0=Q_0/Q_*.
 \tag{5}
$$
There are uniform upper bounds on $x,W$ by comparison in (2) and $W'=\gamma W(x/D-W)$. For the remaining variable integrate the filter for $z^\gamma$. For $C\ge z_0+\bar x/b$, (5) yields
$$
 z_0^\gamma e^{-s}(1+w_0s)\ \le\ z(t)^\gamma\
 \le C^\gamma R_{w_0}(s),\qquad
 R_{w_0}(s)=e^{-s}\left(1+\int_0^s\max(w_0,e^r)\,dr\right).
 \tag{6}
$$
All constants in these bounds can be chosen for the entire compact set. If $w_0\le1$ then $R_{w_0}=1$. If $w_0>1$ then
$$
 R_{w_0}(s)=
 \begin{cases}
 (1+w_0 s)e^{-s},&0\le s\le\log w_0,\\
 1+(1+w_0\log w_0-w_0)e^{-s},&s\ge\log w_0.
 \end{cases}
$$

There exists an entry into the ball of Section 1 by a time $T$ satisfying
$$
 \gamma T\le C+\log(1/\gamma).
 \tag{7}
$$
The coefficient 1 on the logarithm matters. To prove this, first take time $O(1/\gamma)$ to ensure (3). After a fixed time when $x\le X+.00005$ permanently, restart the comparison for (5) with $\bar x=X+.00005$. The earlier estimate at restart gives $y\le C\exp(C/\gamma)$, so its decaying term falls below $.00005/b$ within $O(1/\gamma)$. By (6), $v\le C/\gamma$. The argument following (3) now needs at most another $O(1/\gamma)$ for $v\le.04$ permanently. Indeed after a time $(16+1/\gamma)/\delta_0$ above $.02$ we have $v'\le e^{-1}-1$. At this stage $u,v\ge-C/\gamma$ by their derivative bounds and the initial compact set.

Let $A=\log4$. On an interval with $u\le-A$ we have
$$
 x'\ge a+b-(a+b/2)x.
$$
Consequently $x\ge1$ after a fixed waiting time $T_0$, and remains so during the interval. If also $v\le-\log2$, this gives $u'\ge1/D(-\log2)-1>0$. Choose $L>A+T_0+2$. If $v\ge-L$ while $u\le-L-1$, then $v'\le e^{-\gamma}-1\le-\gamma/2$. In time $O(1/\gamma)$ either the state reaches a bounded range of $u,v$ or $v\le-L$ with $u,v\ge-C/\gamma$.

In the latter case, while $v\le-L$ any initial $u<-A$ must reach $-A$ in $O(1/\gamma)$, unless $v$ first crosses upwards through $-L$. At such an upward contact $u\ge v=-L$ and we already have bounded coordinates. Once $u\ge-A$, every later excursion below $-A$ while $v\le-L$ has $u\ge-A-T_0$ by the same waiting argument. Hence $v'\ge\gamma(-A-T_0-v)$ there. From $v\ge-C/\gamma$ the time needed for $v$ to reach $-L$ is at most $\gamma^{-1}(\log(1/\gamma)+C)$. We have reached bounded $u,v$. At these times $x$ can be bounded below by a positive constant because $u\le16$, $D\ge\alpha$ and the positive source in (2) gives such a bound after one time unit. One may include this unit at the start once (3) holds. Section 2 now gives (7).

For $w_0\le1$ we need the sharper version
$$
 \gamma T\le C+\log(1+d/\gamma),\qquad d=\|\xi-e\|_2.
 \tag{8}
$$
For $d$ bounded away from zero this follows from (7). For $d$ sufficiently small we have $v(0)\le.0005$ and $-C d/\gamma\le u(0)\le v(0)$. If $u(0)\ge-A$, we start in a normalized compact set. Otherwise $v\le.0005$ persists while $u\le-A$. Since $(a+b)/(a+b/2)>D(.0005)$, the waiting argument gives $u'$ bounded below by a fixed positive constant after a fixed time. At the first $u=-A$, reached in $O(1+d/\gamma)$, one has $v\ge-C(1+d/\gamma)$. If $v<-L$ use the last comparison of the preceding paragraph with this improved starting bound. Otherwise the state is already in a bounded range. The upper bounds on $x,y$ are uniform here by (5), and $x$ stays uniformly positive by comparison, so Section 2 gives (8).

## 4. Sharpness in the original variables

For $w_0\le1$, (6) gives a uniform bound on the state. If $w_0=1$ then $u(0)=v(0)$, so Section 2 gives entry in $O(1/\gamma)$ time and $e^{\rho T}$ stays bounded. For starts near $e$ use Section 1 directly with the chart distance $O(d)$. For all other such starts $d$ is bounded away from zero. The uniform bound before entry and the local estimate afterwards prove the first alternative.

For $w_0\le1$ with $d\ge c\gamma$, (8) and $\rho/\gamma<257$ give
$$
 \frac{e^{\rho T}}d \le \frac{C(1+d/\gamma)^{257}}d\le C_K'\gamma^{-257}.
$$
This controls the ratio up to entry by boundedness, and after entry by Section 1. For $d<c\gamma$ the bound $C/\gamma$ from Section 1 suffices.

To see that this power is necessary, fix any initial state with $w_0<1$. Then $u(0)=\log z_0-\lambda/\gamma$ with $\lambda=-\log w_0>0$. We have $u'\le C$ and $v'\ge-1$. Thus at all times up to $t_0=\epsilon/\gamma$ for sufficiently small fixed $\epsilon>0$, $\gamma(u-v)\le-\lambda/2$. Hence $v'\le e^{-\lambda/2}-1<0$ on this interval and $z(t_0)^\gamma\le1-c_1$ for some $c_1>0$ and small $\gamma$. The filter and (5) give, for a constant $C_1\ge1$,
$$
 z(t)^\gamma\le C_1^\gamma-c_1 e^{-\gamma(t-t_0)}\qquad(t\ge t_0).
$$
Choose a fixed $L_1$ so large that $c_1 e^{L_1}>\log(2C_1)+1$. At $t=t_0+\gamma^{-1}(\log(1/\gamma)-L_1)$ the bound is below $2^{-\gamma}$ for small $\gamma$. Thus $Q(t)\le Q_*/2$, while $e^{\rho t}$ is bounded below by a positive constant times $\gamma^{-257}$. This proves the second alternative.

Finally suppose $w>1$. For all $w_0$ in the compact range and $s\ge0$, $\log R_{w_0}(s)\le c_*$, with equality exactly at $(w,s_*)$. This follows by differentiation in (6), the strict increase of $\log w-1+1/w$ for $w>1$ and $0<s_*<\log w$. The functions $R_{w_0}$ tend uniformly to 1 as $s\to\infty$. Thus outside any fixed neighborhood of this pair there is a strict uniform gap in the logarithm.

For $d<c\gamma$ the local bound again suffices. Otherwise (7) gives $e^{\rho T}/d\le C\gamma^{-258}$. After entry, the local estimate bounds the ratio by a constant times this quantity. Before entry, (6) and boundedness of $V,W$ show that the contribution from outside the neighborhood tends to zero after multiplying by $e^{-c_*/\gamma}$, even with this polynomial factor.

In a sufficiently small fixed neighborhood of the maximizing pair we have $s\le\log w_0-c_2$ for some $c_2>0$ and $d$ bounded below. Over the entire interval up to this $s$, the additive term in (5) is at most $O(e^{-c_2/\gamma})$ times the lower bound, since $z_0$ has a positive minimum. Raise to the power $\gamma$, integrate the filter and take the power $1/\gamma$. This gives the uniform estimate
$$
 Q(t)=Q_0\big[(1+w_0s)e^{-s}\big]^{1/\gamma}
          \big(1+O(e^{-c_2/\gamma})\big).
$$
Indeed an upper relative factor $1+\epsilon$ in (5) becomes at most $(1+\epsilon)^\gamma$ in the integrated filter, including its initial term. Here $e^{\rho t}\to e^{257s}$ uniformly for bounded $s$. The bounded components and the subtraction of the equilibrium have vanishing effect after scaling. Bounding the exponential factor by $e^{c_*/\gamma}$ and shrinking the neighborhood gives the upper limit in (1) by compactness. Taking any maximizing initial state in (1) and $t=s_*/\gamma$ gives the reverse bound.

The estimates for small $\gamma$ use only the earlier energy theorem and elementary comparisons. Extending the finite-multiplier statement to the whole stated interval uses the [joined stability theorem](EXTENSION.md). No extension of the original field to $\gamma=0$ is assumed.
