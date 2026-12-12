# A tenth-root energy down to coupling 1/20

Use the autonomous hypotheses, coordinates and time scaling of [the main note](NOTE.md), in particular $R_0>1$. The positive equilibrium is Lyapunov stable and attracts every positive forward solution if

$$
 b\ge\frac1{20},\quad a\ge\frac b{b+9/20},\quad
 a+\gamma\le\frac{11}2b,\quad 0\le\beta\le\frac12,\quad
 \frac1{10}\le\gamma\le\frac18,\quad p\ge0. \tag{1}
$$

The simpler upper condition $a\le3b$ suffices since $\gamma\le1/8\le5b/2$.
In particular $b=1/20$ allows $1/10\le a\le3/20$ throughout this exponent interval. This includes $a=1/10$, $\beta=1/2$, $p=0$ and $\gamma=1/10$ together.

This is a written argument with an [exact rational and integer certificate](twentieth.py). It adapts the [root energies](ROOTS.md), [comparison on complete orbits](REGION.md) and [signed-coordinate comparison](CLIP.md) for the autonomous reduction of [Gabriel (2015)](https://doi.org/10.3934/mbe.2015.12.789). The changes are a bound on the tenth root during low excursions, a quadratic correction in the current weight below equilibrium, and a new reference quadratic. All finite decimals are exact.

## Estimates on complete histories

The [earlier theorem](FilterGlobal.lean) allows us to assume $a<1$, $\beta>0$ and $0\le p<1$. The [positive bounds and local stability proof](FILTERS.md) give a compact positive omega-limit set and a complete trajectory through each point of it. All estimates in this section concern such trajectories. Put
$$
 D=1-\beta+\beta y^p z^{1-p},\quad P=x/D,\quad
 N=x+by,\quad Y=y-1,\quad S=1-x-bY,\quad \ell=b(1-a)/a.
$$
We have $a\ge0.1$ and $0<\ell\le0.45$. The equations give
$$
 x'=a+b-(a+by/D)x,\qquad (\log y)'=P-1,\qquad
 (z^\gamma)'=\gamma(y^\gamma-z^\gamma),
$$
$$
 N'=a+b-ax-by,\qquad S'=a(\ell Y-S).
$$

**Upper bound for $z$.** At a maximum of $z$ on the limit set, $y=z$. Write brackets for the average of past values against $\gamma e^{-\gamma s}\,ds$ on $s\ge0$. Then $z^\gamma=\langle y^\gamma\rangle$. Jensen gives $\langle y\rangle\ge z$ and $\langle\log y\rangle\le\log z$. Integration by parts gives $\langle P-1\rangle=\gamma(\log y-\langle\log y\rangle)\ge0$, so $\langle x\rangle\ge1-\beta$. A second integration by parts gives
$$
 a+b=\gamma N+(a-\gamma)\langle x\rangle+b(1-\gamma)\langle y\rangle
 \ge bz+(a-\gamma)\langle x\rangle.
$$
For $a\ge\gamma$ this gives $z\le1+(a+\gamma)/(2b)\le15/4$. For $a<\gamma$ use $x\le1+b/a$ from its maximum to get $z\le\gamma(1/a+1/b)\le15/4$.

**Entrance bound for $x$.** At any present $y\le1/5$, the past value at lag $s$ is at most $ye^s$ by $(\log y)'\ge-1$. Since $D\ge1/2$, variation of constants gives
$$
 x\ge X(a,b)=(a+b)\int_0^\infty e^{-as-2by(e^s-1)}\,ds .
$$
As in the earlier comparison, integrating the derivative of the kernel gives
$$
 X(a,b)-1=b\int_0^\infty e^{-as-2by(e^s-1)}(1-2ye^s)\,ds.
$$
The signed term changes from positive to negative at $s_0=\log(1/(2y))$. Replacing the decreasing factor $e^{-(a-0.1)s}$ by its value at $s_0$ lowers the integral. Thus $X(a,b)\ge\min(1,X(0.1,b))$.

At $a=0.1$ put $u=(a+b)s$. The derivative of the cost $as+2by(e^s-1)$ in $b$ at fixed $u$ is
$$
 \frac a{a+b}\left[-s+2y\left(e^s-1+\frac ba(e^s-1-se^s)\right)\right].
$$
Here $e^s-1-se^s\le0$ and $b/a\ge1/2$. The parenthesis is at most $[3(e^s-1)-se^s]/2\le 5s/2$, since $(2-s)e^s\le e<5$. This proves $X(0.1,b)\ge X(0.1,0.05)$. Applying Jensen on five successive unit intervals gives
$$
 X(0.1,0.05)\ge0.15\sum_{j=0}^4\exp[-0.1(j+1/2)-0.02(e^{j+1}-e^j-1)]>0.42 .
$$
The checker uses $2.718<e<2.719$ from nine Taylor terms beyond the constant and a geometric tail, and $e^{-u}\ge(1-u/200)^{200}$ for $0\le u<200$.

**Lower bound for the two tenth roots.** Consider an excursion $y\le0.2$ and put $V=N-0.2b\le x$. Then $V'\ge a(1-V)+0.8b$. If the excursion extended indefinitely into the past, boundedness would give $V\ge1+0.8b/a$ and the filter would give $z\le0.2$ throughout. Then $D\le1$ and $\log y$ would have uniformly positive derivative there, contradicting the compact positive lower bound.

At entrance $V=x>0.42$. While $V\le1$ its derivative is at least $0.1(1.4-V)$, and it cannot cross 1 downward. At elapsed time $s$,
$$
 x\ge X_*(s)=\min(1,1.4-0.98 e^{-s/10}).
$$
When $z\ge0.2$, put $v=z^{1/10}$. Since $\gamma\ge1/10$,
$$
 v'=\tfrac1{10}v((y/z)^\gamma-1)\le\tfrac1{10}(0.2^{1/10}-v).
$$
At $z=0.2$ the vector field points weakly down. The comparison applies until that boundary and the solution cannot cross upward, so
$$
 v\le0.852+0.29e^{-s/10},
 \qquad D\le D_*(s)=\max(1,[1+(0.852+0.29e^{-s/10})^{10}]/2).
$$
Indeed $0.852^{10}>0.2$, $1.142^{10}>15/4$, and $y^p z^{1-p}\le\max(y,z)$.

The nonnegative function $1-X_*/D_*$ is nonincreasing and zero from time 10. Replacing each exponential $e^{-u}$ by the upper bound $1/\sum_{j=0}^5 u^j/j!$ and rounding each summand upward to a millionth gives
$$
 \int_0^\infty (1-X_*/D_*)\,ds
 \le\tfrac1{10}\sum_{j=0}^{99}(1-X_*(j/10)/D_*(j/10))
 \le3.40927<3.41 .
$$
Consequently $y\ge0.2e^{-3.41}>0.6^{10}$, with the last comparison checked using $(1-3.41/100)^{100}$. The complete filter gives the same floor for $z$.

## The energy and drift

Set
$$
 t=y^{1/10},\quad v=z^{1/10},\quad k=10\gamma,\quad
 e(z)=1-\beta+\beta z^{1-p},\quad w=(2e(z)-1)^{1/10}.
$$
Here $1\le k\le5/4$, $w$ lies between $v$ and 1, and $w=1$ forces $z=1$. In particular $t,w\ge0.6$. Write $e=e(z)$ and put
$$
 g(t)=\begin{cases}
 0.9(t^{10}-1)+0.1(t-1)-2.5(t-1)^2,&t\le1,\\
 0.46(t^{10}-1)+0.54(t-1),&t>1 ,
 \end{cases}\qquad
 A(z)=\begin{cases}3.52/k,&z\le1,\\5.4,&z>1.\end{cases}
$$
Use
$$
 \mathcal U=\int_1^y g(s^{1/10})\frac{ds}{s}
 +\frac{0.8S^2}{2a\ell}
 +\int_1^z(1-1/e(s))A(s)s^{-9/10}\,ds .
$$
Both integrands are continuous at one. Differentiation gives
$$
 -\mathcal U'=g(t)(1-x/D)+0.8(S^2/\ell-SY)
 -(1-1/e)A(z)v[(t/v)^k-1].
$$
Since $g$ has the sign of $Y$ and $D-e=\beta z^{1-p}(y^p-1)$, replacing $D$ by $e$ lowers or preserves the loss. Set $K=3.52$ at $w\le1$ and $K=5.4$ otherwise, and put
$$
 J=t-w \quad\text{except for }t\ge w\ge1,\qquad
 J=(t-w)(1+t/(4w))\quad\text{there}.
$$
When $v<1$, convexity gives $v[(t/v)^k-1]/k\ge t-v\ge t-w$, as needed since $1-1/e<0$. When $v>1$ and $t\le v$, $v[(t/v)^k-1]\le t-v\le t-w\le J$. When $t\ge v>1$, concavity yields $u^{k-1}\le1+(u-1)/4$ for $u=t/v\ge1$. Hence
$$
 v[(t/v)^k-1]\le(t-v)(1+t/(4v))\le(t-w)(1+t/(4w)).
$$
The delayed term vanishes for $w=1$. Finally put $x_0=1-0.05Y-S$. We have $g(t)(x_0-x)=(b-0.05)g(t)Y\ge0$ and $\ell\le0.45$, so
$$
 -\mathcal U'\ge Q=g(t)(1-x_0/e)+0.8(S^2/0.45-SY)-(1-1/e)KJ .
$$

## Exact sign certificate

Put $F=S/0.45$, $H=w^{10}-1$, $G=100g(t)$ and $J=J_0/D_0$ with $D_0=4w$ in the stronger sector and $D_0=1$ otherwise. Then
$$
 2000eQ=A_0F^2+B_0F+C_0/D_0,
$$
$$
 A_0=360(H+2),\quad B_0=9G-A_0Y,\qquad
 C_0=D_0G(Y+10H)-10(100K)H J_0 .
$$
A sufficient test is $4A_0C_0-D_0B_0^2>0$. At $t\ge1$ we have $x_0\ge x>0$ and hence $9F\le M=20-Y$. In these charts the checker may instead verify both
$$
 -(2A_0M+9B_0)>0,\qquad
 D_0(A_0M^2+9B_0M)+81C_0>0 .
$$
The quadratic is then decreasing up to a positive endpoint value.

The [checker](twentieth.py) uses the six charts and integer Bernstein method of [the root calculation](ROOTS.md), with each bounded radius now ending at $2/5$. The radial lower endpoint zero is excluded and the angular lower endpoint zero is included. Every finite upper endpoint is included. The omitted line $t=1,w\ge1$ gives a positive square and a nonnegative drift term, vanishing together only when $S=0,w=1$. At $w=1$ either drift convention is valid. The [recorded output](twentieth.txt) has 82 discriminant leaves and 48 endpoint leaves, with maximum depth 13.

A point minimizing $\mathcal U$ on the compact limit set must have $t=w=1$ and $S=0$, hence $x=y=z=1$. Otherwise its forward orbit immediately decreases $\mathcal U$. Local asymptotic stability from [the positive-orbit argument](FILTERS.md) gives convergence of the original trajectory and Lyapunov stability. This is a sufficient condition for the autonomous equations. OpenAI Codex agents developed and separately checked the argument. No Lean verification, external review or novelty is claimed.
