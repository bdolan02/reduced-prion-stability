# A variable coefficient in the shifted average

**Theorem.** In the [normalized autonomous problem](https://github.com/bdolan02/reduced-prion-stability/blob/ab4bf3c7f1c0f1664cbab15b8bbef7f66694d20b/NOTE.md) from [Pierre Gabriel (2015)](https://arxiv.org/abs/1406.1807) with $R_0>1$, the positive equilibrium is Lyapunov stable and attracts every positive solution if
$$
 p=0,\qquad 0<a\le b,\qquad a\le1/14,\qquad 0<\gamma\le a/16,\qquad 0<\beta<1.
$$
This includes the simultaneous test $a=b$, $\gamma=b/200$, $\beta=1/2$ and both sides of $\beta=1/2$. The idea of shifting the average is from the [companion proof](../analysis/SHIFT.md). Here shifting by $D$ and using a multiple of $D$ in the logarithmic term leaves a strictly positive quadratic coefficient even when $D$ is very small.

## 1. Bounds on a compact positive limit set

Work on the compact positive omega-limit set of a forward solution, using the [positive orbit and local stability facts](https://github.com/bdolan02/reduced-prion-stability/blob/ab4bf3c7f1c0f1664cbab15b8bbef7f66694d20b/FILTERS.md). Every point has a complete trajectory there. Use
$$
 \lambda=a/b\le1,\quad c=\gamma/b\le\lambda/16,\quad
 \alpha=1-\beta,\quad d=\beta z,\quad D=\alpha+d,\quad P=x/D,\quad S=x+by,\quad
 u=\log y,\quad v=\log z,\quad w=u-v,\quad q=(e^{cbw}-1)/b .
$$
In forward time
$$
 x'=b(1+\lambda-\lambda x-yP),\quad
 u'=P-1,\quad v'=bq,\quad S'=b(1+\lambda-\lambda x-y).
$$
Since $S'\le b(1+\lambda-\lambda S)$, we have $S\le1+1/\lambda$ and $y\le (1+\lambda)/a\le2/a$. Thus $au\le a\log(2/a)\le .25$. On $z\ge1$, $x\ge P$ and concavity gives $z'\le cb(y-z)$. Hence
$$
 (z+c S+ca u)'\le cb(1-z).
$$
At a maximum $Z>1$ of $z$, $y=Z$. Integrate this inequality from the last crossing of one. If $z\ge1$ throughout the past, the same argument applies along a sequence tending to the infinite past with $z\to1$, since boundedness forces the integral of $z-1$ to be finite. It follows that
$$
 Z\le 1+c(1+1/\lambda)+ca\log(2/a)\le1+2.25/16<1.15 .
$$
In particular $D\le1.15$ and $av\le .25$.

To bound a minimum of $y$ below $1/4$, use forward time $\tau$ scaled by $a$, starting at entry at $y=1/4$. On this excursion
$$
 \frac{dS}{d\tau}\ge1+\frac{3}{4\lambda}-S,\qquad
 x\ge\left(1+\frac{3}{4\lambda}\right)(1-e^{-\tau})-\frac a{4\lambda}.
$$
The right side is nonnegative at $.03$ since $3(1-e^{-.03})\ge a$. Its asymptote is at least $1.73$, so for $\tau\ge .03$ we have $x\ge1.73(1-e^{-(\tau-.03)})$. An excursion extending indefinitely into the past is impossible by the same comparison from arbitrarily early times, since it would force $P>1$ by a uniform margin. Integrating the positive part of $1-P$ therefore yields
$$
 -au\le a\log4+.03+\int_0^\infty \left(1-\frac{1.73(1-e^{-s})}{1.15}\right)_+ ds
 \le .10+.03+1-\frac{.58}{1.15}\log(1.73/.58)<.63 .
$$
At a minimum of $z$ we have $y=z$. This proves
$$
 -.63\le au,av\le .25,\qquad |cbw|\le .08,\qquad
 |q|\le .068\lambda |w|,\qquad |q/c-w|\le .034 a w^2 . \tag{1}
$$
The last inequalities use $e^{.08}/16<.068$ and the exponential remainder. The same estimates hold with $u$ replaced by any $s$ between $v$ and $u$.

## 2. The shifted energy

Define
$$
 Y=y-1,\quad C=D-1=\beta(z-1),\quad G=Y+\lambda C,\quad
 K=\lambda D/2,\quad B=G+K u,\quad R=1-a(1+u/2),\quad r=D-x-bB .
$$
Then $u'=-(r+bB)/D$ and
$$
 r'=b[H-\lambda r-K u'],\qquad H=G-a B+R d q .
$$
Indeed $B_u=y+K$, $B_v=\lambda d(1+u/2)$, and $x'=b[-G+\lambda(r+bB)-y u']$.

Choose $W(u,v)$ with
$$
 W_u=F=D H+b K B=D[G-a B/2+R d q],\qquad
 W_v(v,v)=d R(v) B(v,v)+\lambda K C/c .
$$
Here $W_v(v,v)$ is the partial derivative evaluated on the diagonal. An explicit construction is $\int_v^u F(s,v)\,ds$ plus an antiderivative in $v$ of $F(v,v)+W_v(v,v)$. The energy $\mathcal E=r^2/(2b)+W$ satisfies
$$
 -\mathcal E'/b=\lambda r^2/(2b)+B G-a B^2/2+q(R d B-W_v).
$$
With $T=uY+\lambda C v\ge0$, direct substitution gives
$$
 \boxed{\displaystyle
 -\mathcal E'/b=\frac{\lambda r^2}{2b}+G^2+K T
 -\frac a2 B^2-\lambda K C(q/c-w)
 -d q\int_v^u L(s,v)\,ds.} \tag{2}
$$
In this formula $q_s=(e^{cb(s-v)}-1)/b$ denotes evaluation at $s$ and $R(s)=1-a(1+s/2)$. The integrand is
$$
 \begin{aligned}
 L(s,v)&=\frac1d \big[F_v(s,v)-\partial_s(d R(s) B(s,v))\big]\\
 &=3\lambda D/2-\lambda-1+a(1+s/2)e^s
   +R(s)\big[(d+D)q_s-D c e^{cb(s-v)}\big].
 \end{aligned} \tag{3}
$$
For verification, $F_v/d=G-aB/2+R d q+D[\lambda-(a/2)\lambda(1+u/2)+R q-R c e^{cbw}]$ at $s=u$, and $\partial_u(RB)=R(y+K)-aB/2$. The chosen $K$ cancels the terms in $D(1+u/2)$.

## 3. Costs of the two scalar errors

For $t=u$ or $v$, $at^2\le .702\, t(e^t-1)$. For $t\ge0$ this follows from $e^t\ge1+t$. For $t<0$ use $1-e^t\ge |t|/(1+|t|)$ and $a+a|t|<.702$. Since $K\le.575$, (1) yields
$$
 \begin{aligned}
 aB^2/2&\le a G^2+aK^2u^2\le .072 G^2+.404 K T,\\
 \lambda K |C|\,|q/c-w|&\le .034 K a\lambda\beta w^2
 \le .048 K T .
 \end{aligned} \tag{4}
$$
Here $|C|\le\beta$ and $a\lambda\beta w^2\le2(.702)T$.

## 4. Integral cost

Let $L_0=3\lambda D/2-\lambda-1+a(1+s/2)e^s$. On the integration interval,
$$
 0<R(s)\le4/3,\qquad a(1+s/2)\le .2,\qquad
 3\lambda D/2-\lambda-1\le .725\lambda-1<0.
$$
Since $q$ has the sign of $u-v$, an upper bound for the integrand bounds the adverse contribution $d q\int_v^u L(s,v)\,ds$. The last negative term of (3) can be discarded.

First bound $d q\int_v^u L_0\,ds$. If $y\le3$ and $\lambda\le1/2$, $L_0\le .725/2-1+.2\cdot3<0$. Otherwise we always have
$$
 d q\int_v^u L_0\,ds\le .2\cdot .068\lambda d |w|\,|y-z| .
$$
When $y\ge3$, $G\ge y-2\ge y/3$ and $d|v|\le1$ by $z\le1.15$. Thus $d|w||y-z|\le(1.15 y+1)y\le13.5 G^2$, for a cost of at most $.184 G^2$.

When $y\le3$, we use
$$
 |w||y-z|\le6\,[uY+v(z-1)]. \tag{5}
$$
For $u,v$ on the same side of zero, the bound holds with factor one by monotonicity. On opposite sides, let $s\ge0$ and $-t\le0$ be the two logarithms. Thus $0\le s\le\log 3<1.1$. Besides the diagonal terms $s(e^s-1)+t(1-e^{-t})$, the left side has cross terms $s(1-e^{-t})+t(e^s-1)$. If $t\le1$ they are at most $3st$ by convexity of the exponential on $[0,\log3]$, since $2/\log3<2$. The diagonal is at least $(1-e^{-1})(s^2+t^2)$. For $t\ge1$ the cross terms are at most $3.1t$, less than five times the diagonal by $1-e^{-1}>.62$. This proves (5).
Since $d/D\le1.15\beta$, (5) gives $d |w||y-z|\le7 D T/\lambda$. For $\lambda>1/2$, the resulting cost is at most $.381 K T$.

It remains to bound $d q\int_v^u R(s)(d+D)q_s\,ds$, which is nonpositive for $u\le v$. When $u>v$, let $u_+=\max(u,0)$, $v_-=\max(-v,0)$. Then
$$
 d w^3\le 4d(u_+^3+v_-^3)\le9.2(uY+C v)\le 9.2T/\lambda .
$$
Indeed $u_+^3\le 2uY$ by the exponential series, and $d v_-^3\le 2 C v$ by the same argument applied to $e^{-v}$. Using $d+D\le2D$ and (1) gives
$$
 d q\int_v^u R(s)(d+D)q_s\,ds
 \le \tfrac43 D(.068\lambda)^2 d w^3\le .114 K T . \tag{6}
$$

Combining (2), (4) and the integral bounds gives
$$
 -\mathcal E'/b\ge\lambda r^2/(2b)+.744 G^2+.053 K T .
$$
All coefficients are strictly positive. Vanishing requires $u=v=0$ and $r=0$, hence $x=y=z=1$. A minimum on the compact limit set gives the equilibrium there. Local stability then implies convergence of the original forward orbit. The argument uses the energy only on the indicated compact set. [Rational coefficient check](sign.py) · [Output](sign.txt)
