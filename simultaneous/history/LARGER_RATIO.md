# The variable coefficient for rates $a\ge b$

**Theorem.** In the same [autonomous setting and notation](SIGN.md) with $p=0$ and $0<\beta<1$, the endemic equilibrium is Lyapunov stable and attracts every positive solution if
$$
 0<b\le a\le1/14,\qquad \lambda=a/b,\qquad
 0<c=\gamma/b\le\frac1{100\lambda(1+a\log\lambda)}.
$$
Together the two proofs cover every fixed positive rate ratio for all sufficiently small $b$ with an exponent proportional to $b$, with the proportionality factor allowed to depend on the ratio.

## 1. Orbit bounds

Repeat Section 1 of [the variable coefficient proof](SIGN.md) with $X=1+1/\lambda\le2$, $y\le(1+\lambda)/a$ and $au\le .25+a\log\lambda$. At the maximum of $z$, the same monotone quantity on $z\ge1$ gives
$$
 z\le1+c(2.25+a\log\lambda)\le1+.0225/\lambda .
$$
Thus $D\le1+.0225/\lambda\le1.03$. On an excursion below $y=1/4$, after the first $.03$ units of $a$-scaled time, at elapsed time $s$ thereafter,
$$
 x\ge(1+.73/\lambda)(1-e^{-s}).
$$
This follows from the same comparison for $S$ because $3(1-e^{-.03})\ge a$ and $3/4-a/4>.73$. In particular the positive part of $1-P$ is at most $e^{-s}$ and an excursion extending indefinitely into the past remains impossible. We obtain
$$
 -au,-av\le .10+.03+1=1.13,\qquad
 |cbw|\le \frac{1.38+a\log\lambda}{100\lambda^2(1+a\log\lambda)}<.014 .
$$
Hence for $q_* = .0102/\lambda$,
$$
 |q|\le q_* |w|,\qquad |q/c-w|\le .0051 b w^2/\lambda .
 \tag{1}
$$
As before these inequalities hold for all intermediate logarithms.

## 2. Adjustment of the energy

Let $\kappa=\lambda-1/2$, $\theta=\kappa/\lambda\in[1/2,1)$, $h=2\theta-1\in[0,1)$. Keep
$$
 Y=y-1,\quad C=D-1,\quad G=Y+\lambda C,\quad
 T=uY+\lambda Cv,\quad K=\kappa D,\quad
 B=G+Ku,\quad R=1-a(1+\theta u),\quad r=D-x-bB .
$$
Then $u'=-(r+bB)/D$ and $r'=b[H-\lambda r-Ku']$ with $H=G-aB+R d q$. Use the same $\mathcal E=r^2/(2b)+W$ with
$$
 W_u=F=D H+b K B=D[G-b B/2+R d q],\qquad
 W_v(v,v)=d R(v)B(v,v)+\lambda K C/c .
$$
Since $\lambda-\kappa=1/2$, the derivative is
$$
 -\mathcal E'/b=\frac{r^2}{2b}+G^2+KT-\frac b2 B^2
 -\lambda K C(q/c-w)-d q\int_v^u L(s,v)\,ds ,
 \tag{2}
$$
where
$$
 \begin{aligned}
 L(s,v)&=\frac1d[F_v(s,v)-\partial_s(d R(s)B(s,v))]\\
 &=L_0(s)+R(s)\big[(d+D)q_s-D c e^{cb(s-v)}\big],\\
 L_0(s)&=-1/2+(\lambda+1/2)C\\
 &\hspace{4mm}+a\big[(1+\theta s+h)e^s+h(\lambda C-1)
                    +\lambda h D(1+2\theta s)\big].
 \end{aligned}
$$
Direct computation of $F_v/d$ gives $G-bB/2+R d q +D[\lambda-(a/2)(1+\theta u)+R q-R c e^{cbw}]$. Subtracting $(RB)_u=R(y+K)-a\theta B$ gives the displayed expression.

## 3. Scalar errors

For $t=u,v$ we have $at^2\le1.202\,t(e^t-1)$, using $a+a|t|\le1.202$ for negative $t$ and $e^t-1\ge t$ for positive $t$. Using $B^2\le5G^2+5K^2u^2/4$, $K\le\lambda D$, (1), $|C|\le\beta$ and $\lambda\ge1$ gives
$$
 b B^2/2\le .179G^2+.774KT,\qquad
 \lambda K |C|\,|q/c-w|\le .0051 K\beta b w^2\le .013KT .
 \tag{3}
$$

## 4. Integral estimate

We can discard the part involving $R(s)$ when its contribution is favorable. When $R(s)<0$, we have $s>13$ and $s-v>2$. Write $j=cb(s-v)>0$. Since $1-e^{-j}\ge j/(1+j)$, $cb<1/2$ implies $q_s\ge c e^j$. Thus $R(s)[(d+D)q_s-D c e^j]\le0$. Otherwise $0\le R(s)\le 2.13$ by the lower bound on $as$. The contribution is nonpositive for $u\le v$, and for $u>v$ it is at most
$$
 2.13D q_*^2 d w^3\le 2.13D q_*^2\cdot9.2 T\le .005 KT.
$$
Here $d w^3\le9.2(uY+C v)$ as in the preceding proof, and $K\ge\lambda D/2$.

For $s\le-1$, $L_0(s)\le-.5+1.5\cdot.0225+2a<0$, since $\lambda C\le.0225$ and $2\theta\ge1$. Write $M=\max(0,u,v)$ and let $I$ be the integral of $(L_0(s))_+$ on the unoriented interval with endpoints $u,v$. Integrating over $[-1,M]$ or using the interval length gives
$$
 I\le a\left[(2+M)e^M+1.03\lambda(1+2M)(1+M)\right]\min(1,|w|).
 \tag{4}
$$
Indeed the integral of $e^s$ is at most $e^M\min(1,|w|)$, and the useful length is at most $(1+M)\min(1,|w|)$.

When $y\le3\lambda$, $M\le\log(3\lambda)$ and $(1+M)^2\le5\lambda$. For the last bound $(1+\log(3\lambda))^2/\lambda$ decreases from $\lambda=1$, since $\log 3>1$. Also $2+M\le 3.1\lambda$ by the tangent bound for $\log\lambda$. Hence $I\le20a\lambda^2\min(1,|w|)$. The inequalities $d/D\le1.03\beta$ and $1-e^{-1}>.62$ imply
$$
 d |w|\min(1,|w|)\le3.4D T.
$$
To check this, if $N=\max(|u|,|v|)\ge1$, then $T\ge .62\beta N$ and $|w|\le2N$. Otherwise $T\ge .62\beta(u^2+v^2)$ and $w^2\le2(u^2+v^2)$. This bounds the cost by
$$
 d |q| I \le .0102\cdot20a\lambda\cdot3.4D T\le .100 K T .
$$

When $y>3\lambda$, $M=u>\log3$, $G\ge y-1-\lambda\ge y/3$, and $d|w|\le1.03(u+1)$ since $d |v|\le1$. The inequality $(1+u)^2\le2y$ follows by maximizing $(1+u)^2e^{-u}$ at one. Consequently $I\le a y[2+u+4.12\lambda]$. Since $1+u\le y$, we have
$$
 (1+u)[2+u+4.12\lambda]\le(3+4.12\lambda)y\le7.12\lambda y .
$$
This gives $d|q|I\le1.03\cdot .0102a\cdot7.12\cdot9G^2\le .049 G^2$.

By (2)–(4), $-\mathcal E'/b\ge r^2/(2b)+.772 G^2+.108 KT$. This gives strict decrease off equilibrium, and the conclusion follows by a minimum on the compact limit set and local stability as before. [Rational check](ratio.py) · [Output](ratio.txt)
