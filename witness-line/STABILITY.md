# Global attraction on a line through the periodic example

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematics with OpenAI Codex (GPT-6)

We vary just $\gamma$ in [Taprooted's periodic example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) for the autonomous limiting equations of [Pierre Gabriel](https://doi.org/10.3934/mbe.2015.12.789). All other original parameters stay fixed.

**Theorem.** Set
$$
 \lambda=\mu=M_p=1,\qquad \delta=1/16384,\qquad
 \tau=1/8192,\qquad \omega=512,\qquad p=0 .
$$
Every positive solution exists for all forward time and converges to the Lyapunov stable endemic equilibrium if
$$
 \boxed{0<\gamma\le 1/262656.}
$$
This includes $\gamma=1/16809984$. In the notation below these two upper values are $32b$ and $b/2$, respectively. Taprooted's periodic solution occurs at $\gamma=1/640$. The present theorem gives a sufficient interval for global attraction. It does not identify a bifurcation value.

We adapt the [earlier large-ratio energy](https://github.com/bdolan02/reduced-prion-stability/blob/a5cbb60590bd2ac2bbc22f5254f34377ea99fc38/simultaneous/history/LARGER_RATIO.md). Its earlier sufficient inequality was $\gamma/b\le[100\ell(1+a\log\ell)]^{-1}$ for $\ell=a/b\ge1$ and $a\le1/14$. Two new estimates are important here. A comparison with a hyperbolic tangent limits how high the delayed variable can rise. A term of fixed sign inside an integral then controls the error even when $\gamma/b$ is much larger.

## 1. Coordinates and compactness

Write $h_0=\omega M_p$. The positive limiting equations with $p=0$ are
$$
 \dot V=\lambda-\delta V-\frac{\tau VW^{1/\gamma}Q}{1+h_0 Q},\qquad
 \dot W=\gamma W\left(\frac{\tau V}{1+h_0Q}-\mu W\right),\qquad
 \dot Q=\mu Q(W-1).
$$
Here $R_0=\lambda\tau/(\delta\mu)=2$. The unique positive equilibrium has $W=1$ and
$$
 V_\ast=\frac{\mu+\lambda h_0}{\tau+\delta h_0}=\frac{4202496}{257},
 \qquad Q_\ast=\frac{R_0-1}{\tau/\delta+h_0}=\frac1{514}.
$$
Put
$$
\begin{aligned}
 a&=\delta/\mu=1/16384,\quad b=Q_\ast/V_\ast=1/8404992,\quad \ell=a/b=513,\quad c=\gamma/b\in(0,32],\\
 \beta&=h_0Q_\ast/(1+h_0Q_\ast)=256/513,\quad \alpha=1-\beta=257/513.
\end{aligned}
$$
The symbol $\beta$ denotes a normalized saturation fraction. Set $x=V/V_\ast$, $z=Q/Q_\ast$, $y=zW^{1/\gamma}$, $u=\log y$, $v=\log z$, $d=\beta z$, $C=d-\beta$, $D=1+C=\alpha+d$, $P=x/D$ and $S=x+by$. In time scaled by $\mu$ we have
$$
\begin{aligned}
 x'&=a+b-ax-byP,\qquad u'=P-1,\qquad v'=e^{\gamma(u-v)}-1,\\
 S'&=a+b-ax-by,\qquad (z^\gamma)'=\gamma(y^\gamma-z^\gamma).
\end{aligned} \tag{1}
$$
The inverse uses $W=(y/z)^\gamma$ and is smooth in the positive octant.

Because $S'\le a+b-aS$, both $x,y$ are bounded above. The last equation bounds $z$ above. With $D>1/2$ the equation for $x$ gives a positive lower bound. Also $u',v'\ge-1$, so continuation gives global existence. While $y\le1/4$, we have $x'\ge a+b-(a+b/2)x$, which forces $x\ge1$ in bounded time. On this same interval $v'\le 2^{-\gamma}-1<0$ as long as $z\ge1/2$. Thus after bounded time $z\le1/2$ and both bounds persist until exit. Then $u'\ge0$. Before that time integrate $u'\ge-1$ from entry or initial time. This bounds $y$ away from zero and (1) does the same for $z$.

For each positive solution the omega-limit set $\Omega$ is compact inside the octant. Through each point there is an entire trajectory in $\Omega$, by subsequential limits of time translates on bounded intervals using bounded velocities and the integral equations. At the equilibrium $(x,u,v)=(1,0,0)$ the characteristic polynomial has coefficients
$$
 1,\quad A_1=a+b+\gamma,\quad A_2=(a+b)\gamma+b+\beta\gamma,\quad A_3=\gamma(b+a\beta).
$$
They are positive and $A_1A_2-A_3=A_1(a+b)\gamma+(a+b)b+b\beta\gamma+\beta\gamma^2>0$. The cubic Hurwitz test and linearization give local asymptotic stability for every $\gamma>0$ on this line. It suffices to find the equilibrium in $\Omega$, since the solution then enters an attracting neighborhood.

## 2. Estimates for entire trajectories

Here and below extrema are on $\Omega$ and finite decimals denote rationals. At a maximum of $S$ we get
$$
 S\le X=1+1/\ell,\qquad y\le X/b,\qquad u\le16 .
$$
At each extremum of $z$ we have $y=z$.

### Two upper bounds on $v$

Write $v_m=\max_\Omega v$. For $v>0$, concavity gives $v'/\gamma\le y/z-1<y-1$ and $(S+au)'/b=1-y-\ell CP$. Thus $v+c(S+au)$ decreases there. If $v_m>0$, the maximum of this combination on $\Omega\cap\{v\ge0\}$ must occur at $v=0$ by considering an entire trajectory through a maximizer. At $v=v_m$ we have $u=v_m$. Hence
$$
 v_m\le c(X+16a)<1.003c. \tag{2}
$$

A sharper estimate at larger $c$ uses the exact relation $X=2\alpha$. Let $\nu=\log(257/256)$, so $D=\alpha(1+e^{v-\nu})$ and
$$
 u'\le X/D-1=-\tanh((v-\nu)/2).
$$
Suppose $v_m>\nu$ and follow an entire trajectory backward from a maximum of $v$ at time zero to the last time $v=\nu$, or indefinitely if there is no such time. On the intervening interval $u$ decreases in forward time, so $u\ge u(0)=v_m\ge v$. In particular $v$ increases weakly. If the interval is unbounded in the past, $v$ must tend to $\nu$ there, since any larger limit would contradict boundedness of $u$.

Put $J(t)=\int_0^t\tanh(s/2)\,ds$. On this interval $v'\le1.001\gamma u$ because $e^{16\gamma}<1.001$. Thus $J(v-\nu)+1.001\gamma u^2/2$ is nonincreasing. We obtain
$$
 J(v_m-\nu)\le1.001\gamma\,16^2/2.
$$
On $[0,.046]$ we have $\tanh(s/2)\ge.49s$ by $\tanh r\ge r-r^3/3$ for $r\ge0$, obtained by integrating $1-\tanh^2r\ge1-r^2$. At $t=.008\sqrt c\le.046$, $J(t)\ge.245(.008)^2c>1.001bc\,16^2/2$. Consequently
$$
 v\le\nu+.008\sqrt c<.05,\qquad C\le.026,\qquad
 d\le.526,\qquad D\le1.026,\qquad
 \ell C_+\le1+2.16\sqrt c . \tag{3}
$$
Here $C_+=\max(C,0)$ and $\ell C=256(z-1)\le1+257(e^{.008\sqrt c}-1)$.

### The lower excursion

While $u\le-100$ the previous comparison for $x$ gives $x\ge1-e^{-at}$ at time $t$ from entry. Such an excursion cannot extend to the infinite past. Indeed the comparisons for $x$ and $z$ in Section 1 would give $x\ge(a+b)/(a+b/2)>1$ and $z\le1/2$ throughout, contradicting boundedness of $u$.

Here $u'\ge-e^{-at}-C_+$, by using $D\le1$ and $D>1$ separately. During the portion with $v\ge0$ we have $-v'\ge1-e^{-100\gamma}\ge99\gamma$, and $v$ cannot cross zero upwards on the excursion. By (2) the duration of this portion is at most $1.003c/(99\gamma)$. Integrating and using (3) gives
$$
 -au\le100a+1+.026\cdot1.003\ell/99<1.15 .
$$
The bound holds also for $u>-100$ and transfers to $v$ by its extrema.

### Consequences

For real $s$ define $q_s=(e^{\gamma(s-v)}-1)/b$ and put $q=q_u$, $w=u-v$, $Y=y-1$. Between $u$ and $v$ we have $|\gamma(s-v)|\le32(1.15+.001)/513<.072$. The exponential tangent and chord bounds give
$$
 .96c|s-v|\le |q_s|\le1.04c|s-v|,\qquad
 0\le q/c-w\le b|q|\,|w| . \tag{4}
$$
The latter follows by integrating $e^t-1$ from zero to $\gamma w$. For $s\le v$ use $|q_s|\le c|s-v|$. For $u>v\ge0$ use $q_s\le1.001c(s-v)$.

The nonnegative quantities $uY$ and $Cv$ will measure the two deviations. We use
$$
 au^2\le1.151uY,\qquad t^2\le.8(e^t-1)\quad(t\ge0).
$$
For $u<0$ use $1-e^u\ge |u|/(1+|u|)$, and for $u\ge0$ use $e^u-1\ge u$. For the second inequality retain the first three nonconstant Taylor terms and use $t+t^3/6\ge(2/\sqrt6)t^2$.

## 3. The energy

Choose $\varepsilon=.01$, $\kappa=\ell-\varepsilon$, $\theta=\kappa/\ell$, $h=2\theta-1$ and set
$$
\begin{aligned}
 K&=\kappa D,\qquad G=Y+\ell C,\qquad B=G+Ku,\qquad T=uY+\ell Cv,\\
 R(s)&=1-a(1+\theta s),\qquad r=D-x-bB,\\
 H&=G-aB+dR(u)q,\qquad F=DH+bKB=D[G-b\varepsilon B+dR(u)q].
\end{aligned}
$$
In particular $256<K<527$, and $.998\le R(s)\le2.15$ for $s$ between $u$ and $v$. A subscript $s$ on $B$ or $F$ denotes evaluation at $(s,v)$ in place of $(u,v)$. Define
$$
 \Psi(u,v)=\int_v^u F_s\,ds+
 \int_0^v \big[F(t,t)+d(t)R(t)B(t,t)+\ell K(t)C(t)/c\big]\,dt,
 \qquad \mathcal E=r^2/(2b)+\Psi .
$$
Here $d(t),K(t),C(t)$ are the same functions of a log coordinate as $d,K,C$ at $v$. They are smooth. Differentiation of (1) and the definitions gives
$$
 Du'=-(r+bB),\quad r'=b(H-\ell r-Ku'),\quad
 \Psi_u=F,\quad \Psi_v=dR(u)B+\ell KC/c+d\int_v^u L(s,v)\,ds ,
$$
where $d L=\partial_v F_s-\partial_s(dR(s)B_s)$. In particular $d>0$. Expanding with $\partial_v B_s=d(\ell+\kappa s)$ and $\partial_s B_s=e^s+K$ gives
$$
\begin{aligned}
 L(s,v)&=L_0(s,v)+R(s)[(d+D)q_s-Dc\,e^{\gamma(s-v)}],\\
 L_0(s,v)&=-(1-\varepsilon)+(\ell+\varepsilon)C\\
 &\quad+a\big[\theta(2+s)e^s+h(\ell C-1)+\ell hD(1+2\theta s)\big].
\end{aligned} \tag{5}
$$
Substitute the derivatives in $\mathcal E'$ and use $BG=G^2+KT+\ell KCw$. This yields
$$
 -\mathcal E'/b=\varepsilon r^2/b+G^2+KT-b\varepsilon B^2
 -\ell KC(q/c-w)-dq\int_v^u L(s,v)\,ds . \tag{6}
$$

### Reducing the costs

By the bound on $au^2$ and $bK\le1.026a$,
$$
 b\varepsilon B^2\le 2b\varepsilon G^2+2b\varepsilon K^2u^2\le .001G^2+.025KT .
$$
The final two costs in (6) together are at most
$$
 I=dq\int_v^u (L+\xi)\,ds,\qquad \xi=aK C_+/d\le .002. \tag{7}
$$
Indeed $qw=|q|\,|w|$ and (4) applies. When $C>0$ we have $d\ge\beta>.49$, and otherwise $\xi=0$. For either orientation of the integral, an upper bound on $L+\xi$ gives an upper bound on $I$.

The elementary estimates needed from (5) are
$$
 L_0\le(\ell+\varepsilon) C_+ +.0012e^s,\qquad
 L_0\le0\quad\text{if }s\le v\le0. \tag{8}
$$
To see the first, use $a\theta(2+s)\le18a<.0011$. After omitting the term in $C$ outside the brackets, the other terms are bounded above by
$$
 -.99+a\,[\ell\cdot.026+\ell\cdot1.026(1+2s_+)].
$$
This is negative through $s=12$ and at most $.08$ through $s=16$, absorbed by $.0001e^s$ when $s>12$. At $s\le v\le0$ use the same bound with $s_+=0$ and $C\le0$ to obtain the second inequality.

## 4. Reversed integral

Suppose $u\le v$, so $I=d|q|\int_u^v (L+\xi)\,ds$. If $v\le0$, (8) and $q_s\le0$ give $I\le0$. For $v>0$ we have $d+D>1.49$ and $D\ge1$. By (3), (4), (5) and (8),
$$
 L+\xi\le A(c)-1.4c(v-s),\qquad
 A(c)=1.01+2.2\sqrt c-.92c .
$$
Indeed $R(s)e^{\gamma(s-v)}\ge.998(1-.072)>.92$ and $1.49\cdot.998\cdot.96>1.4$. The term $(\ell+\varepsilon) C_++\xi+.0012e^s$ is at most $1.01+2.2\sqrt c$ since $s\le v<.05$. By completing the square $A(c)<2.34$ and $A(c)<0$ for $c\ge9$.

For $u\ge-1$ we have $T\ge u^2/2+256v^2$ and $w^2\le4T$. Thus either $I\le0$ or
$$
 I\le .526\cdot9\cdot2.34\,w^2\le .09KT
$$
since $K\ge\kappa>512$. For $u<-1$, use $|w|\le1.05|u|\le2.1 T$. Integrate just the positive part of the affine upper bound, with area at most $2.34^2/(2\cdot1.4c)$. Since $|q|\le c|w|$, the cost is at most $.526\cdot2.1\cdot2.34^2T/(2\cdot1.4)\le .005KT$.

## 5. Forward integral

Suppose $u>v$. First, the $.0012e^s$ term of (8) costs at most $.004KT$. In fact
$$
 (d/D)w(y-z)\le40T. \tag{9}
$$
If $v\ge0$ use $w\le u$ and $y-z\le Y$. If $u\le0$, then $w\le -v$ and $y-z\le1-z$, with $\ell Cv=256(-v)(1-z)$. In the remaining case $v<0<u$ put $t=-v$. Use $d/D\le e^{-t}$, $y-z\le wy$ and $w^2\le2(u^2+t^2)$. Now $u^2 y\le(1+u)uY\le17uY$. If $u\le1$ we have $y t^2 e^{-t}\le3t(1-e^{-t})$, and otherwise $y\le2uY$ and $t^2 e^{-t}\le1$. This proves (9). Multiply by $.0012\cdot1.04cD$ using (4).

### Nonnegative $v$

Here $R(s)\le1$, $d/D\le.513$, $d+D\le1.552$, and $q_s\le1.001c(s-v)$. Using (3) and the negative term in (5) gives
$$
 L+\xi-.0012e^s\le1.01+2.2\sqrt c-.998c+1.552\cdot1.001c(s-v).
$$
The first three terms sum to less than $2.3$ by completing the square. Since $w^2\le uY$ and $w^3\le.8uY$, the part of $I$ beyond (9) is at most
$$
 D\cdot.513\cdot1.001\,[2.3\cdot32+.776\cdot1.001\cdot32^2\cdot.8]\,uY
 \le .72KT .
$$

### Negative $v$

Now $t=-v>0$, $\xi=0$ and $R(s)\le1+at$. Drop the negative term of (5). Since $d/D\le\beta<1/2$,
$$
 (d/D)(d+D)=d(1+d/D)\le.75e^{-t}.
$$
Use (4) and integrate $s-v$. The remaining cost in $I$ is at most
$$
 \tfrac12 D\cdot.75\cdot1.04^2 c^2(1+at)e^{-t}w^3 .
$$
By convexity $w^3\le(u_++t)^3\le u_+^3/.9^2+t^3/.1^2$. Also $u_+^3\le.8uY$, $(1+at)e^{-t}\le1$ and
$$
 (1+at)t^2\le.81(e^t-1).
$$
For the last inequality use $t^2\le.8(e^t-1)$ and $t^3\le6(e^t-1)$. Consequently
$$
 (1+at)e^{-t}w^3\le(.8/.81)uY+81 t(1-e^{-t})\le T.
$$
As $.75\cdot1.04^2\cdot32^2/(2\kappa)<.82$, the remaining cost is at most $.82KT$.

### Conclusion

In either orientation $I\le.824 KT$. Substitution in (6) gives
$$
 \boxed{-\mathcal E'/b\ge .01r^2/b+.999G^2+.15KT .}
$$
At a minimum of $\mathcal E$ on $\Omega$ the derivative on an entire trajectory through it vanishes. Thus $T=0$, which forces $u=v=0$, and $r=0$, which now forces $x=1$. Section 1 proves global attraction and Lyapunov stability in the original coordinates. All arguments are for fixed positive $\gamma$. No common convergence time as $\gamma$ decreases to zero is claimed.
