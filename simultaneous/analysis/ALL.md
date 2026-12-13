# All saturations and exponents on a simultaneous small-rate region

13 December 2026 · [bdolan02](https://github.com/bdolan02) with OpenAI Codex (GPT-6) · Mathematical argument for review

**Theorem.** Consider the positive autonomous limiting equations in [Pierre Gabriel (2015), equations (13)–(18)](https://arxiv.org/abs/1406.1807) with $R_0>1$ and the [parameters of the normalization](https://github.com/bdolan02/reduced-prion-stability/blob/ab4bf3c7f1c0f1664cbab15b8bbef7f66694d20b/NOTE.md#1-statement-and-normalization). Write $a=\delta/\mu$, $b=Q_\ast/V_\ast$, $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. Assume
$$
 \boxed{0<a\le b,\qquad 0<\gamma\le a^2/(200 b).}
$$
For every $p\ge0$ and $0\le\beta<1$, the positive endemic equilibrium is Lyapunov stable and attracts every positive forward solution. In particular this covers the entire line $a=b$, $\gamma=b/200$ without a positive floor on $b$.

Use [the earlier one-fourteenth theorem](https://github.com/bdolan02/reduced-prion-stability/blob/ab4bf3c7f1c0f1664cbab15b8bbef7f66694d20b/uniform-rates/strip/FOURTEENTH.md) for $a\ge1/14$ and [the preliminary cases](https://github.com/bdolan02/reduced-prion-stability/blob/ab4bf3c7f1c0f1664cbab15b8bbef7f66694d20b/NOTE.md) for zero saturation or $p\ge1$. Below we assume $0<a\le1/14$, $0<\beta<1$ and $0\le p<1$. The small-rate proof itself is analytical. It combines a reference graph for the averaged variable with a variable coefficient in the logarithmic correction. All finite decimals in bounds are rational constants.

## 1. Equations and orbit estimates

Use $\lambda=a/b\in(0,1]$, $c=\gamma/b\le\lambda^2/200$, $\alpha=1-\beta$, $\rho=1-p$, $m=1-a$. Use normalized time and variables $x=V/V_\ast$, $z=Q/Q_\ast$, $y=z W_{\rm original}^{1/\gamma}$, $u=\log y$, $v=\log z$. For a dummy logarithmic coordinate $s$ put
$$
 d_s=\beta e^{ps+\rho v},\quad D_s=\alpha+d_s,\quad q_s=(e^{\gamma(s-v)}-1)/b.
$$
Omit subscripts at $s=u$. The equations are
$$
 P=x/D,\quad x'=b(1+\lambda-\lambda x-yP),\quad u'=P-1,\quad v'=bq.
$$
By [the positive orbit and local stability estimates](https://github.com/bdolan02/reduced-prion-stability/blob/ab4bf3c7f1c0f1664cbab15b8bbef7f66694d20b/FILTERS.md), it suffices to show that the compact positive omega-limit set of each positive solution contains the equilibrium. Work on complete trajectories in this set.

We first prove
$$
 S=x+by\le1+1/\lambda,\quad y\le M=2/a,\quad z\le1.03,\quad
 -.5\le au,av\le .25,\qquad \lambda D\le2.1 . \tag{1}
$$
Indeed $S'=b(1+\lambda-\lambda x-y)\le b(1+\lambda-\lambda S)$ since $a\le1$. The bounds on $S,y$ follow at maximum $S$. At extrema of $z$ we have $y=z$.

Take a trajectory with maximum $z(0)=Z>1.03$. For each $t>0$ with $z\ge1.003$ on $[-t,0]$, the average of $y^\gamma$ there is at least one by $(z^\gamma)'=\gamma(y^\gamma-z^\gamma)$ and maximality at zero. If $p\ge\gamma$, Jensen gives the same for $y^p$. If $p<\gamma$ use $y^p\ge M^{-\gamma}y^\gamma$. On this interval $x\ge P(\alpha+\beta y^p)$. Integrate using $P=1+u'$ and the primitive $\int_1^y(\alpha+\beta r^p)\,dr/r$, which is nonnegative at the final time and at most $M$ at the initial time. Hence
$$
 \int_{-t}^0 x\,d\tau\ge (1-\gamma\log M)t-M .
$$
Integrate $S'$ and use $z'\le\gamma(y-z)$ by concavity to obtain
$$
 Z-z(-t)\le c\left[b(\lambda\gamma\log M-.003)t+\lambda bM+1+1/\lambda\right].
$$
Since $a\log(2/a)<.25$, the slope is negative and the constant is at most $.02$. This prevents any first contact with $1.003$ in the past. At large $t$ the right side becomes negative, a contradiction. This improves the upper $z$ estimate needed for weak saturation alone.

For $y\le1/5$, $V=S-b/5\le x$ satisfies $V'\ge a(1+.8/\lambda-V)$. From entry at $y=1/5$ one has $x\ge1.8(1-e^{-at})$ until exit at elapsed time $t$. A stay extending indefinitely into the past gives $x\ge1.8$ by comparison, incompatible with a minimum there since $D\le1.03$. Integrate the positive part of $1-1.8(1-e^{-at})/1.03$ to bound the maximum drop of $u$. This yields
$$
 -a\min u\le a\log 5+1-\frac{.77}{1.03}\log(1.8/.77)<.5 .
$$
The case $\min y\ge1/5$ is immediate. For all intermediate $s$ between $u,v$,
$$
 q_s=c(s-v)M_s,\qquad .99\le M_s=\int_0^1 e^{t\gamma(s-v)}\,dt\le1.01,\quad
 c e^{\gamma(s-v)}\le h\lambda^2,\qquad h=.0051. \tag{2}
$$

Finally at a maximum with $\lambda D>2.1$ we have $P<2/2.1$ and $p(1-P)=\rho bq$. This case is impossible for $p=0$ by the bound on $z$. Otherwise $e^{p u+\rho v}>2.1$ and $v\le .03$ imply $p u>.7$, $\rho(u-v)\le u$. Thus $.7/21<p u(1-P)\le .0051\,a u^2$, impossible since $a(\log M)^2<1$. This proves (1). Monotonicity in $s$ gives $\lambda D_s\le2.1$ on the entire interval between $u$ and $v$.

## 2. A moving reference value

For each $z=e^v\le1.03$ choose $\hat y>0$ solving
$$
 \hat y-1+\lambda C=0,\qquad C=\beta(\hat y^p z^\rho-1),\quad d_*=\beta+C.
$$
The equation is strictly increasing in $\hat y$ and has opposite signs at zero and large positive arguments. At $p=0$ interpret $\hat y^0$ as one, so the initial value is at most $-1+.03\lambda$. The graph extends smoothly to an open interval about each allowed $v$. We use $D_0=\alpha+d_0$ with $d_0=\beta z^\rho$ at $s=0$, distinct from $1+C$.

Set $R=\lambda d_*/\hat y$ and use subscripts on $C$ for derivatives. Then
$$
 C_v=\rho d_* /(1+pR),\quad C_{vv}=\rho C_v(1-pR^2)/(1+pR)^2 .
$$
The sign of $C$ is that of $v$. For $v\ge0$, $0\le C\le\beta(z^\rho-1)\le .03\rho$ by concavity. For $v<0$, $-\beta(1-z^\rho)\le C<0$. Thus $.97\le\hat y\le2$, $d_*\le2d_0$, $R\le(1+.03\rho)/(1-.03\rho)$, and $pR^2\le1$ by expansion with $p=1-\rho$. In particular
$$
 0<C_v\le2\rho d_0,\qquad 0\le C_{vv}\le\rho C_v,\qquad
 L=uY\ge0,\quad Y=y-1,\quad T=Cv\ge0 .
$$
Here $Cv$ denotes the product. Also $C^2\le1.03 T$ from $|C|\le\beta|z-1|$.

Two bounds used below are
$$
 \rho d_0 v^2\le3D_0 T\quad(v\ge0),\qquad
 \beta(1-e^{\rho v})\le2|C|\quad(v<0). \tag{3}
$$
For the first, integrate $C_v\ge\rho\beta/(1+1.07)$ from zero and use $d_0\le1.03\beta$, $D_0\ge1$. The second follows by $\hat y^p-1\le\hat y-1=\lambda|C|$.

## 3. Energy identity

At fixed $v$ define
$$
 A(u,v)=\frac{\lambda}{2}\int_0^u D_s\,ds,\quad
 G=Y+\lambda C=y-\hat y,\quad B=G+A,\quad \Delta=d-d_*,
 \quad N=m C_v-b A_v .
$$
For $p=0$ the integral uses constant $D_s$. Set
$$
 r=1+C-x-bB,\qquad J=bB+\Delta,\qquad H=G-aB+Nq .
$$
Then $u'=-(r+J)/D$, $r'=b[H-\lambda r-A_u u']$ and $A_u=\lambda D/2$. Let
$$
 F(u,v)=D H+A_u J=D\big[G-a B/2+\lambda\Delta/2+Nq\big] .
$$
Choose the potential $W$ by
$$
 W_u=F,\quad W_v(v,v)=N(v,v)B(v,v)+\frac{m C_v}{b}(d_v-d_*)+
                   \frac{m\lambda^2}{2c}D_0 C . \tag{4}
$$
In (4) $d_v$ means evaluation of $d_s$ at $s=v$, namely $\beta z$. This prescription defines a potential by integrating $F$ from $v$ to $u$ in the first coordinate and adding a primitive of $F(v,v)+W_v(v,v)$ in $v$.

Use $\mathcal E=r^2/(2b)+W$. Direct substitution and $A_u=\lambda D/2$ give
$$
\begin{aligned}
 -\mathcal E'/b={}&\lambda r^2/(2b)+(1-a/2)G^2+mGA-aA^2/2
     -\frac{m\lambda^2}2 D_0 C q/c\\
 &+\Delta G/b+\lambda\Delta^2/(2b)+m C_v(d-\beta z)q/b-A_v\Delta q
       - q\int_v^u K(s,v)\,ds , \tag{5}\\
 K(s,v)={}&\rho d_s\big[e^s-1+\lambda(D_s-1/2+C/2)\big]-N(s,v)e^s\\
 &+\big[\rho d_s N(s,v)+D_s N_v(s,v)\big]q_s
       -D_s N(s,v)c e^{\gamma(s-v)} .
\end{aligned}
$$
Indeed, before expanding, the derivative with the opposite sign is $\lambda r^2/2+J H+\lambda J^2/2-bqW_v$. The mixed terms in $B\Delta$ cancel. Differentiating $F$ in $v$ and subtracting $(N B)_u$ gives precisely $K$, using $N_u=-a\rho d/2$. The term $m C_v(d-\beta z)q/b$ is nonnegative since $y^p-z^p$ and $q$ have compatible signs.


## 4. The terms outside the integral

Abbreviate $U=\lambda D_0 L$ and $V=\lambda^2 D_0 T$. Write
$$
 A=\frac{\lambda}{2}(D_0 u+E),\qquad
 E=d_0\int_0^u (e^{ps}-1)\,ds\ge0.
$$
Replacing $A$ by just its linear term in $mGA$ and combining with the last term of the first line in (5) gives
$$
 \frac{m\lambda D_0}{2}
 \left[L+\lambda M_u T+\lambda(1-M_u)Cu\right]\ge .45 U+.44 V .
$$
In fact $|Cu|\le2L+T$. For $|u|>1$, use $|Y|>1/2$ and $|C|\le1$. For $|u|\le1$, use $u^2\le2L$, $C^2\le1.03T$.

When $G<0$, we must pay for $E|G|$.

* For $u\ge0$ one has $E\le d_0(Y-u)\le d_0 L/2$ and $|G|\le1$. The second comparison follows by integrating the chord of the convex function $e^{ps}-1$.
* For $u<0$, $E\le |u|(d_0-d)\le |u|[|\Delta|+d_0\max(C,0)]$, using $1-\hat y^p\le1-\hat y$ if $\hat y\le1$. If $C>0$, then $|G|\le |Y|$ here. Use $a|u|\le.5$ on the other summand.

In all cases
$$
 \frac{m\lambda}2 E G\ge -.25 U-.25\Delta G/b ,
$$
since $\Delta G\ge0$. Also
$$
 aA^2/2\le .075 U+.04 G^2. \tag{6}
$$
For $u\le0$, $|A|\le\lambda D_0 |u|/2$ and $a|u|/|Y|\le a+a|u|\le.572$ by $t/(1-e^{-t})\le1+t$. For $u>0$, $A\le\lambda D_0 Y/2$. When $y\le3$ use $Y\le2u$, and when $y>3$ use $G\ge Y/2$.

For the remaining mixed term we claim
$$
 |A_v\Delta q|\ \text{when } A_v\Delta q>0
 \quad\le\quad \lambda\Delta^2/(2b)+.01\Delta G/b+.001(U+G^2). \tag{7}
$$
If $v<u<0$, $G<0$ and $|G|\ge1-y$. Then $|A_v|\le(\lambda/2)\rho d_0 |u|\le\lambda(1-y)/2$ by $t e^{-t}\le1-e^{-t}$ at $t=\rho|u|$. Since $b|q|<.005$ this proves (7) in that case. If $u<0$ and $u<v$ with the adverse sign, $\Delta>0$ is required, so $y>\hat y$ and $v>0$. Hence $|u|<.04$ and $v\le .03$.

For this last case and all $u\ge0$ apply the square inequality
$$
 |A_v\Delta q|\le\lambda\Delta^2/(2b)+b A_v^2 q^2/(2\lambda).
$$
For $u\ge0$ the last cost is at most
$$
 \frac{a h^2\lambda^4}8\,\rho^2 d_0^2 Y^2 (u-v)^2
 \le .00001\lambda^4 D_0 Y^2 ,
$$
since $|A_v|\le\lambda\rho d_0 Y/2$, $\rho^2 d_0 v^2\le1$ by $t^2 e^{-t}\le1$ for $v\le0$ and the upper bound on $v$ otherwise, and $a u^2\le1$. Use $Y^2\le2L$ when $y\le3$, and $Y^2\le4G^2$ otherwise. If $-.04<u<0<v$, use instead $|A_v|\le\lambda\rho d_0 |u|/2$, $|u-v|\le.07$ and $u^2\le2L$. The zero cases have no adverse term.

Combining these estimates, the right side of (5) **before subtracting the integral** is bounded below by
$$
 \lambda r^2/(2b)+.92G^2+.12U+.44V . \tag{8}
$$

## 5. Integral cost when $u<v$

We show $q\int_v^u K(s,v)\,ds\le .04(U+V)$. On the whole interval $s\le v\le .03$, one has $N\ge0$. In fact $A_v(s,v)\le0$ for $s\le0$. When $0<s\le v$, use $C_v\ge\rho\beta/2.07$ and $b A_v(s,v)\le(a/2)\rho d_0(e^s-1)$. Further,
$$
 N_v=m C_{vv}-b\rho A_v\ge-b\rho \max(A_v,0).
$$
The bracket in the first term of $K$ is at most $e^s$ since $D_s\le1.03$, $C\le .03$ and $\lambda\le1$. As $q_s\le0$, (2) now implies
$$
 K(s,v)\le 1.1 \rho d_0 e^s .
$$
Indeed $d_s\le1.03d_0$, and the only extra positive contribution is at most $1.03(a/2)\rho^2 d_0(e^s-1)|q_s|$ when $0<s\le v\le .03$.

The cost is at most $1.1 h\lambda^2 \rho d_0(v-u)(z-y)$. When $v\le0$ the product of differences is at most $L$. When $v>0$, use
$$
 (v-u)(z-y)\le 3L+2.1 v^2 .
$$
To see this for $u<0$ expand the product. One cross term $|u|(z-1)$ is bounded by $1.03L$ if $|u|\ge1$, since $v\le.03$ and $|Y|\ge1/2$. If $|u|<1$, bound it by $1.03(2L+v^2)/2$. The other term $v|Y|$ is at most $(L+v^2)/2$ by $Y^2\le L$. The direct term $v(z-1)$ is at most $1.03v^2$. For $0\le u<v$ just use $v(z-1)$. The desired $.04(U+V)$ bound now follows from (3) and $\lambda\le1$.

## 6. Integral cost when $u>v$

Put $l=u-v>0$. We first handle $y\le3$. Throughout the interval,
$$
 K(s,v)\le 5\rho d_0 e^s + 14\rho^2 d_0 D_0 h\lambda^2(s-v). \tag{9}
$$
Here are details. One has $d_s\le3d_0$, $D_s\le3D_0$, and $N\le2.25\rho d_0$, $N_v\le2.25\rho^2 d_0$ by (1) and $C_v\le2\rho d_0$. The positive part of $-N$ is at most $(a/2)\rho d_0(e^s-1)_+\le .072\rho d_0$. Since $\lambda D_s\le2.1$, the two terms with $-N$ contribute at most $.073\rho d_0 e^s$ when $s\ge0$, and are nonpositive otherwise. For $s\le0$, the bracket multiplying $\rho d_s$ is at most $e^s$ because $D_s\le1.03$. Use $D_s\le\max(1.03,e^s)$ for $s\ge0$. If $e^s\le1.03$, the bracket is at most $e^s$. If $1.03<e^s\le3$, the bracket is at most $2e^s-1.485\le1.505 e^s$. This proves (9).

We need the comparison
$$
 \rho d_0 l(y-z)\le D_0(2L+10T) . \tag{10}
$$
When $0\le v<u$, use $l\le u$ and $y-z\le Y$. When $v<u\le0$, use $l\le |v|$, $y-z\le1-z$ and $\rho d_0(1-z)\le2 D_0|C|$ by (3), $d_0/D_0\le\beta$ and $\rho(1-z)\le1-z^\rho$. For $v<0<u$, expand $l(y-z)$. The direct terms are $L,|v|(1-z)$. The cross term $u(1-z)$ is at most $[L+|v|(1-z)]/2$. If $|v|\le1$, $|v|Y\le L/2+v^2$ by $Y\le2u$. If $|v|\ge1$, $|v|Y\le2|v|$. In either case use
$$
 \rho d_0\min(v^2,|v|)\le 3.2 D_0 T
$$
by (3) and $1-e^{-t}\ge(1-e^{-1})\min(t,1)$ for $t\ge0$. This proves (10).

Also
$$
 \rho^2 d_0 l^3\le4(1.2 L+2T)
$$
since $l\le u_++v_-$, with $u_+=\max(u,0)$, $v_-=\max(-v,0)$, $u_+^3\le1.1 L$ for $y\le3$, and $\rho^2 d_0 v_-^3\le2T$ by (3) and $t^2\le e^t-1$. Thus (9) and (10) give an integral cost at most $.053U+.26V$.

### The part with $y>3$

Here $G\ge y-2\ge y/3$. We still have $N\le2.25\rho d_0$, $N_v\le2.25\rho^2 d_0$. The bracket multiplying $\rho d_s$ in $K$ is at most $2.1 e^s$ because it is at most $e^s$ for $s\le0$ and at most $e^s+1.1$ otherwise. With $d_s=d_u e^{-p(u-s)}$ and $d_u=\beta y e^{-\rho l}$, the resulting cost is at most
$$
 2.1h\lambda^2 \rho l\, y^2 e^{-\rho l}\le .097 G^2 .
$$
The positive part of $-N$ vanishes for $s\le0$ and is at most $(a/2)\rho d_0 e^s$ otherwise. The costs involving $-N$ therefore sum to at most $.27 a y^2 h\lambda^2 l\le .010 G^2$, using $al\le.75$.

The remaining contribution is at most
$$
 2.25 h^2\lambda^4 \rho^2 d_0
 \left[\alpha l^3/2+2d_u l^2\min(l,1/p)\right], \tag{11}
$$
where $1/0=+\infty$. For the first term use $\rho^2 d_0 l^3\le4(1.03 Y^2+2T)$ by $u^3\le Y^2$, which follows from $Y\ge u(1+u/2)$. Since $\alpha\le D_0$ and $Y^2\le4G^2$, this costs at most $.001(G^2+V)$. For the second term at $p\le1/2$ use $l^3e^{-\rho l}\le216e^{-3}<11$, $d_0\le1.03$ and $y\le3G^2$. For $p\ge1/2$, use $1/p\le2$, $\rho^2 d_0 l^2\le2(1.03u^2+1)\le 3y$ since $u^2\le y$, and $d_u\le y$. In either case the second term costs at most $.007 G^2$. This proves an upper bound $.12G^2+.001V$ on the entire cost in this part.

## 7. Strict decrease and convergence

Combining (8)–(11) and the estimate for $u<v$ gives, including $u=v$ by continuity,
$$
 -\mathcal E'/b\ge \lambda r^2/(2b)+.80 G^2+.06 U+.17 V .
$$
For each fixed set of positive parameters, $D_0>0$. Zero drift thus forces $r=0$, $y=1$ and $z=1$ because $C$ has the sign of $v$. Hence $x=1$. The differentiable energy has a minimum on the compact positive omega-limit set. A strictly negative derivative there would be impossible. The equilibrium therefore belongs to the set. Local asymptotic stability implies convergence of the original solution and Lyapunov stability. No coercivity of the energy outside the limit set is needed.

This proves the stated theorem for the autonomous ODE. The unrestricted question remains open.

