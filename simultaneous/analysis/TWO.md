# Crossing the diagonal for very small rates

13 December 2026 · [bdolan02](https://github.com/bdolan02) with OpenAI Codex (GPT-6) · Written proof for review

**Theorem.** In the same positive autonomous problem of [Pierre Gabriel (2015)](https://arxiv.org/abs/1406.1807) with $R_0>1$ and the [normalization of ALL](ALL.md), the endemic equilibrium is Lyapunov stable and attracts every positive solution when
$$
 0<a\le10^{-10},\qquad 1\le\lambda=a/b\le2,\qquad
 0<c=\gamma/b\le1/200,\qquad 0\le\beta<1,\quad p\ge0 .
$$
The small threshold is chosen to make a backward comparison easy to verify. No sharpness is claimed. As in ALL take $0<\beta<1$ and $0\le p<1$ after the previous reductions, and work on the compact positive omega-limit set. All notation and equation references are from [ALL](ALL.md) unless redefined. In particular $m=1-a$, $\rho=1-p$ and $h=.0051$. All finite decimals are exact rationals.

## 1. State and graph bounds

In Section 1 use $S\le1+1/\lambda\le2$, $M=3/a$ and $D\le2.1$ in place of $\lambda D\le2.1$. Here $a\log M<10^{-8}$ and $a\log^2 M<10^{-6}$ by monotonicity. At the proposed maximum $Z>1.03$ the intercept is at most $c(3+1+1/\lambda)\le .025$ and $\lambda\gamma\log M<.003$, so the same argument proves $z\le1.03$. On an excursion below $1/5$ the comparison for $x$ uses $1+.8/\lambda\ge1.4$. Hence
$$
 -a\min u\le a\log5+1-\frac{.37}{1.03}\log(1.4/.37)<.55 .
$$
At extrema of $z$ we have $u=v$. Thus $a|u-v|\le .56$, $.99\le M_s\le1.01$, $|q_s|\le h|s-v|$, $c e^{\gamma(s-v)}\le h$ between $u$ and $v$. If $D>2.1$ at its maximum then $P<2/2.1$ and $p>0$. As before $.7/21<pu(1-P)\le ha u^2$ is impossible. This gives $D_s\le2.1$ between $u$ and $v$.

Keep the same equation for $\hat y$ and $C$. Now $.94\le\hat y\le3$, $d_*\le3d_0$, $R=\lambda d_*/\hat y\le2.2$. The existence proof is unchanged since $\lambda(z-1)\le.06$. We have
$$
 0<C_v\le3\rho d_0,\qquad |C_{vv}|\le \rho C_v,\qquad
 C^2\le1.03T .
$$
Indeed $|1-pR^2|\le(1+pR)^2$ for $R\le2.2$, since $pR(R-2)\le.44$. The graph bounds corresponding to (3) are
$$
 \rho d_0v^2\le3\lambda^2D_0T\quad(v\ge0),\qquad
 \beta(1-e^{\rho v})\le(1+\lambda)|C|\quad(v<0).
 \tag{14}
$$
For the first, along $[0,v]$ use $C_v\ge \rho\beta/(1+1.1\lambda)$ and $1.03(1+1.1\lambda)\le3\lambda^2$. The second follows from $\hat y^p-1\le\lambda|C|$.

## 2. Bounding a large excursion where the graph bends downward

The sign $C_{vv}\ge0$ used for $u<v$ in ALL can fail here. We prove the following replacement on the limit set.
$$
 C_{vv}(v)<0\quad\Longrightarrow\quad u\ge-17 .
 \tag{15}
$$
Indeed $pR^2>1$ implies $p>.2$. We also have $d_0\ge1/4$. If $v\le0$, then $1\le\hat y<\lambda\sqrt p\,d_*\le2$ and $d_*>1/2$, so $d_0=d_*/\hat y^p\ge1/4$. For $v>0$ use $d_0\ge d_*>\hat y/2\ge .47$.

Suppose $y<1/2$ at this point. Follow its complete trajectory to the past entry at $y=1/2$. On such an excursion the comparison of Section 1 with $S-b/2$ gives $x\ge1.25(1-e^{-at})$ after elapsed time $t$. After $4/a$ this implies $u'>.15$. A stay extending indefinitely into the past is impossible, and the elapsed time up to the point is at most $10/a$ by $au\ge-.55$ and $u\le0$. While $u\le0$, the derivative of $l=-\log d_0$ in backward time is $\rho bq\le hb\max(l,0)$. Thus on this whole past segment $l\le(\log4)e^{10h}$ by comparison. In particular $d_0>.23$.

At entry we claim $x>\alpha+.04$. Otherwise continue backward while
$$
 x\le\alpha+.06,\qquad d_0\ge .2,\qquad 1/2\le y\le e^{12}.
$$
There $D\ge\alpha+.1$ and $P\le1-.04/1.1$. Thus $u$ increases in backward time at speed greater than $.03$. The interval lasts at most $425$ time units. The backward derivative of $x$ is at most $b(3+e^{12})$, giving an increase below $.02$. That of $l$ is at most $hb(12+\log5)$, which prevents contact with $d_0=.2$. Contact with $y=e^{12}$ is also impossible since $d\ge.2 e^{2.4}>2.1$. These exhaust the ways to leave the interval, proving the claim.

Throughout the excursion up to our point, $x$ cannot fall through $\alpha+.04$. At that level $D\ge\alpha+.2y$, so $yP\le1$, and $1-\alpha-.04=\beta-.04>0$ since $d_0\ge1/4$ at the selected point and $z\le1.03$. Hence $x'>0$ there. At $u=-17$ one has $d\le1.03 e^{-3.4}<.04$, so $u'>0$. This proves (15).

## 3. Modified energy

Put
$$
 \theta=.65,\quad k=\theta\lambda,\quad j=2k-\lambda=.3\lambda,\quad
 w=b(\lambda-k)=.35a,\quad n=1-2w.
$$
Take $A=k\int_0^u D_s\,ds$ and retain $G,B,\Delta,N,r,J,H$ with this $A$. Use
$$
 W_u=F=DH+kD J=D[G-wB+k\Delta+Nq],\quad
 W_v(v,v)=N(v,v)B(v,v)+m C_v(d_v-d_*)/b+n k\lambda D_0 C/c.
$$
Here again $d_v=\beta z$. Substitution into $\mathcal E=r^2/(2b)+W$ yields
$$
\begin{aligned}
 -\mathcal E'/b={}&(\lambda-k)r^2/b+(1-w)G^2+n GA-w A^2
                  -n k\lambda D_0 Cq/c\\
 &+\Delta G/b + k\Delta^2/b+j\Delta B
   +m C_v(d-\beta z)q/b-A_v\Delta q-q\int_v^u K(s,v)\,ds,\\
 K(s,v)={}&\rho d_s\big[e^s-1+(\lambda-k)C+k(2D_s-1)+bjB(s,v)\big]\\
 &-N(s,v)\big[e^s+jD_s+D_sc e^{\gamma(s-v)}\big]
    +[\rho d_sN(s,v)+D_s N_v(s,v)]q_s .
 \tag{16}
\end{aligned}
$$
Indeed the unexpanded expression for $-\mathcal E'$ is $(\lambda-k)r^2+JH+kJ^2-bqW_v$. Differentiating $F$ in $v$ and subtracting $(NB)_u$ gives $K$ using $N_u=-bk\rho d$. The extra term $-jD_sN$ will be useful when $p$ is small.

## 4. Terms outside the integral

As in ALL use $U=\lambda D_0 L$, $V=\lambda^2D_0 T$. Split $A=k(D_0u+E)$ with the same $E\ge0$. The linear part of $n GA$ together with the diagonal term yields
$$
 n k D_0[L+\lambda M_u T+\lambda(1-M_u)Cu]
 \ge .62U+.63V .
$$
This uses $|Cu|\le2L+T$ and $\lambda\le2$. Since $\Delta G\ge0$, the adverse part of $j\Delta B$ costs at most
$$
 k\Delta^2/(4b)+(b j^2/k) A^2 .
$$
Including $wA^2$, the coefficient of $A^2$ is below $.49a$.

For $u\le0$, $a u^2\le .551L$, so $.49a A^2\le .24U$ using $\lambda D_0\le2.06$. For the nonlinear part, the argument of Section 4 of ALL uses here
$$
 E\le |u|(|\Delta|+d_0\lambda C_+),\qquad
 n k EG\ge -.36\Delta G/b-.04U .
$$
Indeed $\theta a|u|\le.65\cdot.55$ and $\lambda C_+\le.06$. If $C>0$ and $G<0$, use $|G|\le |Y|$.

For $u>0$, $A\le k D_0Y$. When $y\le4$, $Y\le2.2u$ by convexity. For $y>4$, $G\ge y-3\ge y/4$. Thus $.49a A^2\le .001(U+G^2)$. If $G<0$, then $y<\hat y\le3$, so $Y\le2u$ and $E\le d_0(Y-u)\le.46d_0 Y$ by $\log3>1.08$ and monotonicity of $u/Y$. Consequently
$$
 n k EG\ge -.25G^2-(.46k d_0Y)^2\ge -.25G^2-.37U .
$$

The analogue of (7) is
$$
 A_v\Delta q\le k\Delta^2/(2b)+.01\Delta G/b+.001(U+G^2).
$$
For $v<u<0$, $|A_v|\le k(1-y)\le k|G|$ and $b|q|\le .56h$. For $u<0$ and $u<v$ with adverse sign, $y>\hat y$ forces $-.07<u<0<v\le .03$. Use the square inequality with remainder $b A_v^2 q^2/(2k)$ and $|A_v|\le k\rho d_0 |u|$, $u^2\le2L$. For $u\ge0$ use the same square inequality with $|A_v|\le k\rho d_0 Y$ and
$$
 a\rho^2d_0(u-v)^2\le 2(1.03\cdot10^{-6}+a),
$$
as $\rho^2 d_0 v^2\le1$. The cases $y\le4$ and $y>4$ then use $Y^2\le2.2L$ and $Y^2\le16G^2$, respectively.

The term $m C_v(d-\beta z)q/b$ is nonnegative. Combining all the estimates, the right side of (16) before the integral is bounded below by
$$
 (\lambda-k)r^2/b+.74G^2+.24U+.63V .
 \tag{17}
$$

## 5. Estimates for the kernel

Write $P_s$ for the sum of the first two terms in $K$ in (16), excluding the term multiplied by $q_s$. When $s\le0$, we have $N\ge0$, $B\le.06$ and $D_s\le1.03$. Hence
$$
 P_s\le \rho d_0 e^s+.4\rho d_0 e^{ps}\,\mathbf 1_{\{p>.18\}} .
 \tag{18}
$$
In fact the constant part inside the first bracket is at most $-1+.021+1.3(2.06-1)+.3a\cdot.06<.4$. For $p\le.18$, $N\ge m C_v\ge.70\rho d_0$, since $\hat y^p\ge.94^{.18}$ and $1+pR\le1+.18\cdot2.2$. Using $-jD_sN$ and $d_s\le d_0$, the constant part is then bounded above in units of $\rho d_s$ by
$$
 -1+.021+\lambda[.65(2D_s-1)-.21D_s]+.3a\cdot.06<0
$$
at its maximum $D_s=1.03$, $\lambda=2$.

When $s\ge0$, $B\le(1+1.3\cdot1.03)e^s$, and $(-N)_+\le a\theta\rho d_0 e^s$. The first bracket in (16) is at most $(1+10^{-8})e^s+3.19$ by $D_s\le2.1$. In particular:

* For $0\le s\le v\le .03$ we have $D_s\le1.03$, $d_s\le1.03d_0$ (using $e^s\le z\le1.03$), and $N\ge0$ by $C_v\ge\rho\beta/3.2$. The first bracket is at most $e^s+.401$, giving $P_s\le1.5\rho d_0 e^s$.
* For $0\le s\le u$ with $y\le4$, use $d_s\le d_0 e^s$ and the bound on $(-N)_+$ to get $P_s\le8\rho d_0 e^s$. Indeed $4(1+10^{-8})+3.19<7.2$ and the cost of $(-N)_+$ is below $.01\rho d_0 e^s$.

On the entire interval, $N\le3.5\rho d_0$, $N_v\le3.5\rho^2d_0$ by Section 1, $a|s|\le.55$ and $N_v=m C_{vv}-b\rho A_v$.

### Case $u<v$

Now $N\ge0$ on this interval. In the term with $q_s\le0$, the adverse contribution is bounded above by $D_s(m(-C_{vv})_++b\rho(A_v)_+)|q_s|$. The part with $(A_v)_+$ is supported on $0<s\le v$ and costs at most $.01\rho d_0 e^s$ in $K$ because $b(A_v)_+\le a\theta\rho d_0(e^s-1)$ and $|q_s|\le.03 h$. For $p>.18$, the extra exponential in (18) integrates on the negative part to at most $(1-y)/p$ when $u<0$, using $y^p\ge y$. If $v\le0$ and $u<v$, bound $(v-u)(1-y)\le L$. If $v>0$, $1-y\le z-y$. Thus, leaving aside the negative curvature contribution, (14) and Section 5 of ALL bound the cost by
$$
 (1.6+2.23)h(3U+2.1\cdot3V)\le .06U+.124V .
$$

When $C_{vv}<0$, (15) gives $u\ge-17$. The remaining cost is at most
$$
 1.6h^2\rho^2d_0(v-u)^3\le .05 U+.001 V.
$$
Indeed $D_s\le1.03$ and $|C_{vv}|\le3\rho^2d_0$. Apply $(v-u)^3\le4(u_-^3+v_+^3)$ with $u_-=\max(-u,0)$ and $v_+=\max(v,0)$. Use $u_-^3\le290L$ from monotonicity of $t^2/(1-e^{-t})$ on $t>0$, and $v_+^3\le.03v_+^2$ with (14). This gives total cost at most $.11U+.125V$.

### Case $u>v$, $y\le4$

Write $\ell=u-v$. The comparison needed here is
$$
 \rho d_0\ell(y-z)\le2U+13V,\qquad
 \rho^2d_0\ell^3\le4(1.5L+3T).
$$
For the first estimate use the proof of (10). When $v<0$ one has
$$
 \rho d_0(1-z)\le 2\lambda^2D_0 |C|,\qquad
 \rho d_0\min(v^2,|v|)\le3.2\lambda^2D_0 T
$$
by (14), $1+\lambda\le2\lambda^2$ and $d_0/D_0\le\beta$. For $v<0<u$ the cross terms satisfy $u(1-z)\le[L+|v|(1-z)]/2$, and $|v|Y\le L/2+1.1v^2$ when $|v|\le1$. For $|v|\ge1$ use $|v|Y\le3|v|$. Thus the coefficient for $V$ is at most $3+3\cdot3.2$. The cubic bound uses $\rho^2 d_0 v_-^3\le3T$ by (14) and $t^2\le e^t-1$, and $\rho^2d_0u_+^3\le1.03\log(4)L$.

The extra exponential from (18) only contributes for $v<0$ and $p>.18$. Its integral without the factor $.4\rho d_0$ is at most $(1-z)/p$. As above, $\rho d_0\ell(1-z)\le .5U+3V$. For the term multiplied by $q_s$, $d_s\le4d_0$ and $D_s\le4 D_0$ yield the upper bound $28\rho^2d_0D_0 h(s-v)$. The total cost is therefore at most
$$
 8h(2U+13V)+2.23h(.5U+3V)+56h^2(1.5U+3V)
 \le .09U+.58V .
$$

### Case $u>v$, $y>4$

Here $G\ge y/4$. For the first bracket in (16) use $4.2e^s$ for $s\ge0$. For $s\le0$ use (18), retaining $\rho d_s e^s$ for the first term as its proof allows. Since $d_s\le d_u=\beta y e^{-\rho\ell}$, the cost from the main term is at most
$$
 4.2h\rho\ell e^{-\rho\ell} y^2\le .35G^2 .
$$
The extra exponential from (18) costs at most $2.23h\rho d_0\ell\le2.23h(1.03u+1)\le .10G^2$, using $\rho d_0v_-\le1$ and $y\le4G^2$. The contribution from $(-N)_+$ for $s\ge0$ costs at most
$$
 a\theta\cdot1.03\cdot(1+.6\cdot2.1+2.1h)y^2 h\ell/2
 \le .04 G^2
$$
since $a\ell\le.56$.

As in (11) the term with $q_s$ contributes at most
$$
 3.5 h^2\rho^2d_0\left[\alpha\ell^3/2+2d_u\ell^2\min(\ell,1/p)\right].
$$
Use $1/0=+\infty$. For the first term, $\rho^2 d_0\ell^3\le4(1.03Y^2+3T)$ and $\alpha\le D_0$ give a cost of at most $.004G^2+.001V$. For the second use $\ell^3 e^{-\rho\ell}\le216e^{-3}<11$ at $p\le1/2$, with $d_0\le1.03$ and $y\le4G^2$. At $p\ge1/2$ use $1/p\le2$, $\rho^2d_0\ell^2\le2(1.03u^2+1)\le3y$ and $d_u\le y$. In both cases the second cost is at most $.018G^2$. The total is bounded by $.52G^2+.001V$.

## 6. Conclusion

Subtracting the appropriate costs from (17), including zero cost when $u=v$, gives
$$
 -\mathcal E'/b\ge (\lambda-k)r^2/b+.22 G^2+.13U+.05V .
$$
This has strict sign away from the endemic equilibrium on the limit set. A minimum of the energy and the local stability result complete the proof as in Section 7 of ALL.

This covers ratios between one and two arbitrarily close to zero in both rates, with $\gamma$ up to $b/200$. It leaves the other parameter ranges of the general question unresolved except where covered by separate results.
