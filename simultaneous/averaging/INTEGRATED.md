# A quadratic energy with an integrated potential

**Theorem.** For the normalized [autonomous system](https://github.com/bdolan02/reduced-prion-stability/blob/ab4bf3c7f1c0f1664cbab15b8bbef7f66694d20b/NOTE.md) of [Pierre Gabriel (2015)](https://arxiv.org/abs/1406.1807), assume $R_0>1$ and
$$
 \boxed{\ 1/2\le a/b\le1,\quad 0<\beta\le1/2,\quad
 b>0,\quad 0<\gamma\le b/200,\quad p\ge0.\ }
$$
The endemic equilibrium is Lyapunov stable and attracts all positive solutions. This includes the entire ray $a=b$, $\gamma=b/200$, $\beta=1/2$. The proof treats all $0\le p<1$ together. The [separate energy for $p=0$](QUADRATIC.md) allows $\gamma\le b/100$.

Use the [earlier result for $p\ge1$](https://github.com/bdolan02/reduced-prion-stability/blob/ab4bf3c7f1c0f1664cbab15b8bbef7f66694d20b/NOTE.md) and the [uniform theorem for $a\ge1/12$](https://github.com/bdolan02/reduced-prion-stability/blob/ab4bf3c7f1c0f1664cbab15b8bbef7f66694d20b/TWELFTH.md) when $b>1/6$. Fix $0\le p<1$ and $b\le1/6$. We work on complete trajectories of the compact positive omega-limit set of an arbitrary solution, using the [positive orbit and local stability arguments](https://github.com/bdolan02/reduced-prion-stability/blob/ab4bf3c7f1c0f1664cbab15b8bbef7f66694d20b/FILTERS.md).

## 1. State bounds

Put $\rho=1-p$, $\alpha=1-\beta$, $\lambda=a/b$, $\sigma=\gamma/b$, $s=\log y$, $w=\log z$ and $r=s-w$. For a real argument $t$ define
$$
 d_t=\beta e^{pt+\rho w},\quad D_t=\alpha+d_t,\quad
 h_t=e^{\gamma(t-w)}-1,\quad Y_t=e^t-1+\lambda(D_t-1) .
$$
Subscripts in these four expressions denote the argument of the function. Write $d,D,h,Y$ for evaluation at $t=s$. With $P=x/D$ the equations are
$$
 x'=b[1+\lambda(1-x)-yP],\qquad s'=P-1,\qquad w'=h .
$$

The argument in [Section 1 of the quadratic proof](QUADRATIC.md#1-bounds-independent-of-the-size-of-the-rates) gives
$$
 x+by\le3,\qquad z\le1.51,\qquad w\le.42,\qquad
 b s_+\le .49,\qquad b s_-\le 7/4 . \tag{1}
$$
In detail, the estimates at a maximum of $x+by$ and at a maximum of $z$ use only $D\ge\alpha$. The latter uses the exponential average of $x\ge\alpha P$ at that time, where $\langle P\rangle\ge1$. In the low excursion argument $D\le1.26$ is needed only while $y\le1/4$, where it follows from $y^p z^\rho\le\max(y,z)\le1.51$. The filter for $z^\gamma$ gives $z\ge\min y$. Thus $b w_-\le7/4$ and, throughout the interval joining $w$ to $s$,
$$
 |\gamma(t-w)|\le.02,\qquad
 .98\,\gamma|t-w|\le |h_t|\le1.02\,\gamma|t-w| . \tag{2}
$$
Indeed $\gamma|r|\le\sigma(7/4+.49)<.012$, using $b w_+\le.42/6$. The exponential derivative on $[-.012,.012]$ lies between $.98$ and $1.02$.

Also $D\le3.5$. Otherwise at its maximum $P\le3/3.5=6/7$ and $p/7\le\rho h$ by differentiation. There $d>2.5$ implies $ps>1$ since $d\le .755e^{ps}$, and $\rho r=s-\log(d/\beta)<s$. Hence
$$
 1/7<1.02\gamma s^2\le1.02\sigma b\log^2(3/b)<1/7,
$$
a contradiction. For the last bound, $b\log^2(3/b)$ increases on $(0,1/6]$ since $\log18>2$.

## 2. Energy and reduction to a single integral

Put $v=x-D$, $j=P-1=v/D$, $\kappa=1/8$, $L=\lambda D+y+p d/b$ and
$$
 F(t,w)=bD_tY_t+\rho D_t d_t h_t .
$$
Choose a potential $W$ with
$$
 \partial_s W=F(s,w),\qquad
 \partial_w W(w,w)=\kappa b^2\lambda(D_0-1)/\gamma+\kappa b\rho w d_w .
$$
For example take $W(s,w)=\int_w^s F(t,w)\,dt+G(w)$ with $G'$ equal to $F(w,w)$ plus the prescribed partial derivative. Use
$$
 V=v^2/2+W(s,w)+\kappa b s v .
$$
Then $v'=-bY-bLj-\rho d h$. The potential cancels the terms containing $jY$ and $j h$. The $-\kappa b\rho s d h$ from the cross term combines with $\kappa b\rho w d_w h$ into the integral of $-\kappa b\rho h d_t(1+pt)$. Set
$$
 A=s(y-1),\quad B=w(z^\rho-1),\quad T=A+\beta B,\qquad H=h/\gamma-r\ge0 .
$$
Direct differentiation gives
$$
\begin{aligned}
 V'/b^2={}&-D(L-\kappa)j^2/b-\kappa s L j
 -\kappa[A+\lambda s(D-D_0)+\lambda\beta B]+R+I,\\
 R={}&\kappa\lambda(D_0-1)H,\\
 I={}&\rho\frac h b\int_w^s d_t
 \left[e^t+K_t+\rho(D_t+d_t)\frac{h_t}b-\sigma D_t e^{\gamma(t-w)}\right]\,dt,\\
 K_t={}&\lambda-1+2\lambda(D_t-1)-\kappa(1+p t) .
\end{aligned} \tag{3}
$$
The last term of the integrand gives a nonpositive contribution in both directions and will be dropped.

Since $L\ge1/4=2\kappa$, completing the square bounds the first two terms by
$$
 \frac{\kappa^2 b s^2 L^2}{4D(L-\kappa)}
 \le\frac{\kappa^2 s^2}{2}\left[b(1+2y)+p d/D\right]
 \le \tfrac12\kappa A.
$$
As before $|s|(1+2y)/|y-1|\le3(1+|s|)$. Also $p s^2 d/D\le1.51 A$, immediate for $s\ge0$. For $s<0$ use $d/D\le1.51 e^{-p|s|}$ and $p|s| e^{-p|s|}\le1-e^{-|s|}$. The coefficient check is $\kappa[3(1/6+7/4)+1.51]/2<1/2$. Since $s(D-D_0)\ge0$, (3) implies
$$
 V'/b^2\le -T/16+R+I .
$$
We show $R+I\le .06 T$.

## 3. Negative log ratio

Suppose $s<w$ and write $q=w-s$. For $w>0$ we have $w^2\le B/\rho$, $z^\rho-1\le.51\rho$ by convexity in $\rho$, and
$$
 q^2\le10A+2 B/\rho \quad(q\le4),\qquad
 A>.85q\quad(q>4).
$$
For the first bound, $s\ge-4$ gives $s^2\le5A$. For the second use $(1-.42/4)(1-e^{.42-4})>.85$. Since $H\le\gamma q^2/2$ and $\gamma q<.02$, these bounds imply $R\le .001T$ by the same constants as in the [quadratic proof](QUADRATIC.md#3-control-of-the-lag-terms). For $w\le0$ we have $R\le0$.

The contribution $I_e$ from $e^t$ is at most $\rho\sigma q d_w(z-y)$. For $w\le0$ use $q(z-y)\le A$. For $0\le s<w$ use $q(z-y)\le1.51w^2$. For $s<0<w$,
$$
 q(z-y)\le1.51A+2.51w(1-y)+1.51w^2
 \le2.765(A+w^2).
$$
Indeed $|s|\le(1+|s|)(1-y)$ and $z-1\le\min(.51,1.51w)$, giving $|s|(z-1)\le.51A+1.51w(1-y)$. Thus in all cases
$$
 I_e\le .011 A + .021\beta B .
$$

It remains to control $I_K+I_h$ from $K_t$ and $\rho(D_t+d_t)h_t/b$. Put $M=\int_s^w d_t\,dt$ and $u=pq$. An exact integration yields
$$
 \int_s^w d_t K_t\,dt
 =M\left[\lambda-1+\lambda(d_w+d-2\beta)
          -\kappa p w-\kappa\frac{u}{e^u-1}\right]. \tag{4}
$$
Use $u/(e^u-1)=1$ at zero. In fact $2\int_s^w d_t^2\,dt=(d_w+d)M$ and $w d_w-s d=pw M+q d$. Since $d_w+d+1-2\beta\ge0$, one may increase $\lambda$ to one in (4).

For $w\le0$, $d\le d_w\le\beta$, so the bracket is at most $\kappa p|w|$. The $h_t$ term is favorable. Since $pM=d_w-d\le d_w$ and $|w|e^w\le1-e^w$, this gives
$$
 I_K+I_h\le\rho\sigma q\kappa\beta(1-z)\le .001 A .
$$

For $w>0$ use $u/(e^u-1)\ge e^{-u}$ and $\kappa\ge.25\beta$. The bracket in (4) is at most
$$
 \beta[z-2+(z-.25)e^{-u}]\le .77\beta e^{-u},
$$
since $z\le1.51$. We have $M e^{-u}\le q d$. Also $h_t/b\le-.98\sigma(w-t)$ and $d_t\ge d$ on the interval. Consequently
$$
 I_K+I_h\le\rho\sigma q^2 d[.77\beta-.49\rho\sigma q(\alpha+2d)]_+ . \tag{5}
$$
For $q\le4$ use $d\le1.51\beta$ and $\rho q^2\le10A+2B$, giving at most $.015 T$. For $q>4$ maximize the quadratic in $\rho\sigma q$. As $d/(\alpha+2d)\le1.51\beta/(1+\beta)$ and $\beta^3/(1+\beta)\le1/12$, (5) is at most
$$
 q\frac{1.51\cdot .77^2}{4\cdot .49}\frac{\beta^3}{1+\beta}
 \le .045 A .
$$
This gives $R+I\le .057 T$ in all negative-ratio cases.

## 4. Nonnegative log ratio

Suppose $s\ge w$ and put $u=w_-$. By (2), $H\le1.02\gamma r^2/2$. For $w>0$ use $r^2\le s^2\le A$, and otherwise $R\le0$. Hence $R\le .001 T$.

For $w\le t\le s$ we have $d_t\le\beta e^t$, so
$$
 e^t+K_t\le e^t+(e^t-1)_++\kappa p t_- .
$$
First bound the contribution from $e^t+(e^t-1)_+$ by
$$
 1.02\sigma\rho r d\,[y-z+\mathbf1_{s>0}(y-1-s)] . \tag{6}
$$
We use $\rho r=s-\log(d/\beta)$ and $d\le3.5$.

* If $s\ge2$, then $\rho r d\le3.5 s+\beta/e\le3.7s$. Moreover $2y\le2.32(y-1)$. Thus (6) is at most $.044 A$.
* If $1\le s\le2$, the maximum of $d[s-\log(d/\beta)]$ over $d>0$ is $\beta e^{s-1}\le1.36$. Here $2y\le3.2(y-1)$, giving at most $.023 A$.
* For $0\le s\le1$ and $w\ge0$ use $r\le s$, $d\le2.72\beta$ and $2(y-1)\le4s$. This gives at most $.028 A$.
* For $0\le s\le1$ and $w<0$ use $d\le2.72\beta e^{-\rho u}$, $y-z\le1.72s+u$ and $y-1-s\le.72s$. We have $\rho u^2e^{-\rho u}\le B$ by $e^{\rho u}\ge1+\rho u$. Therefore
$$
 \rho e^{-\rho u}(s+u)(2.44s+u)\le4.16 A+2.72 B .
$$
This gives (6) at most $.038 T$.
* For $s<0$, $d\le\beta e^{-\rho u}$, $r\le u$ and $y-z\le u$, giving at most $.006\beta B$.

For the $\kappa p t_-$ contribution only $w<0$ matters. We have
$$
 \int_w^s d_t p t_-\,dt\le \beta e^{-\rho u} u,
$$
by integration up to $\min(0,s)$. Hence its contribution is at most $1.02\kappa\sigma\beta\rho(s_++u)u e^{-\rho u}\le .001 T$.

It remains to bound the contribution $I_h$ from $\rho(D_t+d_t)h_t/b$. Use $D_t+d_t\le7$, $d_t\le d$ and (2). If $p\le1/2$, integrating $t-w$ gives
$$
 I_h\le (7/2)(1.02\sigma)^2\rho^2 r^3d .
$$
For $p>1/2$ use $t-w\le r$ and $\int_w^s d_t\,dt\le d/p\le2d$ to get
$$
 I_h\le14(1.02\sigma)^2(\rho r)^2d .
$$
The bounds needed here are
$$
 \rho^2 r^3 d\le 14 A+36\beta B\quad(p\le1/2),\qquad
 (\rho r)^2d\le7 A+6\beta B.
$$

To check them when $s\ge1$ and $d\ge\beta$, use $\rho r\le s$, $s^2\le A$, $s^3\le2 A$ and $1/\rho\le2$ in the cubic case. If $s\ge1$ and $d<\beta$ write $m=\log(\beta/d)>0$. Then $\rho r=s+m$, $d=\beta e^{-m}$. Use $(s+m)^3\le4(s^3+m^3)$, $(s+m)^2\le2(s^2+m^2)$, $m^3 e^{-m}<1.4$, $m^2 e^{-m}<1$ and $A\ge1$. If $s<1$, use $r\le s_++u$, $d\le3\beta e^{-\rho u}$ and the same sum inequalities. For $w\ge0$ the bound on $d$ follows from $w\le s$, and for $w<0$ it follows directly from the definition. Besides $\rho u^2e^{-\rho u}\le B$, use $\rho^2u^3 e^{-\rho u}\le3 B$ by $(\rho u)^2\le3(e^{\rho u}-1)$.

Thus $I_h\le.004T$. The total in the nonnegative-ratio case is at most $.05 T$.

## 5. Conclusion and scope

In both cases $V'\le-b^2 T/400$. Equality $T=0$ forces $y=z=1$, and there $V'=-b(L-\kappa)(x-1)^2$. At a minimum of $V$ on the compact limit set the derivative cannot be negative. Therefore the equilibrium belongs to the set, and local asymptotic stability gives convergence of the original solution.

Run `python3 -I -B integrated.py` with `quadratic.py` in the same directory. The [auxiliary exact checks](integrated.py) and [output](integrated.txt) cover the derivative regrouping and rational inequalities. This is an AI-assisted written proof about the reduced autonomous equations. The unrestricted conjecture remains open. There is no Lean certificate.
