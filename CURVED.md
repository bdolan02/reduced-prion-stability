# A joint interval of rates and saturation, for every coupling and power

**Theorem.** Consider [the autonomous equations](NOTE.md) with $R_0>1$. The endemic equilibrium is Lyapunov stable and attracts every positive forward solution whenever
$$
 a=\delta/\mu\ge1/10,\qquad \gamma\ge1/10,\qquad
 0\le\beta=\frac{\omega M_pQ_\ast}{1+\omega M_pQ_\ast}\le1/2 .
$$
This includes **all** $p\ge0$ and $b=Q_\ast/V_\ast>0$. In particular it removes the lower bound on $b$ in [the capped weight result](CAPPED.md). The [two-sevenths theorem](SECANT.md) separately allows unrestricted saturation and $\gamma$ at $a\ge2/7$.

The [extensions](REGIONS.md) reach $\beta=7/10$ and allow all admissible saturation for $\gamma\ge1/2$. This is a computer-assisted written proof. A change of the weight lets us eliminate $p$, $b$ and $z$ from the last inequality, then bound a three-variable function on a compact box. The [checker](curved.py) uses only integer arithmetic. There is no Lean proof of this theorem.

## 1. A coefficient with a controlled logarithmic derivative

Use [SECANT, Sections 1–2](SECANT.md) for the normalization, the compact positive omega-limit set, local stability and the preliminary cases. It remains to consider
$$
 1/10\le a<1,\quad 1/10\le\gamma<1-p,\quad p\ge0,\quad 0<\beta\le1/2 .
$$
Write $d=1-p$, $\lambda=a/b$, $\alpha=1-\beta$, $D=\alpha+\beta y^p z^d$, $D_1=\alpha+\beta z^d$. Recall
$$
 m(y)=\frac{y^\gamma-1}{y-1},\quad m(1)=\gamma,\qquad
 D V_0'=(x-1)(y^\gamma-1)-R,\qquad
 \frac RD=\left(\frac1{D_1}-\frac1D\right)(y^\gamma-1)+
 \left(1-\frac1{D_1}\right)(z^\gamma-1).
$$
Both summands in $R/D$ are nonnegative. Use the same energy as SECANT for $x\ge1$. For $0<x<1$ put $X=1-x$, $Q=X^2/x$, $t=y^{1/10}$, $c=39/10$, $M(t)=\sum_{i=0}^9t^i$. Set
$$
 g(y)=\frac{c\,t\,m(y)}{10\gamma}\quad(t\ge1/2),
 \qquad g(y)=g(2^{-10})\quad(t<1/2),
$$
$$
 H(s,y)=\frac{m(y)}{1+\lambda s g(y)},\qquad
 U=\int_0^X\frac{sH(s,y)}{1-s}\,ds,\qquad V=V_0+U/b .
$$
Write $h=\lambda Xg$, $w=h/(1+h)$, $J=1+h$, $H_\ast=m(y)/J$. We will use
$$
\begin{aligned}
 0<g\le1 &\quad(y\le1),\\
 g\ge g_0(t)&=\begin{cases}ct/10,&1/2\le t\le1,\\ct/M(t),&t\ge1,\end{cases}\\
 g(1-y)&\le G(t)=ct(1-t)\quad(t\ge1/2).
\end{aligned} \tag{1}
$$
Indeed $(y^u-1)/u$ increases with $u>0$ by convexity in $u$. On $1/2\le t\le1$ this gives $g\le ct/M(t)$, and the reverse holds above one. For $1/2\le t\le2/3$, $M(t)/t\ge4(1-(2/3)^{10})>c$. For $t\ge2/3$, already $1/t+1+t+t^2+t^3+t^4$ is increasing and exceeds $c$ at $2/3$. The lower bound on $g$ below one uses $m(y)\ge\gamma$.

Let $\ell=-ym'(y)/m(y)$. For all $y>0$,
$$
 0\le\ell\le\frac{t M'(t)}{10 M(t)} .
$$
In fact $\ell=y/(y-1)-\gamma/(1-y^{-\gamma})$ decreases with $\gamma$ by $\exp u\ge1+u$, and $m=1/M(t)$ at $\gamma=1/10$. Use continuity at one. The upper bound is increasing in $t$ since the derivative of the weighted mean of $i$ in $\log t$ is the variance. For $t\le1/2$ it is at most $1/10$ by the geometric series.

Write $T=-yU_y/(QH_\ast)$ and define
$$
 I_n=(1+h)\int_0^1\frac{x v}{(1-Xv)(1+hv)^n}\,dv,\qquad n=1,2 .
$$
Differentiating at fixed $s$ gives $-yH_y/H=(\ell+\lambda s g/10)/(1+\lambda s g)$ above the switch and $\ell$ below it. Thus
$$
 T=\begin{cases}\ell I_1,&t<1/2,\\
 I_1/10+(\ell-1/10)I_2,&t\ge1/2.\end{cases} \tag{2}
$$
In particular $T\ge0$. The energy is locally Lipschitz. Both formulas agree in value for $g$ at the switch, where $y'=0$ almost everywhere on the level set. At $x=1$ the added terms vanish to second order. We may use the derivative inequalities almost everywhere on trajectories.

## 2. The region $D\le x<1$

The exact derivative is [SECANT (8)](SECANT.md) with the present $H$. The transport term has sign $D-x$ or vanishes. If $y\ge1$ use $H_\ast\le\gamma$, $R\ge\gamma(1-D)^2$ and $X\le1-D$ as there. For $y<1$ the comparison in SECANT (9) gives
$$
 \frac{DV'}{JH_\ast}\le X(1-D)-R/m(y)-C DQ,\qquad
 C=\frac{1+\lambda-\lambda xg}{J}\ge1
$$
by (1). SECANT (4) suffices except when $y<z<1$. In this last case it suffices to prove
$$
 R/m(y)>(1-\sqrt D)^2,\qquad
 (1-\sqrt D)^2-X(1-D)+DQ=(x-\sqrt D)^2/x . \tag{3}
$$

Put $u=z^{1/10}$, $v=z^d$, $P=1-D_1=\beta(1-v)>0$, $q=D/D_1$ and $\Delta=1-D$. Then
$$
 R/m(y)=(1-q)(1-y)+qP(1-z^\gamma)/m(y).
$$
At fixed $y,z,v$, this affine expression in $\Delta$ has slope at least $1-y$, since $(1-z^\gamma)/m(y)\le1-y$. Over $P\le\Delta\le\beta(1-y)$, the derivative of $(1-\sqrt{1-\Delta})^2$ is
$\Delta/[\sqrt{1-\Delta}(1+\sqrt{1-\Delta})]<1-y$.
It suffices to prove the strict comparison at $\Delta=P$. As in SECANT (4), $(1-z^\gamma)/(1-y^\gamma)$ increases with $\gamma$ here. Hence $(1-z^\gamma)/m(y)\ge (1-u)M(t)$. Since $v\ge z$, it is enough that
$$
 M(t)>\frac{\beta M(u)}{(1+\sqrt{1-\beta+\beta u^{10}})^2}. \tag{4}
$$

The right side is at most $5\beta/2$. Indeed with $s=u^{10}$ we have $M(u)\le(11+9s)/2$ by the chords of $u^i$ as a function of $i$ between 0 and 10. Concavity gives $\sqrt{1-\beta+\beta s}\ge 7/10+3s/10$. The difference between $(5/2)(7/10+3s/10+1)^2$ and $(11+9s)/2$ is $(1-s)(69-9s)/40$. Thus (4) holds for $\beta\le2/5$ or $t\ge21/100$, since $M(t)>1$ and $M(21/100)>5/4$.

For $\beta>2/5$ the maximum $Y$ of $y$ on the limit set satisfies $Y^{1/10}\le23/10$. Indeed when $\lambda\le10$ the bound $Y\le(1+\lambda)/a$ in SECANT suffices. Otherwise [the two ratio bounds](DIFFERENCE.md) give
$$
 Y\le(1+1/(\beta\lambda))((1+1/\lambda)/\alpha)^{1/\gamma}
 \le (5/4)(11/5)^{10}<(23/10)^{10}.
$$
On complete trajectories $z^\gamma$ is the exponential average of $y^\gamma$ at rate $\gamma$. Its past input at lag $s$ is bounded above by $\min(Y,y\exp s)^\gamma$. Splitting at $\log(Y/y)$ gives $z^\gamma\le y^\gamma(1+\gamma\log(Y/y))$. By concavity,
$$
 u\le t(1+\log((23/10)/t))<18/25\qquad(t<21/100),
$$
since the bound is increasing and $\log(230/21)<12/5$ by the exponential series. Now $M(u)<25/7$, so the right side of (4) is less than $(25/14)/(17/10)^2<1$. This proves (3).

## 3. The region $D>x$, $x<1$

Let $\rho=1-x/D\in(0,1)$. Substituting (2) into the derivative, as in [CAPPED (2)](CAPPED.md), gives
$$
 \frac{DV'}{\lambda H_\ast D Q}
 =(1-\rho)g(1-y)+\rho(T/a-g/h)-1
 -\frac RD\frac{g}{m(y)}\frac{x}{w X}. \tag{5}
$$
Since $v(1+h)/(1+hv)\le1$, $I_2\le I_1\le1$. For $t<1/2$ we have $T\le1/10\le a$ and (5) is strictly negative.

For $t\ge1/2$ let
$$
 b_0(t)=\max(0,tM'(t)/M(t)-1),\qquad
 A=I_1+b_0(t) I_2-g_0(t)/h .
$$
Then $T/a-g/h\le A$ and $G(t)\le c/4<1$. If $A\le1$ this finishes the estimate. Otherwise put
$$
 L=A-G(t),\quad B=\frac{ct(t-1)}{wX},\quad
 E=\frac{ct}{5wX},\qquad
 C=L-(L-B)_+(1-t^{-10})_+ ,
$$
where $s_+=\max(s,0)$. In particular $C>0$. With $r=1/D_1$, the right side of (5) is at most
$$
 A-1-x\left(Cr+E(1-r)_+^2\right). \tag{6}
$$
To verify this, the term $L/D$ in the brackets is at least $Lr$ for $y\le1$. For $y>1$ combine it with the first summand of $R/D$ using $(y^\gamma-1)/(10\gamma)\ge t-1$ and $D\le yD_1$. This gives
$$
 L/D+B(r-1/D)\ge Cr .
$$
If $r<1$, $z^d=1+(1/r-1)/\beta\ge(2-r)/r$. Therefore
$$
 (z^\gamma-1)/\gamma\ge\log z\ge\log((2-r)/r)\ge2(1-r).
$$
This gives the second term in (6) from the second summand of $R/D$. For $r\ge1$ drop that summand.

For $C,E>0$ define
$$
 F(C,E)=\min_{0\le r\le1}\{Cr+E(1-r)^2\}
 =\begin{cases}E,&C\ge2E,\\ C-C^2/(4E),&C<2E.\end{cases}
$$
The bracket in (6) is at least $F(C,E)$ also when $r>1$. Thus it suffices that
$$
 A\le1\quad\text{or}\quad A-1<x F(C,E). \tag{7}
$$

For large $t$ use $I_1\le x(-\log x)/(1-x)\le\sqrt{x}$ as in [SMALL_UNIFORM (3)](SMALL_UNIFORM.md). Then $A\le9\sqrt x$. For $t\ge26$ and $A>1$, both $L$ and $B$ exceed $ct(t-1)$ and $E\ge ct/5$, so $F(C,E)\ge ct/5>81/4$. This proves (7) by completing the square.

## 4. The remaining scalar inequality

The [integer checker](curved.py) proves (7) for $1/2\le t\le26$, $0<X,w<1$. It covers closed boxes, with bounds extending to open endpoints as needed.

* Both integrals decrease with $X$. At fixed $X$, $I_1$ increases with $w$ and $I_2$ decreases. For the latter use $u=(1+h)v/(1+hv)$, which rewrites $I_2$ as the integral of $xv/(1-Xv)$ in $u$, with $v=(1-w)u/(1-wu)$. Thus $I_2\le\log(1+h)/h\le\sqrt{1-w}$, using $v\le1/(1+h(1-u))$ and the same logarithmic inequality as for $I_1$.
* Enclose each integral at those endpoints. The factor multiplying $v$ is $f(v)=x(1-w)^{n-1}/[(1-Xv)(1-w+wv)^n]$. It is convex by logarithmic differentiation. Integrating $v$ times the chords over $N$ equal parts gives the upper bound
$$
 \frac{f(0)+\sum_{i=1}^{N-1}6i f(i/N)+(3N-1) f(1)}{6N^2}.
$$
  Use the smaller of this and the square-root bounds above. At upper $w=1$ use the square-root bound for $I_1$ directly.
* Take the upper $t$ for $b_0$, the lower $t$ for $G$, and the upper $w$ for $-1/h$. Bound $g_0$ from below using the lower $t$ below one and the upper $t$ above one, since $M(t)/t$ increases there. No box straddles one. Replace $A$ by its upper bound already in (5), which is valid because $\rho>0$. With this replacement use a lower bound on $L$. For $t\ge1$, bound $B$ below using the lower $t$ and upper $w,X$. Use the upper $t$ for $(1-t^{-10})_+$. This bounds $C$ below, since it increases in $L$ and $B$. Bound $E$ below using the lower $t$ and upper $w,X$. Use monotonicity in both arguments of $F$ and the lower $x$ to finish.
* All scaled quantities use integer floors or ceilings in the indicated direction at scale $10^{10}$. Run `python3 -I -B curved.py`. The checker uses $N=16$ or $64$, bisecting if needed. An unresolved box, an exhausted subdivision budget or disabled assertions causes failure. [The recorded output](curved.txt) covers 4,783 leaves with shared faces in the first case. The other two cases check [the extensions](REGIONS.md).

A [second implementation](curved_replay.py) uses rational arithmetic, integrates each chord separately and evaluates the quadratic at its minimizing point. It also checks the numerical constants. Run `python3 -I -B curved_replay.py` to reproduce the [same leaf counts](curved_replay.txt). Both implementations use the same mathematical bounds and subdivision policy.

This proves strict decrease wherever $x\ne1$, almost everywhere along complete trajectories in the limit set. The minimum argument in [SECANT, Section 6](SECANT.md#6-conclusion-and-verification) now gives the theorem. These conclusions concern the autonomous mathematical model alone.
