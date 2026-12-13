# Global stability for $\delta/\mu\ge1/14$ at every positive coupling

13 December 2026 · Research by [bdolan02](https://github.com/bdolan02) with OpenAI Codex (GPT-6) · Computer-assisted mathematical argument for review

**Theorem.** For the autonomous limiting moment equations of [Pierre Gabriel (2015), equations (13)–(18)](https://arxiv.org/abs/1406.1807), assume the positive parameters and nonnegative saturation of the [original normalization](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/NOTE.md#1-statement-and-normalization) and $R_0>1$. If
$$
 \boxed{\displaystyle a=\delta/\mu\ \ge\ 1/14},
$$
then the positive endemic equilibrium is Lyapunov stable and attracts every positive solution. This holds for all $b=Q_\ast/V_\ast>0$, $p\ge0$, $\gamma>0$ and admissible saturation. In particular there is no nonconstant positive periodic orbit in that range.

The [previous theorem](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/THIRTEENTH.md) covers $a\ge1/13$. Here we prove the entire strip $1/14\le a\le1/13$. For example $a=0.072$ now needs no coupling restriction. The unrestricted question remains open. The result concerns the autonomous ODE only, gives no common convergence speed and has no Lean certificate.

Three changes allow the smaller endpoint. Below $y=1$ the product $tc(t)$ may increase even when its coefficient decreases. Above $y=1$ a bound on the previous unit of time pays for the correction in the energy when $D\le x$. When $D>x$ a bound on the second denominator remains useful even for a nonpositive coefficient of $1/D$ in the drift estimate.

## 1. Equations and compact trajectories

Use time scaled by $\mu$, $x=V/V_\ast$, $z=Q/Q_\ast$, $y=zW^{1/\gamma}$ and $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. The equilibrium is $(1,1,1)$ in these coordinates. The [earlier analytical cases](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/NOTE.md) leave only
$$
 1/14\le a\le1/13,\quad \lambda=a/b>0,\quad 0<\beta<1,\quad 0<\gamma<d=1-p\le1 .
$$
In this proof $\lambda$ always means the ratio. The equations read
$$
\begin{aligned}
 D&=1-\beta+\beta y^p z^d,\qquad D_1=1-\beta+\beta z^d,\qquad P=x/D,\\
 X&=1-x,\qquad k=1+\lambda X,\qquad
 x'=b(k-yP),\quad (\log y)'=P-1,\quad (z^\gamma)'=\gamma(y^\gamma-z^\gamma).
\end{aligned}
$$
Fix any positive initial condition. By the [orbit bounds and local analysis](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/FILTERS.md) its forward solution exists globally, its omega-limit set is compact in the positive octant, and the equilibrium is locally asymptotically stable. Each point of this set lies on a complete trajectory inside it. The sign comparisons below need only hold on those trajectories.

## 2. A single energy for each parameter choice

Let $t=y^{1/14}$ and $m=(y^\gamma-1)/(y-1)$ with $m(1)=\gamma$. Select a closed parameter cell of the common refinement in Section 5 containing $(\gamma,\lambda)$, and keep its pair of profiles fixed. If several cells meet at the chosen parameters, any one suffices.

* [Low rows](low_fourteenth.py) specify $10^4c(t)$ at evenly spaced knots from $1/5$ to one. Interpolate linearly between knots and extend constantly on either side. Set $F(t)=tc(t)$. Each row gives $F>0$ with $F'\ge0$ on every smooth piece.
* [High rows](high_rows.txt) give the same $10^4c(1)$, then $10^4M$, then $10^4\psi(1+i/100)$ from $i=0$ onward. Interpolate linearly and extend by zero off this interval. Both end values are zero and $\psi\ge0$. Put $\chi(X)=\min\{(\max(X,0)/M)^3,1\}$.

Define $L(v)=v-1-\log v$, $g=Fm/(14\gamma)$ and
$$
\begin{aligned}
 V_0&=\frac{L(y^\gamma)}{\gamma}
   +\frac{\beta}{\gamma}\int_1^{z^\gamma}\frac{v^{d/\gamma}-1}{1-\beta+\beta v^{d/\gamma}}\,dv,\\
 V_b&=V_0+\frac1b\begin{cases}
 U=\displaystyle\int_0^X\frac{s\,m}{(1-s)(1+\lambda s g)}\,ds & x<1,\\
 \gamma L(x) & x\ge1,
 \end{cases}\\
 \mathcal V&=V_b+\gamma\chi(X)\psi(t).
\end{aligned}
$$
This function is locally Lipschitz. The terms added to $V_0$ vanish at least quadratically at $x=1$. We use one-sided derivatives on all pieces, including both sides of $y=1$ and $X=M$. The right slope of $\psi$ at one need not be zero. A smooth coordinate has derivative zero almost everywhere on any fixed level set. Thus the estimates suffice for the almost-everywhere derivative of $\mathcal V$ along a trajectory, even for time spent on the joins.

Write $\theta=D/D_1$ and
$$
 R=(1-\theta)(1-y^\gamma)+\theta(1-D_1)(1-z^\gamma)\ge0 .
$$
Differentiation gives $D V_0'=X(1-y^\gamma)-R$. For $x\ge1$ the [unchanged calculation in Section 4](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/DIVIDED.md) yields $\mathcal V'\le0$ with strict decrease for $x>1$.

For $x<1$ put
$$
 \ell=-ym'/m,\quad \eta=tF'/F,\quad h=\lambda Xg,\quad J=1+h,\quad w=h/J,\quad Q=X^2/x,\quad H_*=m/J.
$$
Then $0\le\ell\le1$ since $m$ decreases and $ym$ increases, and $\eta\ge0$. Differentiating under the integral using $yg'/g=\eta/14-\ell$ gives
$$
 I_j=J\int_0^1\frac{xv\,dv}{(1-Xv)(1+hv)^j},\qquad
 14T=\frac{-14yU_y}{QH_*}=\eta(I_1-I_2)+14\ell I_2\ge0 .
$$
Here $I_1\ge I_2>0$. With $U_X=Xm/(xJ)$, substitution yields
$$
 \frac{D V_b'}m=
 \left(1-\frac{\lambda XT}{aJ}\right)\frac{X(x-D)}x
 -\frac{\lambda(1-g)}J DQ-\frac{\lambda X^2gy}J-\frac Rm . \tag{1}
$$
The extra derivative divided by $\gamma$ is $\chi(t\psi'/14)(P-1)+b\chi'\psi(yP-k)$.

## 3. Past identities

For a lag $s\ge0$, subscript $s$ denotes evaluation at time $\tau-s$. Since $k'=a(yP-k)$, the function $f=(k-ay)/(1-a)$ solves $f'=a(y-f)$. Boundedness for all past times implies
$$
 f=\int_0^\infty ae^{-as} y_s\,ds,\qquad K=k/y>a .
$$
With $H_0=a/(K-a)$, set
$$
 \nu=1-e^{-as} f_s/f,\qquad H=H_0 e^{-as} y_s/y,\qquad B=H_0+\nu-H .
$$
The fraction $\nu$ of the integral accumulated by lag $s$ increases from zero to one and stays strictly below one for finite $s$. Differentiation gives
$$
 \frac{ds}{d\nu}=\frac1{(1-a)H},\qquad
 \frac{dB}{d\nu}=\frac{P_s}{1-a},\qquad
 x_s=M_1-e^{as}(M_1-x-c_1B),\quad
 M_1=1+1/\lambda,\quad c_1=X+(1-ay)/\lambda . \tag{2}
$$
Indeed the bracket is $e^{-as}k_s/\lambda>0$ by $k_s=ay_s+(1-a)f_s$. Also $B(0)=0$, hence $H\le H_0+\nu$. Integrating the first equation gives
$$
 e^{as}\ge[1+(K/a-1)\nu]^{a/(1-a)}
 \ge (1+\rho\nu)^{1/13},\qquad \rho=(13K_{\min}-1)_+
$$
for any lower bound $K_{\min}$ on $K$. If $K_{\min}\ge1$, take $\rho=14K_{\min}-1$. In fact, multiplying the $a$ derivative of the middle logarithm by $(1-a)^2$ gives $\log r-(1-a)K\nu/(ar)\ge(K-1)\nu/r$ with $r=1+(K/a-1)\nu$.

## 4. Three sign estimates

For $x<1$ the following calculations exhaust the possibilities. Each certificate compares continuous intervals with outward bounds. Failed comparisons require a finer subdivision or cause that checker to fail.

1. For $y\le1$, the [low-side calculation](FOURTEENTH_LOW.md) applies (1). The proof uses the average of $y_s$ to restrict $x$ and sharpen the secant estimate for $D\le x$. For $D>x$ the instantaneous bound is supplemented by (2). A nonnegative derivative would force a contradiction to positivity or a finite lag at full integral mass.
2. For $y\ge1$ and $D\le x$, the [correction estimate](COST.md) keeps the positive coefficients in a series lower bound on $R/\gamma$. It reduces (1) to a quadratic comparison in $(x-D)/X$. Where that comparison alone fails, the putative nonnegative derivative bounds $D_1$ from below. A short backward comparison then sharpens the lower bound on $\lambda$ through $k=ay+(1-a)f$.
3. For $y\ge1$ and $D>x$, the [upper-side calculation](HIGH.md) uses (1) with $\eta=1$. The term involving $R$ gives a quadratic bound on $D_1$ even when the linear coefficient of $1/D$ is nonpositive. For the remaining boxes (2) contradicts positivity or gives bounded lag at full mass. The range $t\ge5$ is checked separately with a comparison independent of $t$.

Each of the three comparisons gives strict decrease in its stated domain. The two sides at $y=1$ refer to their respective derivatives. At $D=x$ the estimates with $D\le x$ apply.

## 5. Coverage and convergence

The [join program](join.py) refines all endpoints of $1000\gamma$ and $\lambda$ simultaneously. On each open cell it checks that precisely one low row and one high row apply and that their $10^4c(1)$ agree as integers. The first four entries of each row give the two pairs of endpoints, with zero or **None** as the infinite upper ratio endpoint. All row comparisons include their finite boundaries. Thus taking closures covers every required boundary point. The [join report](join.txt) matches 120 low and 136 high rows over 192 cells with 138 distinct pairs. The exterior $\gamma=0$ is used only in enclosures.

The [low checker](low_fourteenth.txt) covers 72,210 rectangles and 1,985,058 boxes. The [correction checker](cost.txt) treats 3,920 active segments. The [high checker](high14.txt) covers 17,691,798 boxes plus 683 boxes for the tail. See the [reproduction instructions](REPLAY.md).

On the compact omega-limit set, $\mathcal V$ is nonincreasing along complete trajectories by absolute continuity on compact time intervals. Any interval containing an interior point with $x\ne1$ has strict decrease by continuity of $x$ and the almost-everywhere estimates. Choose a minimum of $\mathcal V$ on this set. Its forward trajectory must stay at the minimum, thus $x=1$ throughout. From $x'=0$ we get $y=D$ and hence $y'=1-y$. Then $y\to1$ and the linear equation for $z^\gamma$ gives $z\to1$. The compact set contains the equilibrium. Local asymptotic stability now gives convergence of the original solution, together with Lyapunov stability. The coordinate change has a smooth inverse on the positive octant, completing the argument.

