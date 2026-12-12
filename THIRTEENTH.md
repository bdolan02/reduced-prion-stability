# Global stability for $\delta/\mu\ge 1/13$ at every positive coupling

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematics with OpenAI Codex (GPT-6)

**Theorem.** Consider the [autonomous limiting equations](NOTE.md#1-statement-and-normalization) of [Pierre Gabriel (2015), equations (13)–(18)](https://arxiv.org/abs/1406.1807). Suppose $R_0>1$. If
$$
 \boxed{a=\delta/\mu\ge 1/13},
$$
the positive endemic equilibrium is Lyapunov stable and every positive solution converges to it. The statement includes every $b=Q_\ast/V_\ast>0$, $p\ge0$, $\gamma>0$ and admissible saturation. In particular there is no nonconstant positive periodic orbit in this range.

The [previous uniform theorem](TWELFTH.md) starts at $1/12$. The new strip is $1/13\le a<1/12$. For example $a=0.08$ now needs no condition on $b$. The [unrestricted question](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability) remains open for part of $0<a<1/13$. This computer-assisted written proof concerns the autonomous ODE. It gives no common rate of convergence, no conclusion for the full growth-fragmentation equation and no Lean certificate.

**Why the proof changes.** The derivative of the old energy can be positive at the new endpoint. Above $y=1$ we add a function of $y$ multiplied by a factor that vanishes cubically as $x$ approaches one from below. This controls the cost of the correction where $y'$ changes sign. When the instantaneous estimates do not decide the sign, we track two weighted integrals through the past of a hypothetical point of nonnegative drift.

## 1. Equations and energy

By [TWELFTH](TWELFTH.md) and [NOTE](NOTE.md), including its zero-saturation case, it suffices to treat
$$
 1/13\le a\le 1/12,\qquad \lambda=a/b>0,\qquad
 0<\gamma<d=1-p\le1,\qquad 0<\beta<1 .
$$

Here $\lambda$ denotes the ratio, distinct from the source rate in Gabriel's notation. Put $x=V/V_\ast$, $z=Q/Q_\ast$, $y=zW^{1/\gamma}$ and $\beta=\omega M_pQ_\ast/(1+\omega M_pQ_\ast)$. Scaling time by $\mu$ gives

$$
\begin{aligned}
 D&=1-\beta+\beta y^p z^d,\quad D_1=1-\beta+\beta z^d,\quad P=x/D,\\
 x'&=b[1+\lambda(1-x)-yP],\quad (\log y)'=P-1,\quad
 (z^\gamma)'=\gamma(y^\gamma-z^\gamma).
\end{aligned}
$$

Fix a positive solution. By [FILTERS](FILTERS.md#positive-orbit-bounds), its omega-limit set is compact in the positive octant and each point of the set lies on a complete trajectory there. Work on these trajectories. The equilibrium is [locally asymptotically stable](FILTERS.md#local-stability-and-checks).

Set $X=1-x$, $k=1+\lambda X$, $t=y^{1/13}$, $m=(y^\gamma-1)/(y-1)$, $m(1)=\gamma$ and $F(t)=tc(t)$. Choose one [low profile](THIRTEENTH_LOW.md) and its matching [high row](high_rows.txt) for the fixed parameters. On a boundary choose one adjacent closed parameter cell in the common refinement and keep its two profiles throughout the trajectory. Put $c(t)=c(1)$ for $t\ge1$.

Each high row gives the endpoints of $1000\gamma$, the endpoints of $\lambda$ (upper zero denotes infinity), $10^4c(1)$, $10^4M$, and $10^4\psi(1+i/100)$ starting at $i=0$. Interpolate $\psi$ linearly in $t$. Both end values are zero. Extend by zero outside the listed interval. Let $\chi(X)=\min\{(X_+/M)^3,1\}$, where $X_+=\max(X,0)$.

Let $g=Fm/(13\gamma)$ and $L(v)=v-1-\log v$. Use the energy
$$
\begin{aligned}
 V_0&=\frac{L(y^\gamma)}\gamma+
 \frac{\beta}{\gamma}\int_1^{z^\gamma}
 \frac{v^{d/\gamma}-1}{1-\beta+\beta v^{d/\gamma}}\,dv,\\
 V_b&=V_0+\frac1b
 \begin{cases}
 \displaystyle U=\int_0^X\frac{s\,m}{(1-s)(1+\lambda s g)}\,ds &x<1,\\
 \gamma L(x)&x\ge1
 \end{cases},\\
 \mathcal V&=V_b+\gamma\chi(X)\psi(t).
\end{aligned}
$$

This energy is locally Lipschitz. Both pieces added to $V_0$ vanish at least quadratically at $x=1$. All estimates include the relevant one-sided derivatives. Along a trajectory a coordinate has derivative zero almost everywhere on each of its level sets. Thus the bounds apply almost everywhere even on the joins, including $X=M$ and the knots of $t$.

Set $\theta=D/D_1$ and
$$
 R=(1-\theta)(1-y^\gamma)+\theta(1-D_1)(1-z^\gamma)\ge0.
$$
Direct differentiation gives $DV_0'=X(1-y^\gamma)-R$. For $x\ge1$ apply the unchanged sign calculation of [DIVIDED, Section 4](DIVIDED.md). It gives $\mathcal V'\le0$ with strict sign for $x>1$.

For $x<1$ let
$$
 \ell=-ym'/m,\quad \eta=tF'/F,\quad Q=X^2/x,\quad h=\lambda Xg,\quad
 J=1+h,\quad w=h/J,\quad H_*=m/J .
$$
Differentiation using $yg'/g=\eta/13-\ell$ yields
$$
 I_j=J\int_0^1\frac{xv}{(1-Xv)(1+hv)^j}\,dv,\qquad
 13T=\frac{-13yU_y}{QH_*}=\eta(I_1-I_2)+13\ell I_2\ge0 .
$$
Here $I_1\ge I_2>0$ and $0\le\ell\le1$ by concavity of $y^\gamma$ and monotonicity of $ym(y)$. Substitution gives
$$
 \frac{DV_b'}m=
 \left(1-\frac{\lambda XT}{aJ}\right)\frac{X(x-D)}x
 -\frac{\lambda(1-g)}J DQ-\frac{\lambda X^2gy}J-\frac Rm. \tag{1}
$$


For $0<y\le1$, the [low-side lemma](THIRTEENTH_LOW.md) proves strict decrease using (1). At $y=1$ the correction and its right derivative vanish. In what follows assume $x<1$ and $y\ge1$. Write $q=t\psi'(t)/13$, $A_y=(y^\gamma-1)/\gamma$ and $C=m/(\gamma J)$. We have $0<C\le1$.

## 2. Paying for the correction when $D\le x$

Let $\delta_x=x-D\ge0$. Drop the nonpositive term containing $T$ in (1) and regroup to get
$$
 \frac{DV_b'}{\gamma}\le C X(1-D)-(1+\lambda)CDQ-Xw A_y-R/\gamma.
$$
The estimate $R\ge\gamma(1-D)^2$ follows from [SECANT (4)](SECANT.md#2-bounds-for-the-two-unchanged-terms). In fact $\theta\ge1$, $D_1\le D\le1$, $z\le D_1$ and $1-z^\gamma\ge\gamma(1-z)$ suffice here. Since $1-D=X+\delta_x$, the right side is strictly below
$$
 -X\delta_x-X^2(1-C)-Xw A_y .
$$
The correction contributes
$$
 \frac{D(\mathcal V-V_b)'}\gamma
 =\chi q\delta_x+b\chi'\psi(xy-kD)
 \le(\chi q_++b\chi'\psi)\delta_x+b\chi'\psi x(y-1).
$$
It therefore suffices on each active segment to check
$$
 \frac{q_+}{M}+\frac{\psi}{4\lambda M^2}\le1,\qquad
 \frac{\psi(y-1)(1-X)}{4\lambda M^3}\le1-C+\frac{\lambda g A_y}{J}
 \quad(0\le X\le M). \tag{2}
$$
Indeed $\chi\le X/M$, $\chi'\le3X/M^2$, and $b\le1/(12\lambda)$. For $X>M$ the second condition is unnecessary since $\chi'=0$. On inactive segments the extra terms vanish.

The [rational check](tilt_certificate.py) uses $t\in[l,u]$, $\lambda\ge L_0>0$, $\gamma\le1/4$ on active segments. In particular
$$
 A_y\ge13\log l,\quad g\ge c(1)l\frac{\log u}{u^{13}-1},\quad
 m/\gamma\le\frac4{1+l^3+l^6+l^9}.
$$
The last inequality uses monotonicity in $\gamma$, then $t^{13/4}\ge l^3$. The function $\log y/(y-1)$ decreases. Take three positive terms of the atanh series below each logarithm. In the second inequality of (2), use 12 equal panels in $X$. Use the left endpoint in $1-X$ and for the upper bound on $C$, the right endpoint in the lower bound on $\lambda g/J$, and the maximum endpoint of $\psi$. Use $u$ for positive slopes in $q_+$. The [output](tilt_certificate.txt) bounds the two cost ratios strictly below $0.667$ and $0.738$ respectively. An [independent comparison](thirteenth_replay/low_review_tilt.md) controls all $X$ without panels.

## 3. Conditions forced by nonnegative drift when $D>x$

Let $u=1/D$, $r=1/D_1$, $E_*=F/(13wX)$ and $G_*=g(y-1)$. Here $P=xu<1$ and $u\le r\le yu$. The uncorrected derivative in (1) is
$$
 \frac{V_b'}{\lambda H_*Q}
 =(1-P)\left(T/a-\frac1{\lambda X}\right)-PG_*-1-xE_*\frac R{\gamma D}.
$$
Since $\gamma/(\lambda H_*Q)=xE_*$ and $yP-k=(y-k)P-k(1-P)$, choose bounds
$$
\begin{aligned}
 A &\ge I_1+(13\ell-1)I_2-g(1-w)/w
     -xE_*\left[\chi q+\frac{\chi'\psi}{13}(X+1/\lambda)\right],\\
 G &\le G_*-xE_*\frac{\chi'\psi}{12}\left((y-1)/\lambda-X\right)_+,\qquad
 0<E\le E_* .
\end{aligned} \tag{3}
$$
Indeed $\eta=1$, $T/a\le13T$ and the two occurrences of $a$ in the correction are bounded in opposite directions. Thus
$$
 \frac{\mathcal V'}{\lambda H_*Q}
 \le (1-P)A-PG-1-xE_*\frac R{\gamma D}.
$$
Require $G>-1$. If $A\le1$ we are done. Otherwise if the derivative were nonnegative, with $v\ge(A-1)/x$ we would have
$$
 v\ge L u+E_*\frac R{\gamma D},\qquad L=1+G+x_{\min}v>0 . \tag{4}
$$
This uses $1-P>0$ to increase $(A-1)/x$ to $v$ **before** rearranging. Any smaller positive $L$ is allowed. In particular the checker may also use a lower bound for $A+G$.

The following estimates turn (4) into a contradiction or into $D\ge D_0$ and $D_1\ge Z$. All algebraic estimates are supplied in [the finite-check details](THIRTEENTH_CHECKS.md).

* For $D\ge1$, with $s_0=1-\sqrt u$, we have $R/(\gamma D)\ge4s_0^2+4\gamma s_0^3$ by [TWELFTH `2](TWELFTH.md). This yields a scalar lower bound on the right of (4). For $D<1$ the term $Lu$ alone is at least $L$, and $R/\gamma\ge(1-D)^2$ from Section 2 improves the lower bound on $D$.
* To control $D_1$, split $R/(\gamma D)=(r-u)A_y+(1-r)(z^\gamma-1)/\gamma$. In $E_* A_y=G_* /(wX)$ the numerator is the **original** $G_*$. If $B_0$ bounds this quotient from below, then $Lu+B_0(r-u)\ge C_0r$ for $C_0=\min(L,B_0+(L-B_0)/y)$. Thus $D_1\ge C_0/v$. If this exceeds one, keeping the second product yields a quadratic test.

## 4. Testing a bounded positive past

Put $N=1+\lambda$ and $f=(k-ay)/(1-a)$. Then $k'=a(yP-k)$ and $f'=a(y-f)$. Write $y_s=y(\tau-s)$ at current time $\tau$ and similarly for other variables. Boundedness on a complete trajectory gives
$$
 f=\int_0^\infty a e^{-as}y_s\,ds,\quad K=k/y>a,\quad
 \nu=1-e^{-as} f_s/f .
$$
The quantity $\nu$ is precisely the fraction of the integral contributed by lags up to $s$. It increases strictly to one and stays below one at finite $s$. For
$$
 H_0=\frac a{K-a},\qquad H=H_0e^{-as}y_s/y,\qquad B=H_0+\nu-H
$$
the exact relations are
$$
 \frac{ds}{d\nu}=\frac1{(1-a)H},\quad
 \frac{dB}{d\nu}=\frac{P_s}{1-a},\quad
 x_s=M_1-e^{as}(M_1-x-c_1 B),
 \quad M_1=1+1/\lambda,\quad c_1=X+(1-ay)/\lambda. \tag{5}
$$
They follow by differentiating $H,\nu$ and using $k_s=ay_s+(1-a)f_s$. The bracket in the last expression equals $k_se^{-as}/\lambda>0$. Also $B(0)=0$ so $H\le H_0+\nu$. Integration yields
$$
 e^{as}\ge[1+(K/a-1)\nu]^{a/(1-a)}
 \ge(1+\rho\nu)^{1/12}
$$
where $\rho=(12K_{\min}-1)_+$, improved to $13K_{\min}-1$ when $K_{\min}\ge1$. For the improvement, differentiate the logarithm of the middle term with respect to $a$. Multiplication by $(1-a)^2$ gives $\log r-(1-a)K\nu/(ar)\ge(K-1)\nu/r$ for $r=1+(K/a-1)\nu$.

The [history calculation](THIRTEENTH_CHECKS.md) advances (5) from $\nu=0$, enclosing the lag, $B$, and the loss in two lower bounds for $D_s$. It first tries to prove $y_s\ge y$ throughout. If needed, it starts again with $y_s\ge1$. The two cases use different estimates of $D_s$. Each successful run proves either $x_s\le0$ somewhere or a finite upper bound on $s$ as $\nu\uparrow1$. Both are impossible on the complete trajectory. Any inconclusive trial only causes subdivision or a failed check.

## 5. Coverage and conclusion

The [low proof](THIRTEENTH_LOW.md) uses 66 rows. The [high proof](THIRTEENTH_CHECKS.md) uses 63 and includes $t\ge4$ analytically with a two-dimensional subdivision. A [join check](thirteenth_replay/low_review_join.py) matches all 2,178 low knots between implementations and the values of $F(1)$ on 70 closed cells after common refinement. The outer boundaries include the limits $\gamma=0,1$ for enclosure. Only admissible positive parameters are asserted. See the [reproduction guide](thirteenth_replay/README.md) for every program and output.

On the compact omega-limit set, $\mathcal V$ is absolutely continuous along each trajectory on compact time intervals. It is nonincreasing and decreases strictly on any interval containing an interior point with $x\ne1$, by continuity of $x$ and the almost-everywhere sign. Choose a minimum of $\mathcal V$ on this set. Its forward trajectory must retain the minimum and hence have $x=1$ throughout. Then $x'=0$ gives $y=D$, so $y'=1-y$ and $y\to1$. The filter for $z^\gamma$ yields $z\to1$. The original omega-limit set is closed and therefore contains the equilibrium. Local asymptotic stability now implies convergence of the original solution and gives Lyapunov stability. The coordinate change is invertible on the positive octant. This proves the stated theorem.
