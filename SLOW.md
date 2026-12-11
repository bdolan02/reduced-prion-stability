# A uniform small-exponent result by freezing the slow coordinate

This is an analytical argument concerning only the autonomous normalized equations of the [main note](NOTE.md). The [Lean file](Joint.lean) checks the frozen derivative identity and the estimate for the quadratic correction. The uniform bounds and convergence argument are written proofs.

**Claim.** Fix $a,b>0$ and $0<\alpha<1$, and put $\beta=1-\alpha$. There exists $\gamma_0(a,b,\alpha)>0$ such that for **all** $0\le p\le1$ and $0<\gamma\le\gamma_0$, every positive solution converges to the Lyapunov stable equilibrium $(1,1,1)$. No fixed separation of $p$ from zero is required. The proof does not require uniformity in $a,b,\alpha$.

Use

$$
D(y,z)=\alpha+\beta y^p z^{1-p},\qquad h=x/D(y,z)-1,\qquad
x'=a(1-x)+b(1-y(1+h)),\quad y'=yh,\quad
z'=z[(y/z)^\gamma-1].
$$

Write $N=x+by$, so $N'=a+b-ax-by$. Restrict $\gamma\le1$. The [positive orbit bounds](FILTERS.md#positive-orbit-bounds) give existence for positive time, compact orbit closure in the positive orthant, and full trajectories through every point of the compact omega-limit set $K$ of a given solution. Those bounds by themselves can depend on $p,\gamma$ and the initial point. We next obtain uniform bounds on $K$.

## 1. Uniform lower bounds even as $p,\gamma\downarrow0$

At a maximum of $N$ on $K$, $N'=0$. Hence $N\le A=(a+b)/\min(a,1)$. Take $B>1$ larger than $A$ and $A/b$. Then $x,y,z\le B$ on $K$ since $y=z$ at a maximum of $z$. At extrema of $x$,

$$
x=\frac{a+b}{a+by/D},\qquad
\frac{a+b}{a+bB/\alpha}\le x\le X_0:=1+b/a .
$$

Thus $-1<h\le H:=X_0/\alpha-1$. Also $z'\le\gamma(y-z)\le\gamma B$ by concavity of the power $\gamma$.

Choose $0<\delta<\min(1,b/(2a\beta))$. We first prove that for some $p_0>0$ and $\gamma_1>0$ we have

$$
\max_K z<1+\delta\qquad(0\le p\le p_0,\ 0<\gamma\le\gamma_1).
$$

Put $\nu=\beta\delta/4$. Choose $T>0$ so large that $(A/a-\nu T)/(1+\nu)<-\log B$. Take $0<\gamma_1\le1$ with $\gamma_1BT\le\delta/2$. By continuity at $p=0$ choose $0<p_0<1$ so small that

$$
 e^{-pHT}(1+\delta/2)^{1-p}\ge1+\delta/4\qquad(0\le p\le p_0).
$$

On a complete trajectory through a hypothetical maximum $z(0)=M\ge1+\delta$ of $z$ on $K$, we have $y(0)=M$. For $-T\le t\le0$,

$$
 z(t)\ge1+\delta/2,\qquad y(t)\ge e^{-HT},\qquad D(y(t),z(t))\ge1+\nu .
$$

All integrals immediately below are on $[-T,0]$. Integrating $(z^\gamma)'=\gamma(y^\gamma-z^\gamma)$ and using endpoint maximality gives $\int y^\gamma\ge\int z^\gamma\ge T$. Jensen's inequality yields $\int y\ge T$. Thus $a\int x=(a+b)T-b\int y+N(-T)-N(0)\le aT+A$. It follows that

$$
-\log B\le \log\frac{y(0)}{y(-T)}=\int h\le \frac{A/a-\nu T}{1+\nu}<-\log B,
$$

a contradiction.

For each $p$ let $Z_p=1+\delta$ if $p\le p_0$ and $Z_p=B$ otherwise. Take $\epsilon>0$ so small that

$$
 \epsilon<1,\quad \epsilon^{p_0} B^{1-p_0}\le1,\qquad
 \frac{a+b}{a+b\epsilon/\alpha}>D_0:=1+\beta\delta.
$$

Such $\epsilon$ exists since $D_0<X_0$. If $y\le \epsilon$ and $z\le Z_p$, then $D(y,z)\le D_0$. Indeed for $p\le p_0$ both coordinates are at most $1+\delta$, and for larger $p$ the choice of $\epsilon$ gives $y^p z^{1-p}\le1$. During such an excursion in $K$ the comparison

$$
x'\ge a+b-(a+b\epsilon/\alpha)x
$$

forces $x>D_0$ after some uniform time $T_0$, even if the lower comparison starts at zero. At a minimum $y<\epsilon$ on $K$ we have $h=0$. The whole preceding interval of length $T_0$ therefore cannot have $y\le \epsilon$. Since $h\ge-1$, it follows that $\min_K y\ge \epsilon\exp(-T_0)$. At a minimum of $z$ we have $z=y$, giving the same lower bound for $z$.

All sets $K$ therefore lie in fixed compact boxes in the open orthant. For $p\le p_0$ use the upper bound $Z_p$ on $z$. For $p\ge p_0$ the argument using $\epsilon^{p_0}B^{1-p_0}\le1$ also works at $p=p_0$, so the required estimates can be taken on the union of **two compact parameter boxes**. Each state box contains a neighborhood of the equilibrium.

## 2. Uniform frozen-coordinate energy

At fixed $z$ define $Y=Y(z,p)$ and $X=X(z,p)$ by

$$
 aD(Y,z)+bY=a+b,\qquad X=D(Y,z).
$$

There is a unique solution $Y>\epsilon$, since $aD(\epsilon,z)+b\epsilon\le aD_0+b\epsilon<a+b$ and the left side is strictly increasing with derivative at least $b$. The strict inequality follows from the choice of $\epsilon$ since $D_0/\alpha>1$. These functions are smooth locally, with uniformly bounded derivatives on the compact boxes, and $Y(1,p)=1$. Differentiating implicitly gives $Y_z\le0$. In particular $(z-1)(Y-z)\le-(z-1)^2$.

Set $U=x/X$, $v=y/Y$, $d=D(y,z)/X$, $\xi=x-X$, $\eta=y-Y$, $n=\xi+b\eta$ and $L(t)=t-1-\log t$. Define

$$
 E=X L(U)+b\int_Y^y \left[q-\frac{Y}{X}D(q,z)\right]\frac{dq}{q}.
$$

The bracket has the sign of $q-Y$ since $q/D(q,z)$ is strictly increasing, with derivative $(\alpha+(1-p)\beta q^p z^{1-p})/D(q,z)^2>0$. Thus $E\ge0$ with equality precisely at $(x,y)=(X,Y)$. At $p=0$ the last term becomes $bY L(v)$. At $p>0$ the correction in the integral is needed for the cancellation.

For the derivative with $z$ frozen,

$$
x'=aX(1-U)+bY(1-vU/d),\quad h=U/d-1,\quad
\partial_x E=1-1/U,\quad \partial_{\log y}E=bY(v-d).
$$

Therefore

$$
\begin{aligned}
\dot E_{\rm frozen}
&=-aX(U-1)^2/U+bY[(1-1/U)(1-vU/d)+(v-d)(U/d-1)]\\
&=-(a+b)(U-1)^2/U-bY(d-1)(v/d-1)\le -c\xi^2
\end{aligned}
$$

for a uniform $c>0$, e.g. $(a+b)/(BX_0)$. Here $D$ is nondecreasing in $y$, and $v/d-1$ has the sign of $y-Y$ by the same strictly increasing quotient.

Add a quadratic correction $\widetilde E=E+\varepsilon n^2/2$. With $z$ fixed, $n'=-n+(1-a)\xi$. Choose $\varepsilon>0$ so small that $\varepsilon(1-a)^2\le c$. Then

$$
\dot{\widetilde E}_{\rm frozen}\le -c\xi^2/2-\varepsilon n^2/2\le -c_0(\xi^2+\eta^2)
$$

for a uniform $c_0>0$, since $b>0$. The derivative $\partial_z\widetilde E$ vanishes at $x=X,y=Y$ by direct differentiation. Smoothness and bounded mixed derivatives give $|\partial_z\widetilde E|\le C\sqrt{\xi^2+\eta^2}$ uniformly. If necessary enlarge the $x,y$ boxes to cover the segments to $X,Y$ for this last estimate. They remain compact inside the orthant since $Y>\epsilon$ and $X\ge\alpha$.

## 3. Restoring the slow coordinate

Write $\rho=\sqrt{\xi^2+\eta^2}$, $\zeta=z-1$. On our boxes

$$
z'=\gamma k_\gamma(y,z)(y-z),\qquad
k_\gamma(y,z)=\int_0^1(1+u(y/z-1))^{\gamma-1}du .
$$

Thus $0<k_-\le k_\gamma\le k_+$ uniformly for $0<\gamma\le1$. Since $|Y-z|\le C_1|\zeta|$ for a uniform $C_1$, for $V=\widetilde E+\zeta^2/2$ we have

$$
\begin{aligned}
V'&\le -c_0\rho^2+\gamma k_+\left[C\rho(\rho+C_1|\zeta|)+\rho|\zeta|\right]-\gamma k_-\zeta^2\\
&\le -(c_0-\gamma C_2)\rho^2-\gamma k_-\zeta^2/2,\qquad
C_2=k_+C+\frac{k_+^2(CC_1+1)^2}{2k_-}.
\end{aligned}
$$

Hence $0<\gamma\le\min(\gamma_1,c_0/(2C_2))$ gives strict decrease off equilibrium throughout each corresponding box. This argument uses the energy only on $K$ and near equilibrium. At a maximum of $V$ on $K$, its derivative along a complete trajectory in $K$ must vanish. That maximum is therefore zero, forcing $K$ to be the singleton equilibrium and giving convergence. The positive minimum of $V$ on small spheres gives local Lyapunov stability.

The proof gives an existence threshold uniform in $p$. No claim is made that the threshold meets the earlier sufficient conditions at intermediate $\gamma$.
