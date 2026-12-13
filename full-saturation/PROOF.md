# Equal rates and unrestricted saturation in the reduced equations

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematics with OpenAI Codex (GPT-6)

**Theorem.** Consider [Gabriel’s autonomous limiting moment equations](https://arxiv.org/pdf/1406.1807#page=7) under the hypotheses of Section 1 with $R_0>1$. The positive endemic equilibrium is Lyapunov stable and attracts every positive solution if

$$
 \boxed{a=b>0,\qquad 0\le\beta<1,\qquad p\ge0,\qquad 0<\gamma\le b/4.}
$$

Here $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. At equal rates $R_0=2/(1-\beta)$, so the result includes every finite $R_0\ge2$ compatible with the other conditions. In particular there is no nonconstant positive periodic orbit in this region.

The [previous theorem](https://github.com/bdolan02/reduced-prion-stability/blob/e34e847a907eda586139f1b1d4c4172c5ebfbe6b/two-thirds/PROOF.md) covers $3/4\le a/b\le5/4$ through $\beta=2/3$. Here we remove the saturation restriction at $a=b$. As $\beta$ approaches one, the constant multiplying the logarithm in our energy must become small. We center the logarithm at a moving reference point so that three factors of the dissipation have the same sign. We also choose a different correction on each side of $z=1$. The estimates need no uniform positive lower bound on $1-\beta$.

The [verification guide](VERIFICATION.md) distinguishes the analytical argument, exact supporting checks and earlier results, including a computer-assisted dependency at larger rates. This is a partial answer to the [Left to Solve question](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability). The unrestricted problem remains open.

## 1. System, scope and compactness

Let $\lambda,\delta,\mu,\tau,M_p,\gamma>0$, $\omega,p\ge0$, $R_0=\lambda\tau/(\delta\mu)>1$, $H_0=\omega M_p$ and $f(I)=\tau/(1+H_0 I)$. Consider positive $V,W,Q$ satisfying

$$
 \dot V=\lambda-\delta V-f(I)VW^{1/\gamma}Q,\quad
 \dot W=\gamma W(f(I)V-\mu W),\quad
 \dot Q=\mu Q(W-1),\quad I=W^{p/\gamma}Q.
$$

At the unique positive equilibrium $W=1$, $\tau V_\ast=\mu(1+H_0Q_\ast)$ and $\lambda=\delta V_\ast+\mu Q_\ast$. Thus

$$
 V_\ast=\frac{\mu+\lambda H_0}{\tau+\delta H_0},\qquad
 Q_\ast=\frac{R_0-1}{\tau/\delta+H_0},\qquad
 R_0=\frac{1+b/a}{1-\beta}.
$$

Take $x=V/V_\ast$, $z=Q/Q_\ast$, $y=zW^{1/\gamma}$ and multiply time by $\mu$. The inverse has $W=(y/z)^\gamma$. With $u=\log y$, $v=\log z$, $\rho=1-p$, $\alpha=1-\beta$, $D=\alpha+\beta y^p z^\rho$, $P=x/D$ and $S=x+by$, impose $a=b$. We obtain

$$
 x'=b(2-x-yP),\qquad u'=P-1,\qquad v'=e^{\gamma(u-v)}-1,\qquad
 S'=b(2-x-y),\qquad (z^\gamma)'=\gamma(y^\gamma-z^\gamma). \tag{1}
$$

For $0\le\beta\le2/3$ use the previous two-thirds theorem. For $p\ge1$ use the [earlier entropy result](https://github.com/bdolan02/reduced-prion-stability/blob/e34e847a907eda586139f1b1d4c4172c5ebfbe6b/NOTE.md). For $b\ge1/14$ (so $a\ge1/14$) use the [computer-assisted one-fourteenth theorem](https://github.com/bdolan02/reduced-prion-stability/blob/e34e847a907eda586139f1b1d4c4172c5ebfbe6b/uniform-rates/strip/FOURTEENTH.md). For the rest of the proof take $0<b\le1/14$, $0\le p<1$ and $2/3\le\beta<1$. Put

$$
 c=\gamma/b\in(0,1/4],\qquad \gamma\le 1/56,\qquad m=1-b,\qquad k=\alpha/2\in(0,1/6] .
$$

All finite decimals below are rationals.

Every positive orbit has compact closure inside the positive orthant. Indeed $S'\le b(2-S)$ bounds $x,y$ above, and the filter bounds $z$ above. With $U$ bounding $y$, $D\ge\alpha>0$ gives $x'\ge b[2-(1+U/\alpha)x]$ and $u',v'\ge-1$ ensure continuation and a positive lower bound for $x$. On any sufficiently long interval with $y\le\alpha/2$, comparison with $U=\alpha/2$ forces $x>1$ in bounded time. While $z\ge1/2$ there, $v'\le2^{-\gamma}-1<0$, so $z\le1/2$ also holds within bounded time and persists. Then $D\le1$ and $u'>0$. Before this time use $u'\ge-1$ from entry or initial time. This bounds $y$ away from zero and the filter does the same for $z$.

The characteristic polynomial at $(1,1,1)$ is

$$
 t^3+(a+b+\gamma+p\beta)t^2+[(a+b)\gamma+ap\beta+b+\beta\gamma]t+\gamma(b+a\beta).
$$

The coefficients are positive and $(a+b+\gamma)(b+\beta\gamma)>\gamma(b+a\beta)$. The cubic Hurwitz criterion gives local asymptotic stability. The compact omega-limit set $\Omega$ of an arbitrary positive orbit has a complete trajectory in it through each point, by taking limits of time translates and using uniqueness. If $\Omega$ contains the equilibrium, the original orbit enters its attracting neighborhood and converges.

## 2. Bounds on the limit set

All extrema below are on $\Omega$. We have $S\le2$ by (1) at a maximum. In particular $y\le 2/b$ and, writing $t_+=\max(t,0)$,

$$
 b u_+\le .24,\qquad b u_+^2\le .81 .
$$

Indeed $b\log^j(2/b)$ is increasing for $j=1,2$ on this interval, and $2<\log28<3.34$.

### The maximum of the delayed variable

At either extremum of $z$ we have $y=z$. Let $Z=\max_\Omega z$. On $z\ge1$ put

$$
 g(u)=1+\beta\max(pu,-1)\le D,\quad
 \Phi(u)=\int_0^u g(s)\,ds,\quad
 \sigma=.075+\beta p.
$$

The bound on $g$ follows from $e^{pu}\ge\max(1+pu,0)$ and $z^\rho\ge1$. From (1),

$$
 (S+b\Phi)'/b=1-y-\beta\max(pu,-1)+(g-D)P .
$$

We first prove, for all real $u$,

$$
 .075(y-1)+\beta\max(pu,-1)\ \ge\ \sigma(y^\gamma-1)/\gamma . \tag{2}
$$

For $u\ge0$ compare power series to obtain
$(e^{\gamma u}-1)/\gamma-u\le\gamma(e^u-1-u)$ and use $\sigma\gamma\le(.075+1)/56<.075$.
Write $u=-t$ otherwise. The difference of the two sides of (2) is

$$
 .075(e^{-t}-1+t)+\beta(pt-1)_+
       -\sigma\left[t-(1-e^{-\gamma t})/\gamma\right].
$$

The bracket is between zero and $\gamma t^2/2$. For $t\le1$, $e^{-t}-1+t\ge t^2/4$ by integrating $1-e^{-s}\ge s/(1+s)$, and $.075/4>(.075+1)/112$. For $1\le t\le18$ the difference is minimized in $0\le p\le1$ at $p=1/t$, since it is affine on each side with a nonpositive left slope and a positive right slope. Then $e^{-t}-1+t\ge t/3$ by monotonicity of $(1-e^{-t})/t$ and $e<3$, and

$$
 \sigma\gamma t^2/2\le(.075\cdot18+1)t/112<.025t .
$$

For $t\ge18$ the left side of (2) is at least $-.075-1$ and the right side at most $-.075(18-18^2/112)<-.075-1$. This proves (2).

To bound $Z$, let

$$
 L_0(z)=1+1.39\sqrt{1-1/z},\quad
 H_0^\sharp(z)=.925\int_1^z L_0(\xi)\,d\xi+\sigma(z^\gamma-1)/\gamma,\quad
 J_0=H_0^\sharp(z)+c(S+b\Phi).
$$

Since $42\gamma\le1$, concavity gives $z'/\gamma\le42z[(y/z)^{1/42}-1]$. For $l=L_0(z)$, maximizing the resulting expression in $y>0$ at $y=z l^{42/41}$ gives

$$
 lz'/\gamma+1-y\le 1+z f_0(l),\qquad f_0(l)=41l^{42/41}-42l .
$$

Here $f_0(1)=-1$, $f_0'(1)=0$, and $f_0''(l)\le42/41$ for $l\ge1$. Hence
$1+zf_0(l)\le 1-z+(21/41)1.39^2(z-1)\le0$.
Using $(z^\gamma)'=\gamma(y^\gamma-z^\gamma)$ and (2) we conclude

$$
 J_0'/\gamma\le-\sigma(z^\gamma-1)/\gamma<0\quad(z>1).
$$

If $Z>1$, the maximum of $J_0$ on $\Omega\cap\{z\ge1\}$ must therefore occur at $z=1$, using a complete trajectory through a maximizer. There $b\Phi\le .24+.405\beta p$ by the bounds on $u_+$. At $z=Z$ we have $y=Z$ and $\Phi\ge0$. Thus $H_0^\sharp(Z)\le(2+.24+.405\beta p)/4$. If $Z\ge1.4$, then $\beta p\log Z\ge .405\beta p/4$ since $\log1.4>.33$. Use $(Z^\gamma-1)/\gamma\ge\log Z$ and integrate $\sqrt{(\xi-1)/Z}$ as a lower bound to obtain

$$
 .925(Z-1)\left(1+\frac{2\cdot1.39}{3}\sqrt{(Z-1)/Z}\right)+.075\log Z\le(2+.24)/4 .
$$

At $Z=1.4$ the left side exceeds $(2+.24)/4$ using $\sqrt{.4/1.4}>.53$. Thus $Z\le1.4$.

### Low excursions and logarithmic bounds

While $y\le1/4$, we have $D\le1.4$ since $z\le1.4$. On such an interval $N_0=S-b/4\le x$ satisfies $N_0'=b(2-N_0-b/4-my)\ge b(7/4-N_0)$. A stay extending indefinitely into the past would give $x\ge7/4$, hence $P\ge5/4$ throughout, impossible by compactness. At elapsed time $t$ from entry with $N_0=x>0$, we have $P\ge(5/4)(1-e^{-bt})$. Integrate the positive part of the deficit from one to get $-bu\le b\log4+1-(\log5)/4\le.70$ by $\log4<1.4$, $\log5>1.6$. This bound also holds for $y>1/4$. Using $y=z$ at both extrema of $z$ gives

$$
 z\le1.4,\qquad -.70\le bu,bv\le.24 . \tag{3}
$$

Write

$$
 d_s=\beta e^{ps+\rho v},\quad D_s=1-\beta+d_s,\quad
 q_s=(e^{\gamma(s-v)}-1)/b=c(s-v)M_s,\quad
 M_s=\int_0^1 e^{t\gamma(s-v)}dt .
$$

Drop subscripts at $s=u$ except on $M_u$. For every $s$ between $u$ and $v$ we have $|\gamma(s-v)|\le.94/4<.24$. By the tangent and chord bounds on the exponential and $e^{.24}<1.272$,

$$
 |bq_s|\le.272,\qquad .88\le M_s\le1.14,\qquad |q_s|\le.285|s-v| . \tag{4}
$$

Also $M_s\le1$ for $s\le v$, and $M_s\ge1$ for $s\ge v$.

## 3. Centering the energy

### A moving reference point

For each $v$ in the range needed in (3), define $w=w(v)>0$ by

$$
 w-1+C=0,\qquad C=d_*-\beta,\qquad
 d_*=\beta w^p e^{\rho v},\qquad \hat u=\log w,\qquad R=d_*/w.
$$

For $p>0$ the left side of the first equation increases strictly from a negative value to infinity as $w$ increases from zero. For $p=0$ we have the positive explicit formula $w=1-\beta(z-1)$ near $z\le1.4$. The graph is smooth, including along segments to $v=0$, and $\operatorname{sgn}C=\operatorname{sgn}v$. For $v\ge0$ we have $w\le1$ and $0\le C\le\beta(z-1)\le.4$. For $v\le0$ we have $w\ge1$, $-\beta<C\le0$ and $d_*\le\beta$. Thus

$$
 .6\le w\le2,\qquad d_*\le1.4,\qquad
 R\le7/3,\qquad |\hat u|\le\log 2<.70 .
$$

Implicit differentiation gives

$$
 C_v=\frac{\rho d_*}{1+pR},\qquad
 C_{vv}=\rho C_v\frac{1-pR^2}{(1+pR)^2}.
$$

We have $0\le C_{vv}\le\rho C_v$. For $v\le0$ this follows from $R\le1$. For $v>0$, concavity gives

$$
 1+C/\beta=(1-C)^p z^\rho\le(1-pC)(1+.4\rho)\le1+.4\rho-pC .
$$

Hence $(1+p)C\le.4\rho$. At $t=\sqrt p$ this implies $(1+t)C\le.8(1-t)$ by $(1+t)^2\le 2(1+t^2)$. In particular $t(\beta+C)\le1-C$, so $pR^2\le1$.

### Shift and potential

Define

$$
\begin{aligned}
 G&=y-w,\qquad N=k(u-\hat u),\qquad \Delta=d-d_*,\\
 f_1&=m-bk/w,\qquad \zeta=f_1 C_v,\qquad
 r=1+b-S+m C-bN,\\
 J&=\Delta+b(G+N),\qquad H=mG-bN+\zeta q,\qquad F=DH+kJ.
\end{aligned}
$$

Unlike a shift about $u=0$, this choice makes $G$ and $N$ have the same sign, with $G\Delta\ge0$ as well. Here $f_1\ge.908$ and $\zeta>0$. Since $\hat u_v=-C_v/w$, the partial derivative of $r$ in $v$ equals $\zeta$. From (1),

$$
 D u'=-(r+J),\qquad r'=b(H-r-ku').
$$

Take $\eta(v)=\alpha/8$ for $v\le0$ and $\eta(v)=1$ for $v>0$. Specify

$$
 \Psi_u=F,\qquad \Psi_v(v,v)=\zeta J(v,v)/b+\eta(v)C/c .
$$

Explicitly, take $\int_v^u F(s,v)\,ds$ plus a primitive in $v$ of $F(v,v)+\Psi_v(v,v)$ using the displayed prescription. The product $\eta(v)C(v)$ is continuous at zero. Thus $\Psi$ is continuously differentiable. For $\mathcal E=r^2/(2b)+\Psi$ direct differentiation yields

$$
 -\mathcal E'=(1-k/D)r^2+JH+kJ^2/D-bq\Psi_v .
$$

For the integral variable $s$ put $h=e^s$, $G_s=h-w$, $\Delta_s=d_s-d_*$ and

$$
 A_s=mG_s+k[1-b(s-\hat u)],\qquad
 B_s=\rho d_s+D_s\zeta_v/\zeta,\qquad
 \theta_s=d_s/d_*=(h/w)^p .
$$

The following formula uses $D_s-2k=d_s$ and $J_v=\rho d-\zeta$. Define $K=F_v(s,v)-\zeta\partial_s J(s,v)/b$. Then

$$
 \frac K\zeta=\left(\theta_s+\frac{p d_s}{w}\right)\frac{A_s}{f_1}
       +d_s-h-\frac{p d_s}{b}+B_s q_s-D_s c e^{\gamma(s-v)} . \tag{5}
$$

Indeed $\rho d_s/\zeta=(1+pR)\theta_s/f_1$. Integrating the defining identity for $K$ at fixed $v$ gives $\Psi_v=\zeta J/b+\eta C/c+\int_v^u K\,ds$. Hence

$$
\begin{aligned}
 -\mathcal E'/b&=(1-k/D)r^2/b+kJ^2/(bD)+U+\eta C M_u(v-u)-I,\\
 U&=(G+N+\Delta/b)(mG-bN),\qquad I=q\int_v^u K\,ds. \tag{6}
\end{aligned}
$$

We have $b|s-\hat u|\le.75$ by (3). If $u\ge\hat u$, use $u-\hat u\le G/w$. Otherwise use $t/(1-e^{-t})\le1+t$ at $t=\hat u-u>0$. Both give

$$
 b|N|\le k(b+.75)|G|/w\le.23|G|,\qquad
 U\ge .69\left(G^2+|GN|+G\Delta/b\right). \tag{7}
$$

The main task is to show

$$
 U+\eta C M_u(v-u)-I\ge .15G^2 \tag{8}
$$

with a strictly positive left side also when $u=\hat u$ and $v\ne0$.

## 4. Reversed integral

Suppose $u\le v$, so $I=|q|\int_u^v K\,ds$. First, differentiation and the curvature bounds give

$$
 -.48b\le -\frac{bk C_v}{w^2 f_1}
 \le\frac{\zeta_v}{\zeta}
 =\frac{C_{vv}}{C_v}-\frac{bk C_v}{w^2 f_1}\le\rho .
$$

Indeed $k C_v\le1.4\alpha\beta/2\le.156$ since $\beta\ge2/3$. As $q_s\le0$, $b|q_s|\le.94c$ by (3), and $e^{\gamma(s-v)}\ge1-.24$, we have $(\zeta_v/\zeta)q_s-c e^{\gamma(s-v)}\le0$. Thus the last two terms in (5) sum to at most $-\rho d_s |q_s|$.

Next, with $\mathcal L(t)=t-1-\log t$,

$$
 A_s/f_1+d_*=h+2C-2k+(k/f_1)[1+b\mathcal L(h/w)]
 \le h+2C .
$$

For $h\le w$ use $b\mathcal L(h/w)\le b|s-\hat u|\le.75$. For $h>w$ use $h/w\le7/3$ since $h\le z$, and $b\mathcal L(h/w)\le b(h/w-1)\le.75$. Now $1.75\le2f_1$. Also $A_s\le .8+(1/6)1.75$ and $A_s/(w f_1)\le2.1$. The contribution of $p d_s/w$ in (5) therefore costs at most $2.1p d_s$.

When $\theta_s\le1$, $\theta_s(h+2C)-h\le2\theta_s C$. When $\theta_s>1$ we must have $v>0$, $d_*\ge2/3$ and $h>w$. Here

$$
 (\theta_s-1)(h+2C)\le
 p d_s\frac{\log(h/w)(h+2C)}{d_*}\le 2.81p d_s ,
$$

since $1-1/\theta_s\le p\log(h/w)$ and $\log(7/3)<.85$. Both costs are absorbed by $p d_s/b$. Finally $\rho d_s\ge\theta_s\zeta$, so altogether

$$
 K/\zeta\le\min(1,\theta_s)(2C-\zeta|q_s|). \tag{9}
$$

For $v\le0$ this gives $I\le0$. Here $u\le v\le0\le\hat u$, $|C|\le|G|$ and $M_u\le1$. The negative correction costs at most $(\alpha/8)|G||u-\hat u|=|GN|/4$, covered by (7).

For $v>0$ use $|q_s|\ge.88c(v-s)$ and integrate the positive part of a linear function to obtain

$$
 I\le cM_u(v-u)\zeta \int_{-\infty}^v [2C-.88c\zeta(v-s)]_+\,ds
 =\frac{2C^2}{.88} M_u(v-u)\le .91 C M_u(v-u) .
$$

This is paid by the correction with $\eta=1$, strictly if $u<v$. Thus (8) holds. In the reversed orientation, $u=\hat u$ and $v\ne0$ require $v>0$ and $u<v$, giving the required strictness.

## 5. Forward integral

Assume $u>v$. Then $q_s\ge0$, $d_s\le\beta h$, and the upper bound on $\zeta_v/\zeta$ gives $B_s\le\rho(\alpha+2d_s)$. We will use

$$
 t\le e^t-1,\qquad t^2\le .8(e^t-1)\quad(t\ge0).
$$

For the second, retain the first three nonconstant Taylor terms and use $t+t^3/6\ge(2/\sqrt6)t^2$.

### The product derivative

On $s\ge\hat u$ put $A_0=\max(1,R)$. We claim

$$
 K\le \rho A_0\,\partial_s(\Delta_s G_s)
   +\frac{bk}{w}hG_s +\zeta[2\theta_s C+\rho(\alpha+2d_s)q_s]. \tag{10}
$$

Indeed $k[1-b(s-\hat u)]/f_1\le2k$ and $m/f_1=1+bk/(wf_1)$. Thus $\theta_s(A_s/f_1+d_*)-h$ is bounded by

$$
 (\theta_s-1)h+2\theta_s C+\frac{bk}{wf_1}\theta_s G_s .
$$

In the term $p d_s A_s/(wf_1)$ of (5) the contribution from $k[1-b(s-\hat u)]$ is absorbed by $p d_s/b$ since $k/(wf_1)<14$. Multiply by $\zeta$. The first term above and the remaining $p$ term satisfy

$$
 \zeta(\theta_s-1)h+\frac{m\zeta}{wf_1}p d_s G_s
 \le \rho A_0(\Delta_s h+p d_s G_s)
 =\rho A_0\,\partial_s(\Delta_s G_s),
$$

using $\zeta/d_*\le\rho$ and $m C_v/w\le\rho R$. The other error uses $\zeta\theta_s/f_1\le\rho d_s\le h$. This proves (10).

Integrate (10) over the part of $[v,u]$ above $\hat u$, if present. The product at the lower endpoint is nonnegative, and $\partial_s G_s^2=2hG_s$. The first two terms therefore cost at most

$$
 bq\rho A_0 G\Delta/b+(bq)kG^2/(2w) . \tag{11}
$$

This also bounds zero if the segment is empty.

### Nonnegative $v$

Here $s\ge v\ge0\ge\hat u$. Put $E=y-z$ and $l=u-v>0$. Then
$l\le E$, $l^2\le.8E$ and $G=E+(z-1)+C\ge E+2C$. By (3), $\gamma l\le.06$. The chord bound and $e^{.06}<1.062$ give $bq\le.062$, $M_u\le1.04$ and $q_s\le.26 l$.

The cost in (11) is at most $.145G\Delta/b+.009G^2$ by $R\le7/3$. Since $\zeta\theta_s\le d_s\le h$, $\zeta\le1.4$ and $\alpha+2d_s\le2h$, the last terms in (10) cost at most

$$
 .26l E\,[2C+2\cdot 1.4\cdot .26l]
 \le(.208+.152)G^2 .
$$

The correction in (8) costs at most $1.04 C E\le .13G^2$ by $(E+2C)^2\ge8CE$. Combining these comparisons with (7) proves (8) in this case.

### Negative $v$

Write

$$
 A=-C>0,\qquad T_0=\hat u-v>0,\qquad X=(u-\hat u)_+ .
$$

Here $w=1+A\ge1$, $d_*=\beta-A$, $R\le1$ and $d_*=\beta w e^{-\rho T_0}$. In particular

$$
 d_*\rho T_0\le (1+\beta)A\le2A,\qquad
 \rho\zeta T_0^2\le1.6 A,\qquad
 \rho\zeta T_0\le.74 . \tag{12}
$$

Indeed $d_*(e^{\rho T_0}-1)=\beta w-d_*=(1+\beta)A$. Apply the two exponential inequalities above and use $\zeta\le\rho d_*$. For the third estimate use $\rho\zeta T_0\le d_*\rho T_0\le2/e<.74$.

For $v\le s\le\hat u$ on the segment, $G_s\le0$, $\theta_s\le1$ and $k(1-b(s-\hat u))/f_1\le2k$ by $b|s-\hat u|\le.75$. Since $m/f_1\ge1$, $A_s/f_1+d_*\le h+2C$. Also $A_s/(w f_1)\le 1.75k/(w f_1)<14$. Thus (5) gives

$$
 K\le\zeta[-2\theta_s A+\rho(\alpha+2d_s)q_s].
$$

For $s\ge\hat u$, the same bracket occurs in (10), after accounting for (11). The cost in (11) is now at most $.272G\Delta/b+.023G^2$ by (4).

Use $q_s\le.285[T_0+(s-\hat u)_+]$ on the whole segment. The part $2\rho d_s\cdot.285T_0$ is at most $1.14\theta_s A$ by (12), so the negative term covers it. The term proportional to $\alpha$ contributes at most

$$
 q\rho\alpha\zeta\, .285 (u-v)^2/2
 \le .285 q\rho\alpha\zeta(T_0^2+X^2).
$$

The $T_0^2$ part is at most $.114\alpha A q/c$ by $c\le1/4$ and (12). The correction in (8) is $\alpha A q/(8c)$, leaving at least $.011\alpha A q/c>0$.

If $X=0$ this finishes the integral comparison. Otherwise $G=w(e^X-1)\ge X$ and $X^2\le.8G$. Also $\int_{\hat u}^u d_s\,ds\le G$. The $X^2$ part and the term involving $(s-\hat u)_+$ together cost at most

$$
\begin{aligned}
 .285 q\rho\zeta(\alpha X^2+2XG)
 &\le .285^2(7/3)\rho\zeta(T_0+X)XG\\
 &\le .285^2(7/3)(.74+.8)G^2\le.293G^2 ,
\end{aligned}
$$

using $\rho\zeta\le1$. By (7) there is more than $.15G^2$ left after these costs whenever $G\ne0$, and the strictly positive reserve from the correction also covers $G=0$. This proves (8) in the last case.

## 6. Conclusion

On the compact limit set in the direct range, (6)–(8) yield

$$
 \boxed{-\mathcal E'/b\ge(1-k/D)r^2/b+kJ^2/(bD)+.15G^2.}
$$

Here $D\ge\alpha=2k>0$. If $G=0$ then $u=\hat u$, and the comparisons in Sections 4–5 are strict unless $v=0$. Thus a zero derivative requires $v=0$, $y=w=1$ and $r=1-x=0$. At a minimum of $\mathcal E$ on $\Omega$ the derivative along a complete trajectory through the minimum vanishes. The equilibrium belongs to $\Omega$, and Section 1 gives convergence and stability in the original variables.

The argument holds for each fixed $\beta<1$. The positive correction for $v<0$ can tend to zero as $\beta$ increases to one. We claim no common convergence speed, no statement at the auxiliary boundary $\beta=1$ and no conclusion at $b=0$ or $\gamma=0$.
