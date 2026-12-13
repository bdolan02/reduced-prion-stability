# Global stability on a rate interval with every saturation and incidence exponent

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematics with OpenAI Codex (GPT-6)

**Theorem.** Consider [Gabriel's autonomous limiting equations](https://arxiv.org/pdf/1406.1807#page=7) under the hypotheses of Section 1 with $R_0>1$. The positive endemic equilibrium is Lyapunov stable and attracts every positive solution throughout

$$
 \boxed{b>0,\quad \frac34\le\ell=\frac ab\le\frac54,\quad
        0\le\beta<1,\quad p\ge0,\quad 0<\gamma\le b/4.}
$$

Here $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. At each fixed $\ell$ the result allows every finite $R_0\ge1+1/\ell$ compatible with the other conditions. In particular there are no nonconstant positive periodic orbits in this region.

The [equal-rate proof](https://github.com/bdolan02/reduced-prion-stability/blob/a7ae5950065d3d074fcada29e1522e8cd014fa5c/full-saturation/PROOF.md) allowed arbitrary saturation at $\ell=1$. Extending its energy produces a term proportional to $\ell-1$. When $\ell>1$ and $p$ is small, we weight the logarithmic shift by the varying denominator of the incidence function. A square in the energy derivative then supplies additional control. For larger $p$ we can keep the linear shift, but the reference graph can lose convexity. We use a bound on the past of complete trajectories to control that loss.

This is a partial answer to the [Left to Solve question](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability). The [verification guide](VERIFICATION.md) describes the exact supporting checks and the earlier computer-assisted dependency. The unrestricted problem remains open.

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

Take $x=V/V_\ast$, $z=Q/Q_\ast$, $y=zW^{1/\gamma}$ and multiply time by $\mu$. The inverse has $W=(y/z)^\gamma$. With $u=\log y$, $v=\log z$, $\rho=1-p$, $D=1-\beta+\beta y^p z^\rho$, $P=x/D$ and $S=x+by$, put $A=1+\ell$ and $X=A/\ell$. We obtain

$$
 x'=b(A-\ell x-yP),\qquad u'=P-1,\qquad v'=e^{\gamma(u-v)}-1,\qquad
 S'=b(A-\ell x-y),\qquad (z^\gamma)'=\gamma(y^\gamma-z^\gamma). \tag{1}
$$

For $0\le\beta\le2/3$ use the [two-thirds theorem](https://github.com/bdolan02/reduced-prion-stability/blob/a7ae5950065d3d074fcada29e1522e8cd014fa5c/two-thirds/PROOF.md). For $p\ge1$ use the [earlier entropy result](https://github.com/bdolan02/reduced-prion-stability/blob/a7ae5950065d3d074fcada29e1522e8cd014fa5c/NOTE.md). For $a\ge1/14$ use the [computer-assisted one-fourteenth theorem](https://github.com/bdolan02/reduced-prion-stability/blob/a7ae5950065d3d074fcada29e1522e8cd014fa5c/uniform-rates/strip/FOURTEENTH.md). For the rest of the proof take $0<a\le1/14$ (hence $b\le2/21$), $0\le p<1$ and $2/3\le\beta<1$. Put

$$
 c=\gamma/b\in(0,1/4],\qquad \gamma\le 1/42,\qquad m=1-a,\qquad \alpha=1-\beta,\qquad \nu=\ell/2 .
$$

All finite decimals below are rationals.

Every positive orbit has compact closure inside the positive orthant. Indeed $S'\le bA-aS$ bounds $x,y$ above, and the filter bounds $z$ above. With $U$ bounding $y$, $D\ge\alpha>0$ gives $x'\ge b[A-(\ell+U/\alpha)x]$ and $u',v'\ge-1$ ensure continuation and a positive lower bound for $x$. On any sufficiently long interval with $y\le\alpha/2$, comparison with $U=\alpha/2$ forces $x>1$ in bounded time. While $z\ge1/2$ there, $v'\le2^{-\gamma}-1<0$, so $z\le1/2$ also holds within bounded time and persists. Then $D\le1$ and $u'>0$. Before this time use $u'\ge-1$ from entry or initial time. This bounds $y$ away from zero and the filter does the same for $z$.

The characteristic polynomial at $(1,1,1)$ is

$$
 t^3+(a+b+\gamma+p\beta)t^2+[(a+b)\gamma+ap\beta+b+\beta\gamma]t+\gamma(b+a\beta).
$$

The coefficients are positive and $(a+b+\gamma)(b+\beta\gamma)>\gamma(b+a\beta)$. The cubic Hurwitz criterion gives local asymptotic stability. The compact omega-limit set $\Omega$ of an arbitrary positive orbit has a complete trajectory in it through each point, by taking limits of time translates and using uniqueness. If $\Omega$ contains the equilibrium, the original orbit enters its attracting neighborhood and converges.

## 2. Bounds on the limit set

All extrema below are on $\Omega$. We have $S\le X$ by (1) at a maximum. In particular $y\le A/a$ and, writing $t_+=\max(t,0)$,

$$
 a u_+\le .25,\qquad a u_+^2\le .86 .
$$

Indeed $a\log^j((9/4)/a)$ is increasing for $j=1,2$ on this interval, and $2<\log(31.5)<3.46$.

### The maximum of the delayed variable

At either extremum of $z$ we have $y=z$. Let $z_{\max}=\max_\Omega z$. On $z\ge1$ put

$$
 g(u)=1+\beta\max(pu,-1)\le D,\quad
 \Phi(u)=\int_0^u g(s)\,ds,\quad
 \sigma=.075+\ell\beta p.
$$

The bound on $g$ follows from $e^{pu}\ge\max(1+pu,0)$ and $z^\rho\ge1$. From (1),

$$
 (S+a\Phi)'/b=1-y-\ell\beta\max(pu,-1)+\ell(g-D)P .
$$

We first prove, for all real $u$,

$$
 .075(y-1)+\ell\beta\max(pu,-1)\ \ge\ \sigma(y^\gamma-1)/\gamma . \tag{2}
$$

For $u\ge0$ compare power series to obtain
$(e^{\gamma u}-1)/\gamma-u\le\gamma(e^u-1-u)$ and use $\sigma\gamma\le(.075+1.25)/42<.075$.
Write $u=-t$ otherwise. The difference of the two sides of (2) is

$$
 .075(e^{-t}-1+t)+\ell\beta(pt-1)_+
       -\sigma\left[t-(1-e^{-\gamma t})/\gamma\right].
$$

The bracket is between zero and $\gamma t^2/2$. For $t\le1$, $e^{-t}-1+t\ge t^2/4$ by integrating $1-e^{-s}\ge s/(1+s)$, and $.075/4>(.075+1.25)/84$. Take $(l_-,l_+,n)=(.75,1,19)$ or $(1,1.25,22)$ according to the interval containing $\ell$. For $1\le t\le n$ the difference is minimized in $0\le p\le1$ at $p=1/t$ by the slopes on either side. Then $e^{-t}-1+t\ge t/e>.36t$ by monotonicity of $(1-e^{-t})/t$. Use $\gamma\le1/(56\ell)$ to get

$$
 \sigma\gamma t^2/2\le (.075n/l_-+1)t/112<.075\cdot.36t .
$$

For $t\ge n$ the left side of (2) is at least $-.075-l_+$ and the right side at most $-.075(n-n^2/(112l_-))<-.075-l_+$. This proves (2).

To bound $z_{\max}$, let

$$
 L_0(z)=1+1.39\sqrt{1-1/z},\quad
 H_0^\sharp(z)=.925\int_1^z L_0(\xi)\,d\xi+\sigma(z^\gamma-1)/\gamma,\quad
 J_0=H_0^\sharp(z)+c(S+a\Phi).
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

If $z_{\max}>1$, the maximum of $J_0$ on $\Omega\cap\{z\ge1\}$ must therefore occur at $z=1$, using a complete trajectory through a maximizer. There $a\Phi\le .25+.43\beta p$ by the bounds on $u_+$. At $z=z_{\max}$ we have $y=z_{\max}$ and $\Phi\ge0$. Thus $H_0^\sharp(z_{\max})\le(X+.25+.43\beta p)/4$. If $z_{\max}\ge1.4$, then $\ell\beta p\log z_{\max}\ge .43\beta p/4$ since $\log1.4>.33$. Use $(z_{\max}^\gamma-1)/\gamma\ge\log z_{\max}$ and integrate $\sqrt{(\xi-1)/z_{\max}}$ as a lower bound to obtain

$$
 .925(z_{\max}-1)\left(1+\frac{2\cdot1.39}{3}\sqrt{(z_{\max}-1)/z_{\max}}\right)+.075\log z_{\max}\le(X+.25)/4 .
$$

At $z_{\max}=1.45$ the left side exceeds $(7/3+.25)/4$ using $\sqrt{.45/1.45}>.55$ and $\log1.45>.37$. At $z_{\max}=1.4$ it exceeds $(2+.25)/4$ using $\sqrt{.4/1.4}>.53$. By monotonicity,

$$
 z_{\max}\le1.45,\qquad z_{\max}\le1.4\quad\text{when }\ell\ge1 . \tag{3}
$$

### Excursions, slope bounds and history

While $y\le1/4$, $N_0=S-b/4\le x$ satisfies $N_0'\ge b(A-1/4-\ell N_0)$. A stay extending to the infinite past would imply $P\ge r_0>1$ throughout by comparison, contradicting compactness. Here $r_0$ is a lower bound on $(1+.75/\ell)/D$. Take $35/29$ for $\ell\le1$ and $8/7$ for $\ell\ge1$, by (3). At elapsed time $t$ since entry with $N_0=x>0$, we have $P\ge r_0(1-e^{-at})$. Integrating the positive part of the deficit from one gives

$$
 -au\le a\log4+1-(r_0-1)\log(r_0/(r_0-1))
 \le\begin{cases}.74&(\ell\le1),\\ .81&(\ell\ge1).\end{cases}
$$

Use $\log4<1.4$, $\log(35/6)>1.74$ and $\log8>2.07$. The bounds also hold for $y>1/4$ and transfer to $v$ by $y=z$ at extrema of $z$. For $s$ between $u$ and $v$ write

$$
 h=e^s,\quad d_s=\beta e^{ps+\rho v},\quad D_s=\alpha+d_s,\quad
 q_s=(e^{\gamma(s-v)}-1)/b=c(s-v)M_s,\quad
 M_s=\int_0^1 e^{t\gamma(s-v)}\,dt .
$$

Drop subscripts at $s=u$ except on $M_u$. Since $|\gamma(s-v)|\le\max(.99/3,1.06/4)=.33$ and $e^{.33}<1.4$, the exponential tangent and chord give

$$
 |bq_s|\le.40,\quad .83\le M_s\le1.20,\quad |q_s|\le.30|s-v|. \tag{4}
$$

For $s\le v$ use $M_s\le1$. When $\ell\ge1$ the exponent is bounded in magnitude by $.265$, giving $|bq_s|\le.305$. For $u>v\ge0$ use $\gamma(u-v)\le1/(16\ell)\le1/12$. Then $bq\le.09$, $M_u\le1.045$ and $q_s\le.262(u-v)$. If also $\ell\ge1$, $bq\le.065$.

For $T=v-u>0$ there is a further bound. On a complete trajectory in $\Omega$, taking the given point at time zero gives $u(-t)\le u+t\le v$ for $0\le t\le T$ since $u'\ge-1$. Scalar comparison gives $v(-t)\ge v$ and then $d v(-t)/dt\ge1-e^{-\gamma(T-t)}$. Thus

$$
 b\int_u^v|q_s|\,ds=T-\frac{1-e^{-\gamma T}}{\gamma}
 \le\min(\log z_{\max}-v,\gamma T^2/2). \tag{5}
$$

## 3. Reference graph and two choices of energy

For $v$ in the necessary range define the graph by

$$
 w=1-\ell C,\quad C=d_*-\beta,\quad d_*=\beta w^p e^{\rho v},\quad
 D_*=1+C,\quad \hat u=\log w,\quad R=\ell d_*/w .
$$

For $p>0$, $w-1+\ell(\beta w^p e^{\rho v}-\beta)$ increases from a negative value to infinity. At $p=0$ the formula $w=1-\ell\beta(z-1)$ is positive near the required interval. The graph is smooth and $\operatorname{sgn}C=\operatorname{sgn}v$. For $v\ge0$, $0\le C\le\beta(z-1)$. For $v\le0$, $-\beta<C\le0$. Consequently

$$
 .5\le1-\beta/2\le w\le9/4,\qquad |\hat u|\le.82,\qquad
 a|s-\hat u|\le.87,\qquad d_*\le1.45 .
$$

In particular $R\le3.5$ by (3), using $w\ge.55$ at $\ell\le1$. Implicit differentiation gives

$$
 C_v=\frac{\rho d_*}{1+pR},\qquad
 C_{vv}=\rho C_v V_1,\qquad V_1=\frac{1-pR^2}{(1+pR)^2}. \tag{6}
$$

Put $j=\ell C$, $Q_1=\ell\beta$, $t=\sqrt p$. For $v\ge0$ use $(1-j)^p z^\rho\le(1-pj)(1+\rho(z_{\max}-1))$ to get $(1+pQ_1)j\le Q_1(z_{\max}-1)\rho$. At $\ell\le1$ this gives $(1+t)j\le.90(1-t)$ by $Q_1(1+t)^2\le(1+Q_1)(1+Q_1t^2)$. Hence $t(Q_1+j)\le1-j$ and $V_1\ge0$. This also holds for $v\le0$ at these ratios since $R\le Q_1$.

At $\ell\ge1$, use $j\le .5\rho/(1+1.25p)$, also true for $v\le0$. Then

$$
 R\le B=\frac{\ell D_*}{w}=\frac{1+\ell}{w}-1
 \le B_0(p)=\frac{28+17p}{8+28p},\qquad tR\le5/4. \tag{7}
$$

The last bound follows from $(5/4)(8+28t^2)-t(28+17t^2)=(1-t)(17t^2-18t+10)\ge0$.

### The shift

Set $G_s=h-w$, $\Delta_s=d_s-d_*$, $\theta_s=d_s/d_*$ and choose one of the following functions. The choice is fixed along each trajectory.

| Case | Range | $\kappa_s$ |
|---|---|---|
| Linear | $\ell\le1$ or $p\ge b$ | $k=\nu\alpha$ |
| Weighted | $\ell>1$ and $p<b$ | $\nu D_s$ |

The weighted estimates below also hold at $p=b$. Define

$$
\begin{aligned}
 N_s&=\int_{\hat u}^s\kappa_\xi\,d\xi,\quad
 \zeta_s=m C_v-b\,\partial_v N_s,\quad
 f_1=m-a\kappa_{\hat u}/w,\quad Z=f_1 C_v,\\
 r&=1+b-S+mC-bN,\qquad J=\Delta+b(G+N),\\
 H&=mG-aN+\zeta_u q,\qquad F=DH+\kappa_u J .
\end{aligned}
$$

Here $\zeta_u$ and $\kappa_u$ denote evaluation at $s=u$. Use $\partial_s,\partial_v$ for partial derivatives. We have $\hat u_v=-\ell C_v/w$. In the linear case $\zeta_s=Z$, $k/w\le5/16$ and $f_1\ge29/32$. In the weighted case put

$$
 Y_s=\int_{\hat u}^s d_\xi\,d\xi,\qquad L_s=Y_s/d_*,
 \qquad F_s^\circ=f_1-\tfrac a2(1+pR)L_s .
$$

Then $pY_s=\Delta_s$ also at $p=0$, $f_1=1-a-aB/2\ge22.5/28$, and
$\zeta_s=Z-(a/2)\rho Y_s=C_v F_s^\circ$. In both cases $Z>0$. Directly from (1),

$$
 D u'=-(r+J),\quad r'=b(H-\ell r-\kappa_u u'),\quad
 \partial_v J=\rho d-\zeta_u,\quad
 \partial_v H=\ell\zeta_u+q\,\partial_v\zeta_u-c\zeta_u e^{\gamma(u-v)} .
$$

### The potential and its derivative

Take $\eta=.16\alpha$ for $v\le0$ and $\eta=1.6$ for $v>0$. Put $\delta_1=0$ in the weighted case. In the linear case put

$$
 E_1=\rho(-V_1)_+,\qquad \chi=\min(1,\max(0,-2v-1)),\qquad
 \delta_1=\frac{Z\alpha}{b}E_1(.34-v)\chi .
$$

Specify $\Psi_u=F$ and $\Psi_v(v,v)=\zeta_v^{\rm diag} J(v,v)/b+\eta C/c+\delta_1$, with $\zeta_v^{\rm diag}=\zeta_s|_{s=v}$. Explicitly take $\int_v^u F(s,v)\,ds$ plus a primitive in $v$ of $F(v,v)+\Psi_v(v,v)$. Here $\eta C$ is continuous since $C(0)=0$, and $\delta_1$ is continuous. This defines a continuously differentiable potential near the required set.

Set $\mathcal E=r^2/(2b)+\Psi$. Direct differentiation gives
$$
 -\mathcal E'=(\ell-\kappa_u/D)r^2+JH+\kappa_u J^2/D-bq\Psi_v .
$$
Write $J_s=J(s,v)$ and
$$
 K=\partial_v F(s,v)-\partial_s(\zeta_s J_s)/b,\qquad
 I=q\int_v^u K\,ds,\qquad
 B_s^\circ=(\rho d_s\zeta_s+D_s\partial_v\zeta_s)q_s-D_s\zeta_s c e^{\gamma(s-v)}.
$$
Thus $\Psi_v=\zeta_u J/b+\eta C/c+\delta_1+\int_v^u K\,ds$. Using $\partial_s\zeta_s=-b\partial_v\kappa_s$, the terms outside $B_s^\circ$ in $K$ are
$$
 \rho d_s(mG_s-aN_s+\kappa_s)+2(\partial_v\kappa_s)J_s+
 \zeta_s(\ell D_s-h-2\kappa_s-pd_s/b).
$$

In the linear case put $A_s=mG_s+k[1-a(s-\hat u)]$. Using $\ell D_s-2k=\ell d_s$ gives

$$
 K=Z\left[\left(\theta_s+\frac{p\ell d_s}{w}\right)\frac{A_s}{f_1}
       +\ell d_s-h-\frac{p d_s}{b}\right]+B_s^\circ . \tag{8}
$$

In the weighted case $2\partial_v\kappa_s=\ell\rho d_s$. Cancellation of the terms in $N_s$ gives

$$
 K=\rho d_s[G_s+\nu D_*+3\nu\Delta_s]-\zeta_s(h+p d_s/b)+B_s^\circ . \tag{9}
$$

In the linear case drop $\kappa_u J^2/(bD)\ge0$ from $-\mathcal E'/b$. In the weighted case combine $\nu J^2/b$ with the scalar product. With $W_0=G+N+\Delta/b$ we obtain

$$
\begin{aligned}
 -\mathcal E'/b&\ge \nu r^2/b+U+\eta C M_u(v-u)-I-q\delta_1,\\
 U&=\begin{cases}
 W_0(mG-aN)&\text{linear},\\
 W_0[(1-a/2)G-aN/2+\nu\Delta]&\text{weighted}.
 \end{cases}
\end{aligned} \tag{10}
$$

### Available scalar bounds

The terms $G,N,\Delta$ have matching signs up to zeros. In either case $|N|\le\kappa_{\hat u}|G|/w$ for $u\ge\hat u$ since $\kappa_s/e^s$ decreases. For $u<\hat u$ use $\kappa_s\le\kappa_{\hat u}$ and $t/(1-e^{-t})\le1+t$ at $t=\hat u-u$. Thus $a|N|\le(\kappa_{\hat u}/w)(a+.87)|G|$. The following coefficients $\lambda_1$ satisfy
$$
 U\ge\lambda_1(G^2+|GN|+G\Delta/b).
$$

| Case | All | $v\le0$ | $u\ge\hat u$ |
|---|---:|---:|---:|
| Linear | .63 | .63 | .90 |
| Weighted | .14 | .66 | .90 |

Indeed use $k/w\le5/16$ or $\nu D_*/w\le1.75$, improved to $.625$ for the weighted case at $v\le0$.

We will prove on the limit set
$$
 U+\eta C M_u(v-u)-I-q\delta_1\ge .10 G^2 \tag{11}
$$
with a strictly positive left side also when $u=\hat u$ and $v\ne0$.

## 4. Reversed integral with the linear shift

Suppose $u\le v$, so $I=|q|\int_u^v K\,ds$. The correction $-q\delta_1$ is nonnegative.

### Curvature

By (6), $\partial_v Z/Z=\rho V_1-ak\ell C_v/(w^2 f_1)$. The magnitude of the second term is at most $b\ell^3\cdot1.45/(4 f_1)$ since $C_v\le1.45\beta$ and $\alpha\beta/(1-\beta/2)^2\le1/2$ by $(1-1.5\beta)^2\ge0$. Multiplication by $|q_s|\le c(v-s)$ costs at most $c(1.25)^2\cdot1.45\cdot1.06/(4 f_1)<.70c$, covered by $c e^{\gamma(s-v)}$. Therefore
$$
 B_s^\circ/Z\le-(\rho-E_1)d_s |q_s|+\alpha E_1 |q_s|.
$$

If $E_1>0$ we have $\ell>1$ and $t=\sqrt p>.36$ because $8+28t^2-t(28+17t^2)$ is decreasing and positive on $[0,.36]$. By (7), $p>1/8$ and $E_1\le(9/16)(1-t)/(1+t)<.28$. If also $v\le0$ then $R\le\ell\beta$ implies $t>.8$, $\beta>.8$, $E_1\le1/16$ and $E_1/\rho\le9/64$.

We retain $(\rho-E_1)d_s\ge Z\theta_s$. Indeed when $B_1=tR>1$, $B_1-1/B_1\le.45<t(1+t)\le t(1+t B_1)$ gives $pR^2-1\le pR(1+pR)$. For $E_1=0$ use $Z\le\rho d_*$.

For $v\le-1$ the contribution of $\alpha E_1$ to $I$ is at most $|q|\delta_1$ by (5) and $\log1.4<.34$ when $E_1>0$. For $v\ge-1$ and $E_1>0$ use
$$
 b\int_u^v|q_s|\,ds\le\min(.34-v,T^2/112),\qquad
 \int_u^v p d_s\,ds=\beta z(1-e^{-pT})\ge.6\beta z\min(1,pT).
$$
Here $E_1\alpha/(\beta z)$ is at most $.28/2$ for $v\ge0$ and $(1/16)(3/4)$ for $-1\le v<0$. If $pT\le1$, use $T^2\le64pT$. Otherwise use $.34$ and $1.34$ respectively for the first minimum. Thus
$$
 \alpha E_1\int_u^v |q_s|\,ds\le\frac1{6b}\int_u^v p d_s\,ds .
$$
In both ranges, one sixth of the last negative term in the bracket of (8), together with $-q\delta_1$, suffices for this curvature cost.

### Remaining terms

Put $\mathcal L(t)=t-1-\log t$. For $h\le w$ or $h\le z$ we have
$$
 \frac{A_s}{f_1}+\ell d_*
 =h+\ell-1+2\ell C-2k+\frac{k}{f_1}[1+a\mathcal L(h/w)]
 \le h+\ell-1+2\ell C. \tag{12}
$$
Indeed if $\hat u-s\ge2$ then $1-e^{s-\hat u}\ge1-e^{-2}>.82\ge\hat u$, so $a\mathcal L(h/w)\le-as\le.81$. If $0\le\hat u-s\le2$ use $2a$. For $w<h\le z$ use $a(h/w-1)\le1.9a$. In all cases $1.81\le2f_1$.

Here $h\le z$. The term involving $p\ell d_s/w$ in (8) costs at most $2.9p d_s$ inside the bracket. Use $m/f_1\le1.025$, $k/(wf_1)\le.345$ and $G_s/w\le1.9$ if $h>w$. If $h\le w$ drop $m G_s$ and use $1-a(s-\hat u)\le1.87$.

When $\theta_s\le1$, (12) leaves at most $\theta_s(\ell-1+2\ell C)$ after subtracting $h$. When $\theta_s>1$, we have $h>w$, $v>0$, $d_*\ge2/3$ and
$$
 (\theta_s-1)(h+2\ell C)
 \le p d_s\log(h/w)(h+2\ell C)/d_*\le3.94p d_s
$$
by $\log2.9<1.07$. Thus the remaining expression is at most $\theta_s(\ell-1)+2\ell C$ in the latter case.

If $\ell\le1$, $6.84b<5/6$ suffices to absorb these two costs. For $\ell>1$ in this case $p\ge b$ and
$$
 5/6-6.84/(14\ell)\ge1.5(\ell-1).
$$
The difference is concave and positive at both endpoints. This also covers $\theta_s(\ell-1)$ when $v>0$, or $\theta_s(\ell-1+2\ell C)$ when $v\le0$, since
$\ell-1+2\ell\min(C,0)\le1.5(\ell-1)d_*$.

For $v\le0$ we get $I+q\delta_1\le0$. For $v>0$ with $\theta_s^\circ=\min(1,\theta_s)$ we have
$$
 I+q\delta_1\le |q|Z\int_u^v\theta_s^\circ(2\ell C-Z|q_s|)\,ds
 \le M_u(v-u)\frac{2\ell^2 C^2}{.83}
 \le1.51 C M_u(v-u) . \tag{13}
$$
Indeed $|q_s|\ge.83c(v-s)$, so integrate the positive part of the affine bound over $s\le v$ and use $\ell C\le.5$.

## 5. Reversed integral with the weighted shift

Now $\ell>1$ and $p\le b$. Throughout $u\le s\le v$ we have $pR\le a d_*/w\le.20$, $(s-\hat u)_+\le\log2.8<1.03$ and $\theta_s\le1.08$. By the exponential chord bound $(L_s)_+\le1.03(1+1.08)/2<1.08$, so $F_s^\circ\ge.75$.

### The coefficient of $q_s$

Write $H_1=\ell\alpha/w=B-R\le.625$. Differentiating (6) and the formula for $F_s^\circ$ at fixed $s$ gives
$$
 \frac{\partial_v\zeta_s}{\rho\zeta_s}
 =V_1-\frac{aR[H_1+\theta_s(2+R+pR)]}{2(1+pR)F_s^\circ}.
$$
Here $\partial_v R=\rho R(1+R)/(1+pR)$ and $\partial_v L_s=\theta_s\rho R/(1+pR)$. We show
$$
 \Lambda_s=1+\left(1+\frac{H_1}{\theta_s R}\right)
     \frac{\partial_v\zeta_s}{\rho\zeta_s}
 \ \ge\
 \begin{cases}.57&s\le\hat u,\\0&s>\hat u.\end{cases} \tag{14}
$$

For $s\le\hat u$ replace $F_s^\circ$ by its lower bound $f_1$ and put $A_1=aR/[2(1+pR)f_1]$. We have $V_1\ge.24$ as checked below, so $V_1-A_1 H_1\ge0$. Thus
$(1+H_1/(\theta R))[V_1-A_1 H_1-A_1\theta(2+R+pR)]$ decreases in $\theta>0$. Use $\theta=1$, $R+H_1=B$ and $f_1\ge(26-B)/28$ to obtain
$$
 \Lambda_s\ge 1+V_1-\frac{B(2+B)}{26-B}.
$$
For each row take $D_0=B_0(p_{\rm left})$, $P_0=p_{\rm right}$ from (7). Since $B_0$ decreases and $1-P_0 D_0^2>0$, the next two columns give lower bounds using $V_{\min}=(1-P_0 D_0^2)/(1+P_0 D_0)^2$.

| $p$ range | $V_{\min}$ at least | $1+V_{\min}-D_0(2+D_0)/(26-D_0)$ at least |
|---|---:|---:|
| $[0,.02]$ | .24 | .80 |
| $[.02,.04]$ | .24 | .66 |
| $[.04,.06]$ | .24 | .57 |
| $[.06,1/14]$ | .24 | .59 |

For $s>\hat u$ use $R+H_1/\theta_s\le B$ and $H_1+\theta_s(2+R+pR)\le1.08(2+3.5+.20)$. Thus $\Lambda_s\ge1+.24-3.5\cdot1.08\cdot5.70/(28\cdot.75)>0$, proving (14).

### Integrating the two parts

Put $\underline f_s=\min(f_1,F_s^\circ)$. Since $1-1/\theta_s\le p(s-\hat u)$,
$$
 h\left[1-\frac{F_s^\circ}{(1+pR)\theta_s}\right]
 \le h(1-\underline f_s)+p h\,\frac{R+(s-\hat u)_+}{1+pR}.
$$
The second term and $3\nu(\Delta_s)_+$ are at most
$$
 \big[2.8+1.4\cdot1.03\cdot1.5+1.5\cdot1.08\cdot1.2\big]\,
 \frac{p\ell d_*}{1+pR}\le\frac{p\zeta_s}{b\rho}.
$$
Use $h/w\le2.8$, $\Delta_s=p d_* L_s$ and, when $s>\hat u$, $v>0$ and $d_*\ge2/3$. The last inequality uses $1/a\ge14$ and $F_s^\circ\ge.75$. This includes $p=0$. From (9) and (14),
$$
 K/(\rho d_s)\le -w+\nu D_*+h(1-\underline f_s)-\Lambda_s\zeta_s|q_s| . \tag{15}
$$

For $s\le\hat u$ the first three terms are at most $\nu(1+a)(1+C)-m(1-\ell C)$. This is negative when $v\le0$, giving $I\le0$ there. For $v>0$ it is at most $1.19 C$ by maximizing at $\ell=5/4$, $a=1/14$, and checking $C=0,.4$. Here $\zeta_s\ge Z$, $d_s\le d_*$, $|q_s|\ge.895 c(v-s)$ by $\gamma(v-s)\le(.81+.34/14)/4<.21$. Integrating the positive part as in (13), the contribution to $I$ is bounded by
$$
 C M_u(v-u)\frac{1.19^2\cdot.4\cdot1.2}{2\cdot.895\cdot.57\cdot(22.5/28)}
 \le .84 C M_u(v-u),
$$
using $\rho d_*/Z=(1+pR)/f_1$.

For $s>\hat u$ necessarily $v>0$. The first three terms in (15) are at most
$$
 -.375+1.875 C+.1(1+1.75+.6\cdot1.08)\le1.79 C
$$
by $h\le1.4$, $a\le1/14$ and the formula for $F_s^\circ$. Since $d_s\le1.4$ and this segment has length at most $1.03$, the cost is at most $(1.79\cdot1.4\cdot1.03/4)C M_u(v-u)<.65 C M_u(v-u)$ when $u<v$.

### Conclusion for both reversed integrals

For $v>0$ the correction with $\eta=1.6$ covers the bounds strictly when $u<v$. For $v\le0$, $u\le v\le0\le\hat u$ gives $\ell|C|\le|G|$. Since $M_u\le1$ and $|N|\ge\nu\alpha|u-\hat u|$, the cost of the correction is at most $.32|GN|/\ell^2\le.57|GN|$. This proves (11) using the table after (10). In this orientation $u=\hat u$ and $v\ne0$ require $v>0$, $u<v$, giving strictness.

## 6. Forward integral

Suppose $u>v$. Then $d_s\le\beta h$, $q_s\ge0$. We will use $t\le e^t-1$ and $t^2\le.8(e^t-1)$ for $t\ge0$. For the second inequality retain the first three nonconstant Taylor terms and use $t+t^3/6\ge(2/\sqrt6)t^2$.

We give pointwise bounds for $K$ and then integrate them. Put
$$
 \mathcal P_s=\partial_s(\Delta_s G_s)=\Delta_s h+p d_s G_s,\qquad
 \mathcal B_s=\rho\zeta_s(\alpha+2d_s)q_s .
$$

### Linear shift

Since $\partial_v Z\le\rho Z$, $B_s^\circ\le\mathcal B_s$. For $s\ge\hat u$ put $P_1=\max(1,R)$. We have
$$
 K\le \rho P_1\mathcal P_s+\frac{ak}{w}hG_s
   + Z\theta_s(\ell-1+2\ell C)-.9p Z d_s/b+\mathcal B_s . \tag{16}
$$
Indeed $k[1-a(s-\hat u)]/f_1\le2k$ and $m/f_1=1+ak/(wf_1)$. Hence
$$
 \theta_s(A_s/f_1+\ell d_*)-h
 \le(\theta_s-1)h+\theta_s(\ell-1+2\ell C)+\frac{ak}{wf_1}\theta_s G_s.
$$
The first term times $Z$ together with the part $mZp\ell d_s G_s/(wf_1)$ in (8) is bounded by $\rho P_1\mathcal P_s$ since $Z/d_*\le\rho$ and $m\ell C_v/w\le\rho R$. Also $Z\theta_s/f_1\le d_s\le h$. The part of $p\ell d_s A_s/(wf_1)$ involving $k$ uses less than $.1 p d_s/b$, since $1.87ak/(wf_1)<.1$.

For $s<\hat u$ we have $v<0$. Use (12), $\theta_s\le1$, $G_s\le0$ and the same bound on the part involving $k$. This proves (16) with its first two terms omitted.

For $\ell>1$ the present case has $p\ge b$ and $\ell-1\le.375\beta=.375(d_*-C)$. Hence $.4p Z d_s/b$ suffices to eliminate the extra constant for $C\ge0$ or to leave a coefficient at least $2\ell-.375$ on $C<0$. For $\ell\le1$ simply drop $\ell-1$. In particular the last three terms in (16) are bounded by
$$
 \begin{cases}
   2\ell C\, Z\theta_s+\mathcal B_s & v\ge0,\\
   -1.5 A_2 Z\theta_s+\mathcal B_s-.5pZ d_s/b & v<0,\quad A_2=-C .
 \end{cases} \tag{17}
$$

### Weighted shift

Here $0<\zeta_s$ throughout the forward interval. Indeed for $s\ge\hat u$, $a(s-\hat u)\le.25+.70/14=.30$ since $w\ge.5$. Thus $p(s-\hat u)\le.30$, $\theta_s\le1.35$ and
$F_s^\circ\ge f_1-.15\cdot1.20\cdot1.35>.55$. For $s\le\hat u$ use $F_s^\circ\ge f_1$. Hence $\zeta_s\ge a Z$. The derivative formula in Section 5 also gives $\partial_v\zeta_s\le\rho\zeta_s$, so $B_s^\circ\le\mathcal B_s$.

Put $L=Z/(\rho d_*)=f_1/(1+pR)$ and $P_2=\max(1+3\nu,R)$. For $s\ge\hat u$ we claim
$$
\begin{aligned}
 K\le{}&\rho P_2\mathcal P_s+
  a\rho d_*(1+\nu D_*/w)G_s+(a/2)\rho Y_s h\\
 &+\rho d_s(\nu D_*-f_1 w)+\mathcal B_s . \tag{18}
\end{aligned}
$$
To see this, write
$$
 \rho d_s G_s-Z h
 =\rho\Delta_s h+\rho d_*(1-L)h-\rho d_s w
 \le \rho\Delta_s h+\rho d_*(1-L)G_s-\rho d_s Lw.
$$
Use $1-L=a(1+\nu D_*/w)+pR L$ and
$\rho d_* pR L G_s\le\rho R p d_sG_s$. Also $3\nu\rho d_s\Delta_s\le3\nu\rho h\Delta_s$. Replacing $-Z h$ by $-\zeta_s h$ adds $(a/2)\rho Y_s h$. Finally the difference between $-Lw$ and $-f_1 w$ costs $\rho d_s pR L w=p\ell Z d_s$, covered by $p\zeta_s d_s/b$. These comparisons in (9) yield (18).

If $s<\hat u$ then $v<0$, $\theta_s\le1$ and $\Delta_s\le0$. Use $\zeta_s\ge Z$ and $G_s-Lh/\theta_s\le-Lw$. With the same replacement of $-Lw$ we obtain (18) with its first line omitted.

### Integrating the product and error terms

For the first two terms of (16) or the first line of (18), integrate on the part of $[v,u]$ with $s\ge\hat u$ and multiply by $q$. If this part is empty their contribution is zero. Otherwise $u\ge\hat u$ and the product at the lower endpoint is nonnegative. Thus the product costs at most $(bq)P_i G\Delta/b$ with $i=1,2$. The other terms use $\partial_s G_s^2=2hG_s$ and $Y_s\le(d_*/w)G_s$ by monotonicity of $d_s/h$. Their total cost is at most
$$
 \frac{a q}2 G^2
 \begin{cases}
 k/w&\text{linear},\\
 (d_*/h_{\min})(1+\nu D_*/w)+d_*/(2w)&\text{weighted},
 \end{cases}
$$
where $h_{\min}=\max(w,z)$ on the interval.

The table bounds these contributions after multiplication by $q$.

| Range | Product as multiple of $G\Delta/b$ | Other terms as multiple of $G^2$ |
|---|---:|---:|
| Linear, $v\ge0$ | .315 | .018 |
| Weighted, $v\ge0$ | .228 | .135 |
| Linear, $v<0$ | .50 | .079 |
| Weighted, $v<0$ | .877 | .325 |

Indeed at $v\ge0$ use $R\le3.5$, $d_*\le z$, $d_*/w\le2.8$ in the weighted case and $bq\le.09$ or $.065$ as above. At $v<0$ use $d_*\le1\le w$, $R\le1.25$, $P_2\le2.875$, and $bq\le.40$ or $.305$. In the linear rows use $a q\le1.25 bq$. In the weighted rows use $a q\le.065$ and $a q\le.305$ respectively, by monotonic decrease of $\ell(e^{t/\ell}-1)$ in $\ell\ge1$ for $t=1/16$ and $t=1.06/4$.

### Nonnegative $v$

Write $l=u-v>0$, $E_2=y-z$. We have $l\le E_2$, $l^2\le.8E_2$, $G\ge E_2+(1+\ell)C$. Also $\delta_1=0$. The term with $C$ in (17) is at most $h$ because $2\ell C\le1$ and $Z\theta_s\le d_s$. The corresponding term in (18) is at most $h$ since $\nu D_*\le.875$ in the weighted case. Moreover $\zeta_s\le Z\le1.45$, $\alpha+2d_s\le2h$. Thus the remaining integral costs at most
$$
 .262 l E_2(1+2\cdot1.45\cdot .262 l)\le(.262+.160)G^2 .
$$
The diagonal term costs at most $1.6\cdot1.045 C E_2\le.24G^2$ since $G^2\ge4(1+\ell)C E_2$. The square costs, including the first two rows of the table, are at most $(.135+.262+.160+.24)G^2=.797G^2$. Since $u\ge\hat u$, the $.90$ scalar coefficient suffices for (11).

### Negative $v$

Put $A_2=-C>0$, $T_0=\hat u-v>0$, $X_2=(u-\hat u)_+$. We have $w=1+\ell A_2\ge1$, $d_*=\beta-A_2=\beta w e^{-\rho T_0}$ and
$$
 d_*\rho T_0\le2.25 A_2,\qquad
 d_*\rho^2 T_0^2\le1.8 A_2,\qquad
 d_*\rho T_0\le.84 . \tag{19}
$$
Indeed $d_*(e^{\rho T_0}-1)=(1+\ell\beta)A_2$. Apply the two exponential inequalities at the start of Section 6, and use $\beta w/e\le2.25/e<.84$.

First consider the $2\rho\zeta_s d_s q_s$ part of $\mathcal B_s$. Use $q_s\le.30[\min(s-v,T_0)+(s-\hat u)_+]$. In (17) the part from the minimum is at most $1.35 A_2 Z\theta_s$ by (19). This is covered by the negative term there. In the weighted case
$$
 \zeta_s\le \rho d_*[1+(a/2)(\hat u-s)_+],\qquad
 \zeta_s \min(s-v,T_0)\le \rho d_* T_0 .
$$
For the latter use $a T_0/2\le.435$ and $(1+(a/2)t)(T_0-t)\le T_0$ for $0\le t\le T_0$. The minimum therefore costs at most $1.35 A_2\rho d_s$ pointwise. This is covered by $\rho d_s(\nu D_*-f_1w)$ in (18) since $\nu(1+a)-m<0$ and $\nu(1+a)+m\ell\ge1.46$ when $\ell\ge1$.

The bound on $\zeta_s$ just given also holds in the linear case. The $\alpha$ part of $\mathcal B_s$ costs at most
$$
 .30 q\alpha\rho^2 d_*\left[T_0^2+X_2^2+\frac{a T_0^3}{12}\right].
$$
Indeed integrate $s-v$ using $(u-v)^2/2\le T_0^2+X_2^2$, and $\int_v^{\hat u}(\hat u-s)(s-v)\,ds=T_0^3/6$. By $c\le1/4$ the terms with $T_0$ cost at most
$$
 \tfrac14\cdot.30\cdot1.8(1+.87/12)\alpha A_2 q/c
 \le .145\alpha A_2 q/c .
$$
The diagonal correction contributes $.16\alpha A_2 q/c$, leaving $.015\alpha A_2 q/c>0$.

If $X_2>0$ then $G=w(e^{X_2}-1)\ge X_2$, $X_2^2\le.8G$ and $\int_{\hat u}^u d_s\,ds\le G$. Combining the $X_2^2$ cost with the $(s-\hat u)_+$ part gives at most
$$
\begin{aligned}
 .30 q\rho^2 d_*(\alpha X_2^2+2X_2 G)
 &\le .30^2(7/3)\rho^2 d_*(T_0+X_2) X_2 G\\
 &\le .30^2(7/3)(.84+.8)G^2\le .345G^2 .
\end{aligned}
$$
If $X_2=0$ both costs vanish.

It remains to cover $q\delta_1$ in the linear case. If $E_1\chi>0$, then $v<-.5$, $p>.64$, $d_*>.8$, $\alpha<.2$ and $\rho T_0<\log1.25<.224$ since $1<R=\ell\beta e^{-\rho T_0}$. Hence $E_1(.34-v)\le(9/64)(.36\cdot.34+.224)<1/16$. For $y\ge.8w$ we have $d\ge.8d_*$, $\beta z/d_*=(z/w)^p\le e^{-.32}<.73$. The retained half of $p Z d_s/b$ in (17) integrates to $Z(d-\beta z)/(2b)$, sufficient since $\alpha/16<.07d_*/2$. For $y<.8w$ use $|G|\ge.2$, $|\Delta|\ge.128 d_*$ by concavity, and $Zq\le.30\cdot.224 d_*$. Then $q\delta_1\le .04 G\Delta/b$.

If $X_2>0$, the combined square costs in either case are at most $(.325+.345)G^2$. The coefficient needed on $G\Delta/b$ is at most $.50+.04$ in the linear case and $.877$ in the weighted case. These are covered by the $.90$ scalar bound. If $X_2=0$ the product and error terms above the graph are absent and the possible $.04G\Delta/b$ charge is covered by the $v\le0$ column. This proves (11) and preserves strictness when $u=\hat u$.

## 7. Conclusion

On the compact positive limit set (10) and (11) give
$$
 \boxed{-\mathcal E'/b\ge \nu r^2/b+.10G^2.}
$$
When $G=0$ and $v\ne0$ the derivative is strictly negative by Sections 4–6. A zero derivative therefore requires $v=0$, $y=w=1$ and $r=1-x=0$. At a minimum of $\mathcal E$ on the limit set the derivative along a complete trajectory through that point vanishes. Thus the equilibrium belongs to the limit set and Section 1 gives convergence and stability in the original variables.

The result holds for each fixed admissible parameter choice. There is no assertion at the auxiliary boundaries $\beta=1$, $\gamma=0$ or $b=0$, or of a common convergence rate as these boundaries are approached.
