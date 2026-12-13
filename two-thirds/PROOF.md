# Global stability through two-thirds saturation for every incidence exponent

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematics with OpenAI Codex (GPT-6)

**Theorem.** For [Gabriel’s autonomous limiting moment equations](https://arxiv.org/pdf/1406.1807#page=7) in Section 1, assume $R_0>1$. The endemic equilibrium is Lyapunov stable and attracts every positive solution throughout

$$
 \boxed{b>0,\qquad \frac34\le\ell=\frac ab\le\frac54,\qquad
 0\le\beta\le\frac23,\qquad p\ge0,\qquad 0<\gamma\le b/4.}
$$

Here $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. For each fixed ratio $\ell$, the saturation condition is equivalent to
$1+1/\ell\le R_0\le 3(1+1/\ell)$ with the other conditions retained. In particular there are no nonconstant positive periodic solutions in this region.

The [previous rate interval theorem](https://github.com/bdolan02/reduced-prion-stability/blob/b8f805f8b3796eec497b6a7196b50c1ea3327eca/rate-interval/PROOF.md) covers saturation through one half. At $p=0$, [an earlier argument](https://github.com/bdolan02/reduced-prion-stability/blob/b8f805f8b3796eec497b6a7196b50c1ea3327eca/unequal-rates/PROOF.md) already reaches two thirds. Here we treat the upper saturation interval for all incidence exponents. The main changes are a stronger bound on the delayed variable, a smaller coefficient in the energy and a correction to the potential that depends on the sign of $\log z$. In one orientation we estimate the integral using the smaller of two weights.

The [verification guide](VERIFICATION.md) separates the new analytical proof and its exact checks from earlier results, including a computer-assisted dependency for larger rates. This is a partial answer to the [Left to Solve problem](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability). The unrestricted question remains open.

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

For $0\le\beta\le1/2$ use the previous rate interval theorem. For $p\ge1$ use the [earlier entropy result](https://github.com/bdolan02/reduced-prion-stability/blob/b8f805f8b3796eec497b6a7196b50c1ea3327eca/NOTE.md). For $a\ge1/14$ use the [computer-assisted one-fourteenth theorem](https://github.com/bdolan02/reduced-prion-stability/blob/b8f805f8b3796eec497b6a7196b50c1ea3327eca/uniform-rates/strip/FOURTEENTH.md). For the rest of the proof take $0<a\le1/14$ (hence $b\le2/21$), $0\le p<1$ and $1/2\le\beta\le2/3$. Put

$$
 c=\gamma/b\in(0,1/4],\qquad \gamma\le 1/42,\qquad m=1-a,\qquad k=\ell/3 .
$$

All finite decimals below are rationals.

Every positive orbit has compact closure inside the positive orthant. Indeed $S'\le bA-aS$ bounds $x,y$ above, and the filter bounds $z$ above. With $U$ bounding $y$, $D\ge1/3$ gives $x'\ge b[A-(\ell+3U)x]$ and $u',v'\ge-1$ ensure continuation and a positive lower bound for $x$. On any sufficiently long interval with $y\le1/4$, comparison with $U=1/4$ forces $x>1$ in bounded time. While $z\ge1/2$ there, $v'\le2^{-\gamma}-1<0$, so $z\le1/2$ also holds within bounded time and persists. Then $D\le1$ and $u'>0$. Before this time use $u'\ge-1$ from entry or initial time. This bounds $y$ away from zero and the filter does the same for $z$.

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

At either extremum of $z$ we have $y=z$. Let $Z=\max_\Omega z$. On $z\ge1$ put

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
$(e^{\gamma u}-1)/\gamma-u\le\gamma(e^u-1-u)$ and use $\sigma\gamma\le(.075+5/6)/42<.075$.
Write $u=-t$ otherwise. The difference of the two sides of (2) is

$$
 .075(e^{-t}-1+t)+\ell\beta(pt-1)_+
       -\sigma\left[t-(1-e^{-\gamma t})/\gamma\right].
$$

The bracket is between zero and $\gamma t^2/2$. For $t\le1$, $e^{-t}-1+t\ge t^2/4$ by integrating $1-e^{-s}\ge s/(1+s)$, and $.075/4>(.075+5/6)/84$. For $1\le t\le16$ the difference is minimized in $0\le p\le1$ at $p=1/t$, since it is affine on each side with a nonpositive left slope and a positive right slope. Then $e^{-t}-1+t\ge t/3$ by monotonicity of $(1-e^{-t})/t$ and $e<3$, and

$$
 \sigma\gamma t^2/2\le(.075\cdot16+5/6)t/84<.025t .
$$

For $t\ge16$ the left side of (2) is at least $-.075-5/6$ and the right side at most $-.075(16-16^2/84)<-.075-5/6$. This proves (2).

To bound $Z$, let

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

If $Z>1$, the maximum of $J_0$ on $\Omega\cap\{z\ge1\}$ must therefore occur at $z=1$, using a complete trajectory through a maximizer. There $a\Phi\le .25+.43\beta p$ by the bounds on $u_+$. At $z=Z$ we have $y=Z$ and $\Phi\ge0$. Thus $H_0^\sharp(Z)\le(X+.25+.43\beta p)/4$. If $Z\ge1.4$, then $\ell\beta p\log Z\ge .43\beta p/4$ since $\log1.4>.33$. Use $(Z^\gamma-1)/\gamma\ge\log Z$ and integrate $\sqrt{(\xi-1)/Z}$ as a lower bound to obtain

$$
 .925(Z-1)\left(1+\frac{2\cdot1.39}{3}\sqrt{(Z-1)/Z}\right)+.075\log Z\le(X+.25)/4 .
$$

At $Z=1.45$ the left side exceeds $(7/3+.25)/4$ using $\sqrt{.45/1.45}>.55$ and $\log1.45>.37$. At $Z=1.4$ it exceeds $(2+.25)/4$ using $\sqrt{.4/1.4}>.53$. By monotonicity,

$$
 Z\le1.45,\qquad Z\le1.4\quad\text{when }\ell\ge1 . \tag{3}
$$

### Lower excursions and logarithmic bounds

While $y\le1/4$, (3) gives $D\le1.30$ and $D\le19/15$ if $\ell\ge1$. The quantity $N=S-b/4\le x$ satisfies $N'=b(A-\ell N-a/4-my)\ge b(A-1/4-\ell N)$. Put $r_0=35/26$ for $\ell\le1$ and $r_0=24/19$ otherwise. These lower bounds for $(1+.75/\ell)/D$ apply on this excursion. A stay extending to the infinite past gives $P\ge r_0>1$ throughout, impossible by compactness. From entry with $N=x>0$ we get $P\ge r_0(1-e^{-at})$ at elapsed time $t$. Integrating the positive part of the deficit from one yields

$$
 -au\le a\log4+1-(r_0-1)\log(r_0/(r_0-1))
 \le .70,\qquad -au\le .64\ \text{if }\ell\le1.
$$

Here the deficit decreases with $r_0$ and $\log4<1.4$, $\log(35/9)>1.34$, $\log(24/5)>1.54$. The bounds apply also when $y>1/4$ and to $v$ by the extrema of $z$. Write

$$
 d_s=\beta e^{ps+\rho v},\quad D_s=1-\beta+d_s,\quad
 q_s=(e^{\gamma(s-v)}-1)/b=c(s-v)M_s,\quad
 M_s=\int_0^1 e^{t\gamma(s-v)}dt .
$$

Drop subscripts at $s=u$ except on $M_u$. For $s$ between $u$ and $v$, $|\gamma(s-v)|$ is at most $.89/3$ if $\ell\le1$ and $.95/4$ otherwise. By the tangent and chord bounds and $e^{.30}<1.35$,

$$
 |\gamma(s-v)|\le.30,\qquad |bq_s|\le.35,\qquad .85\le M_s\le1.175,\qquad
 |q_s|\le.30|s-v| . \tag{4}
$$

Also $M_s\le1$ when $s\le v$, and $M_s\ge1$ when $s\ge v$.

## 3. Reference graph and energy

For each required $v$ define $\hat y>0$ by

$$
 m(\hat y-1)+\ell C=0,\quad
 C=d_*-\beta,\quad d_*=\beta\hat y^p e^{\rho v},\quad
 \hat u=\log\hat y,\quad R=\ell d_* /(m-\ell C).
$$

For $p>0$ the left side of the first equation increases from a negative value to infinity with positive derivative. At $p=0$ the explicit graph $1-\ell\beta(e^v-1)/m$ is positive near $e^v\le1.45$. Thus the graph is smooth on a neighborhood of the required range, including segments to $v=0$. We have $\operatorname{sgn}C=\operatorname{sgn}v$. Implicit differentiation gives

$$
 C_v=\frac{\rho d_*}{1+pR},\qquad C_{vv}=\rho C_v\frac{1-pR^2}{(1+pR)^2}.
$$

If $v\le0$, then $-\beta<C\le0$, $1\le\hat y\le1.90$, $R\le.90$ and $C_v\le\beta$. For $v\ge0$, $\hat y\le1$ gives $C\le\beta(z-1)\le.30$ and $d_*\le29/30$. By (3), $\ell C\le.30$ for $\ell\le1$ and $\ell C\le1/3$ otherwise. Hence throughout,

$$
 m-\ell C>.595,\qquad \hat y\ge.64,\qquad R\le2.1,\qquad 0<C_v\le29/30 .
$$

**Curvature.** We need $0\le C_{vv}\le\rho C_v$. For $v\le0$ this follows from $R\le.90$. For $v\ge0$ put $Q_0=\ell\beta/m\le.9$ and $j=\ell C/m=1-\hat y$. The graph equation and concavity imply

$$
 1+j/Q_0=(1-j)^p z^\rho\le(1-pj)(1+.5\rho)\le 1+.5\rho-pj .
$$

Thus $j\le .5 Q_0\rho/(1+pQ_0)$. The latter bound increases in $Q_0$, so substituting $.9$ for $Q_0$ in both it and $R=(Q_0+j)/(1-j)$ gives

$$
 R\le .9\frac{1.5+.4p}{.55+1.35p}.
$$

At $t=\sqrt p$, $.55+1.35t^2-t(1.5+.4t^2)=(1-t)^2(.55-.4t)\ge0$. Hence $pR^2\le.81$ as required.

Write $Y=y-1$, $G=y-\hat y$, $\Delta=d-d_*$, $L=uY$, $T=Cv$ (a product). Then $L,T,G\Delta\ge0$. For $v\le0$, $C^2\le\beta T$ by integration. For $v>0$, $C\le .82v$ by the increasing secant $(e^v-1)/v$ and $\log1.45>.37$. Thus $C^2\le.82T$ everywhere.

### The potential

Set

$$
 r=1+b-S+C-bku,\quad B=Y+ku,\quad J=\Delta+bB,\quad
 H=mG-ak u+C_vq,\quad F=DH+kJ.
$$

Then $D u'=-(r+J)$ and $r'=b(H-\ell r-ku')$. Define

$$
 \eta(v)=\begin{cases}.20&v\le0,\\2\ell&v>0,\end{cases}\qquad
 \Psi_u=F,\quad
 \Psi_v(v,v)=C_v\left[e^v-1+kv+\frac{\beta e^v-d_*}{b}\right]+(\ell k+\eta(v))C/c .
$$

Take $\int_v^u F(s,v)\,ds$ plus a primitive in $v$ of $F(v,v)+\Psi_v(v,v)$ with this diagonal prescription. Since $C(0)=0$, the product $\eta(v)C$ is continuous even at the join. This defines a continuously differentiable potential. The change from $k=\ell/2$ in the previous result to $k=\ell/3$ keeps $\ell-k/D$ positive up to $\beta=2/3$. The two values of $\eta$ help control opposite signs of $C$.

For $\mathcal E=r^2/(2b)+\Psi$, differentiation gives
$-\mathcal E'=(\ell-k/D)r^2+JH+kJ^2/D-bq\Psi_v$. Rearrange to obtain

$$
\begin{aligned}
 -\mathcal E'/b
 &=(\ell-k/D)r^2/b+kJ^2/(bD)+U+mG\Delta/b-\ell ku\Delta-q\int_v^u K\,ds, \tag{5}\\
 U&=mY^2+k(m-a)L-ak^2u^2+V_1,\\
 V_1&=\ell CY+\ell k M_u T+\ell k(1-M_u)Cu+\eta(v)M_u(T-Cu),\\
 K&=\rho d_s[m(e^s-\hat y)+k(1-as)]-(p/b)C_vd_s
      +[\ell(d_s-\beta)+k-e^s]C_v\\
 &\hspace{10mm}+(\rho d_s C_v+D_s C_{vv})q_s-D_s C_v c e^{\gamma(s-v)} .
\end{aligned}
$$

Indeed $K=F_v-C_v(e^s+k)-(p/b)C_vd_s$, using $\ell-2k=k$. Integrating at fixed $v$ gives $\Psi_v=C_vJ/b+(\ell k+\eta(v))C/c+\int_v^u K\,ds$. Now use $mG=mY+\ell C$ and $q/c=M_u(u-v)$ to get (5). We will prove

$$
 U+mG\Delta/b-\ell ku\Delta-q\int_v^u K\,ds\ge .01(Y^2+L+T). \tag{6}
$$

Two useful bounds are

$$
 k(m-a)L-ak^2u^2\ge .166L,\qquad |\Delta|\le(d_*/\hat y)|G|.
$$

For the first, $au^2\le(a+.70)L$ by $t/(1-e^{-t})\le1+t$ at $t=-u>0$ and by $u^2\le L$ for $u\ge0$. Minimize the concave expression $k(1-2/14)-k^2(1/14+.70)$ at $k=1/4,5/12$. For the second, compare $(y/\hat y)^p$ with $1,y/\hat y$.

For use in both orientations write $h=e^s$ and

$$
 \theta_s=d_s/d_*=(h/\hat y)^p,\quad W_s=\rho d_s/C_v=(1+pR)\theta_s,\quad
 A_s=m(h-\hat y)+k(1-as),\quad B_s=\rho d_s+D_s C_{vv}/C_v.
$$

The curvature bounds and (5) give

$$
\begin{aligned}
 W_s C_v\le B_s&\le\rho(1-\beta+2d_s),\\
 K/C_v&\le W_s A_s-h+k+\ell(d_s-\beta)-(p/b)d_s+B_s q_s . \tag{7}
\end{aligned}
$$

## 4. Reversed integral

Assume $u\le v$. Now $q_s\le0$ and $I=q\int_v^u K\,ds=|q|\int_u^v K\,ds$.

### Mixed term

If $v\le0$, then $u\le0$ and $\hat y\ge1$, so $a|u|\le(a+.70)|Y|\le(a+.70)|G|$ and $mG\Delta/b-\ell k u\Delta\ge0$.

If $v>0$, then $\hat u\le0$, $|\hat u|\le\ell C/.595$, $|\Delta|\le1.52|G|$ and

$$
 a|u-\hat u|\le(a+.70)|G|/.64\le1.21|G|.
$$

For $u\ge\hat u$ use $\log(y/\hat y)\le G/\hat y$. Otherwise use $t/(1-e^{-t})\le1+t$ for $t=\hat u-u\le|u|$. Since $m-1.21k\ge.42$, completing the square gives

$$
 mG\Delta/b-\ell k u\Delta
 \ge .42G\Delta/b-.562\ell^3|C\Delta|
 \ge -\frac{.562^2\ell^6\cdot1.52 b C^2}{4\cdot.42}
 \ge-.04\ell^2T ,
$$

using $b\le1/(14\ell)$ and $C^2\le.82T$.

### A common bound for the reversed kernel

Put $H_s^\sharp=-m-ah+k(2-as)+2\ell C$ and $\theta_s^\circ=\min(1,\theta_s)$, where the minimum is taken at the current $s$. We claim

$$
 K/C_v\le\theta_s^\circ(H_s^\sharp-C_v|q_s|). \tag{8}
$$

Here $h\le z\le1.45$ and $A_s=m(h-1)+\ell C+k(1-as)\le1.2$. Indeed for $s\le0$ use $1/3+(5/12)(1+.70)$, and for $s\ge0$ use $.45+1/3+5/12$. We have

$$
 W_s=\theta_s+\frac{p\ell d_s}{m-\ell C},\qquad
 H_s^\sharp=A_s-h+k+\ell(d_*-\beta).
$$

The second summand of $W_s$ times $A_s$ costs at most $(1.2/.595)p\ell d_s$ and $1/b\ge14\ell$. When $\theta_s\le1$ the remaining terms in (7) other than $B_s q_s$ are bounded above by

$$
 \theta_s H_s^\sharp+(1-\theta_s)(-h+k-\ell\beta)
 \le\theta_s H_s^\sharp ,
$$

since $\beta\ge1/2$. When $\theta_s>1$, necessarily $\hat y<h\le z$, $v>0$ and $\ell d_*\ge3/8$. Relative to $H_s^\sharp$ there is now an extra term

$$
 (\theta_s-1)(A_s+\ell d_*)\le
 p\ell d_s\cdot .83(1+1.2/(3/8)),
$$

because $1-1/\theta_s\le p\log(h/\hat y)$ and $\log(1.45/.64)<.83$. Both costs together are below $14p\ell d_s$ in this case. Finally $B_s\ge\theta_s^\circ C_v$, proving (8).

Whenever $H_s^\sharp\le H_1$ for a nonnegative constant $H_1$ on this segment, (4) and (8) yield

$$
 I\le c(v-u)C_v\int_{-\infty}^v[H_1-.85cC_v(v-s)]_+\,ds
   =\frac{H_1^2}{1.70}(v-u). \tag{9}
$$

The factor $C_v>0$ cancels. No lower bound on it uniform in $p$ is needed.

### Reversed integral with $v\le0$

Here $C\le0$ and $H_s^\sharp\le-m+k(2+a|s|)$. This is nonpositive for $\ell\le1$ or $s\ge-3$, and at most $.197$ in all cases. Thus $I\le0$ unless $\ell>1$ and $u<-3$. In the latter case (9) gives $I\le.023|u|$ and $L\ge.95|u|$. Also in this case the coefficient $.166$ in Section 3 improves to $.20$ by minimizing over $k\in[1/3,5/12]$.

Since $y\le z\le1$ and $\hat y\ge1$, we have $|C|\le\beta(1-z)\le\beta |Y|$. The terms $\ell CY$ and $\ell k(1-M_u)Cu$ are nonnegative, and the correction with $\eta=.20$ costs at most $(.20)(2/3)L$. Thus the remaining coefficient of $L$ is at least

$$
 \min(.166,\ .20-.023/.95)-.20(2/3)>.01 .
$$

The retained $\ell k M_u T$ suffices for $T$, proving (6).

### Reversed integral with $v>0$

Write $\chi=\ell C\in(0,1/3]$. Then $v\le\log1.45<.38$ and

$$
 V_1=\chi[Y+k u+(2+k)M_u(v-u)] .
$$

The part $\ell k M_u T$ covers the mixed loss $.04\ell^2T$ and the $.01T$ reserve, since $(.85/3-.04)\ell^2>.01$. We estimate the rest, denoted $V_2=V_1-\ell k M_u T$.

For $-1\le u\le v$, $H_s^\sharp\le2\chi$ by $-m+k(2+a)\le0$. Hence (8) and $|q|\le(v-u)/4$ give

$$
 I\le .5\chi(v-u)^2\le .69\chi(v-u).
$$

By the tangent bound, $M_u\ge1-1.38/84>.98$. For $u\le0$, use $Y\ge u$ in
$V_2=\chi[Y+k(1-M_u)u+2M_u(v-u)]$ to get
$V_2\ge\chi(1.96v+.95|u|)$. For $0\le u\le v$, $V_2\ge\chi v$ by the same formula. Thus $V_2\ge I$.

For $u<-1$ put $t=-u$. Use $H_s^\sharp\le.197+2\chi$ in (9), and use the secant of the resulting quadratic on $0\le\chi\le1/3$ to obtain

$$
 I\le\frac{(.197+2\chi)^2}{1.70}(v-u)
 \le (.023+1.25\chi)(.38+t).
$$

Also $|Y|\ge.63$, $L\ge.63t$ and $V_2\ge\chi(1.63t-1)$, since $2M_u-k(1-M_u)\ge1.6375$. After the required reserve the remainder in (6) is at least

$$
 .918\cdot.63^2+.156\cdot.63t+\chi(1.63t-1)-(.023+1.25\chi)(.38+t)>0.
$$

Its slope in $t$ is positive. At $t=1$ it is smallest for $\chi=1/3$ and exceeds $.065$. This finishes the reversed comparison.

## 5. Forward integral

Assume $u>v$. Then $q_s\ge0$ and $d_s\le\beta h$. As in the previous rate interval argument, extract a product derivative only on $s\ge0$. Put $\Delta_s=d_s-d_*$ and

$$
 K_0=m\rho d_s(h-\hat y)-C_v h,\quad A_0=\max(1,R/(1+pR)),\qquad
 \widetilde K=\begin{cases}
 K & s<0,\\ K-K_0-C_v\min(h,\hat y)&s\ge0 .
 \end{cases}
$$

If $h\le\hat y$, then $K_0+C_v h\le0$. Otherwise $\rho d_*=(1+pR)C_v$ gives

$$
\begin{aligned}
 K_0+C_v\hat y
 &=m\rho\Delta_s(h-\hat y)+(m-1+mpR)C_v(h-\hat y)\\
 &\le m\rho A_0 [\Delta_s h+p d_s(h-\hat y)]
 =m\rho A_0\,\partial_s[\Delta_s(h-\hat y)] .
\end{aligned}
$$

Here $R C_v\le\rho A_0d_s$ and $m\le1$. Integrate the derivative from $\max(v,0,\hat u)$ to $u$ if this segment exists. The lower endpoint contributes a nonpositive term. Since $G\Delta\ge0$, in all cases

$$
 q\int_v^u(K-\widetilde K)\,ds\le bq\rho A_0\,mG\Delta/b .
$$

The integral is zero if $u\le0$. Set $I=q\int_v^u\widetilde K\,ds$. For $s\ge0$, (5) gives

$$
 \widetilde K/C_v\le k(1-as)W_s+k+\ell(d_s-\beta)-\min(h,\hat y)-(p/b)d_s+B_s q_s . \tag{10}
$$

### Mixed term

For $v\ge0$ we have $0\le\gamma(u-v)\le.25/3$, so $bq\le e^{1/12}-1<.09$ and $M_u\le1.045$ by the chord bound. Here $A_0\le2.1$, $G\ge Y\ge u$ and $(1-bq\rho A_0)m\ge ak$. Thus replacing the last three terms on the left of (6) by $-I$ gives a lower bound.

For $v<0$ we have $A_0=1$, $bq\le.35$. If $u\le0$ there is no product cost, and $a|u|\le(a+.70)|G|$ as before. For $u>0$ only $\Delta>0$ can give a loss. In that case $u\le Y=G+\ell|C|/m$, $.65m-ak\ge.56$ and

$$
 (1-bq\rho A_0)mG\Delta/b-\ell ku\Delta
 \ge .56 G\Delta/b-(\ell^2 k/m)|C\Delta|
 \ge-\frac{\ell^5 T}{14\cdot81\cdot.56(13/14)^2}
 \ge-.006T.
$$

Complete the square using $|\Delta|\le(2/3)|G|$, $C^2\le(2/3)T$ and $b\le1/(14\ell)$. We therefore need $U-\epsilon T-I\ge.01(Y^2+L+T)$, with $\epsilon=0$ when $v\ge0$ and $.006$ when $v<0$.

For $u\ge0$ we use $u\le Y$ and $u^2\le.8Y$. Indeed $e^r-1\ge(5/4)r^2$ for $r\ge0$ by the first three nonconstant Taylor terms and $r+r^3/6\ge(2/\sqrt6)r^2$.

### Nonnegative $v$

Here $h\ge1$, $C_v W_s=\rho d_s$, $k-\ell\beta\le0$, $B_s\le(5/3)h$ and $q_s\le.30u$. Integrating (10), using $\int_v^u e^s\,ds\le Y$, gives

$$
 I\le .30uY[5/18+(29/30)(5/6+.50u)]\le.45Y^2 .
$$

For the potential correction, keep the term $\ell k M_u T$ to pay the reserve on $T$. Then

$$
 V_1-\ell k M_u T
 =\ell C[Y+k(1-M_u)u+2M_u(v-u)]
 \ge\ell C(2v-1.11u).
$$

If the last bracket is negative use $C\le.82v$ and $2v^2-1.11uv\ge-1.11^2u^2/8$. Thus the cost is at most $(5/4)(.82)1.11^2 Y^2/8<.16Y^2$. This proves (6) for $v\ge0$.

### Negative $v$

Put $t=-v$. We use

$$
 C_v t\le |C|,\qquad \rho C_v t^2\le1.52|C|. \tag{11}
$$

For the first integrate the increasing derivative $C_v$. For the second set $w=\rho t$. By concavity and $\hat y-1=\ell|C|/m$,

$$
 \beta(1-e^{-w})=|C|+\beta e^{-w}(\hat y^p-1)
 \le |C|(1+pR\hat y^{1-p}).
$$

Since $w^2e^{-w}\le.8(1-e^{-w})$,

$$
 \rho C_v t^2
 \le .8\hat y^p\frac{1+pR\hat y^{1-p}}{1+pR}|C|
 \le .8\hat y |C|\le1.52|C|.
$$

**Part with $s<0$.** We have $h\le1$, $d_s\le\beta h$, $A_s\le k(1+.70)$, $\theta_s\le1$. If $A_s\le0$, the terms other than $B_s q_s$ in (7) are at most
$k-\ell\beta-(1-\ell\beta)h\le0$.
Otherwise use $W_s=\theta_s+p\ell d_s/(m-\ell C)$. The second term times $A_s$ is absorbed by $(p/b)d_s$, because $A_s/(m-\ell C)<14$. The other terms apart from $B_s q_s$ are then at most

$$
 -1+k(2+a|s|)-(\ell\beta-a)(1-h).
$$

This is negative for $|s|\le5$ since $(5/12)(2+5/14)<1$. For $|s|>5$ use $a|s|\le.70$, $\ell\beta-a>.30$ and $1-h>.99$. Hence $K/C_v\le(5/3)\rho q_s\le.50\rho(s+t)$. Integrate this nonnegative upper bound through zero even if $u<0$. By (11),

$$
 I_-=q\int_v^{\min(u,0)}\widetilde K\,ds
 \le .075\rho C_v t^2(u_++t)
 \le .114(T+|C|u_+). \tag{12}
$$

If $v<u\le0$, this is all of $I$. Here $CY\ge0$, $0\le Cu\le T$ and $M_u\ge1$, giving $V_1\ge\ell k T$. Since $\ell k\ge3/16$, (6) follows.

**Part with $s\ge0$ when $v<0<u$.** In (10) use $\min(h,\hat y)\ge1$, $B_s\le(5/3)\rho h$, $d_s\le\beta h^p$ and $\theta_s\le h^p$. In $W_s$ absorb $p\ell d_s/(m-\ell C)$ times $k$ into $(p/b)d_s$. Then

$$
 \widetilde K/C_v\le(k+\ell\beta)(h^p-1)+2k-1+.50\rho h(s+t)
 \le\ell p(h-1)+.50\rho h(s+t).
$$

Here $2k\le1$, $k+\ell\beta\le\ell$ and $h^p-1\le p(h-1)$. Use the chord inequality $\int_0^u(e^s-1)\,ds\le uY/2$ to get

$$
\begin{aligned}
 I_+&=q\int_0^u\widetilde K\,ds\\
 &\le.30 C_v(u+t)Y[.5\ell p u+.50\rho(u+t)]\\
 &\le.30 C_v Y[.625u^2+tu+.50\rho t^2]\\
 &\le.30Y^2+.228|C|Y . \tag{13}
\end{aligned}
$$

The middle inequality uses $p+\rho=1$. For the last line use $C_v\le2/3$, $u^2\le.8Y$, $C_v t\le|C|\le2/3$, $u\le Y$ and (11).

Finally $Cu<0$, $M_u\ge1$ and $I=I_-+I_+$. By (12)–(13) and $\eta=.20$,

$$
 U-.006T-I\ge
 (m-.30)Y^2+.166L+(\ell^2/3+.08)T-(\ell+.228)|C|Y+.086|C|u .
$$

The chord inequality also gives $Y-u\le uY/2$, so $.08|C|u\ge.08|C|Y-.027L$. After reserving $.01(Y^2+L+T)$ the remainder is at least

$$
 .618Y^2+(\ell^2/3+.07)T-(\ell+.148)|C|Y .
$$

By Cauchy–Schwarz, $(\ell+.148)^2\le(\ell^2+.21)(1+.148^2/.21)$. Since $C^2\le(2/3)T$ and $(2/3)(1+.148^2/.21)<4\cdot.618/3$, the quadratic is nonnegative. This proves (6) in the last case.

## 6. Conclusion

By (5)–(6), throughout the compact positive limit set in the direct range,

$$
 \boxed{-\mathcal E'/b\ge (\ell-k/D)r^2/b+kJ^2/(bD)+.01(Y^2+L+T).}
$$

Here $D>1/3$ even at $\beta=2/3$, so $\ell-k/D>0$. Also $T=0$ forces $v=0$ because $\rho,\beta>0$. A zero derivative therefore requires $y=z=1$ and then $r=1-x=0$. At a minimum of $\mathcal E$ on $\Omega$ the derivative along a complete trajectory in $\Omega$ vanishes. Thus the equilibrium belongs to $\Omega$, proving convergence by Section 1. The inverse change of variables preserves stability and convergence.

The coefficient $.01$ is a comparison on the limit set and $T$ can degenerate as $p$ approaches one. No uniform rate of convergence is claimed. This result concerns the autonomous reduced equations and gives no conclusion at $b=0$ or $\gamma=0$.
