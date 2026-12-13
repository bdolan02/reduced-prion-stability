# Global stability for a rate interval and every incidence exponent

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematics with OpenAI Codex (GPT-6)

**Theorem.** For [Gabriel’s autonomous limiting moment equations](https://arxiv.org/pdf/1406.1807#page=7) in Section 1, assume $R_0>1$. The endemic equilibrium is Lyapunov stable and attracts every positive solution throughout

$$
 \boxed{b>0,\qquad \frac34\le\ell=\frac ab\le\frac54,\qquad
 0\le\beta\le\frac12,\qquad p\ge0,\qquad 0<\gamma\le b/4.}
$$

Here $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. For each fixed ratio $\ell$, the saturation condition is equivalent to
$1+1/\ell\le R_0\le 2(1+1/\ell)$ with the other conditions retained. In particular there are no nonconstant positive periodic solutions in this region.

This extends the [equal-rate result](https://github.com/bdolan02/reduced-prion-stability/blob/4efb91e75aabadaf840162c44002ff32c6c94a29/variable-saturation/PROOF.md). We combine a sharper bound on the delayed variable, inspired by the [zero-exponent argument](https://github.com/bdolan02/reduced-prion-stability/blob/4efb91e75aabadaf840162c44002ff32c6c94a29/unequal-rates/PROOF.md), with separate integral estimates above and below the diagonal. In particular, we use the product derivative only on the nonnegative part of the forward integral. The [verification guide](VERIFICATION.md) identifies the computer-assisted dependency at larger rates. This is a partial answer to the [Left to Solve question](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability). The unrestricted problem remains open.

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

For $p\ge1$ use the [earlier entropy result](https://github.com/bdolan02/reduced-prion-stability/blob/4efb91e75aabadaf840162c44002ff32c6c94a29/NOTE.md). For $a\ge1/14$ use the [computer-assisted one-fourteenth theorem](https://github.com/bdolan02/reduced-prion-stability/blob/4efb91e75aabadaf840162c44002ff32c6c94a29/uniform-rates/strip/FOURTEENTH.md). For the rest of the proof take $0<a\le1/14$ (hence $b\le2/21$), $0\le p<1$ with $0\le\beta\le1/2$. Put

$$
 c=\gamma/b\in(0,1/4],\qquad \gamma\le 1/42,\qquad m=1-a,\qquad k=\ell/2 .
$$

All finite decimals below are rationals.

Every positive orbit has compact closure inside the positive orthant. Indeed $S'\le bA-aS$ bounds $x,y$ above, and the filter bounds $z$ above. With $U$ bounding $y$, $D\ge1/2$ gives $x'\ge b[A-(\ell+2U)x]$ and $u',v'\ge-1$ ensure continuation and a positive lower bound for $x$. On any sufficiently long interval with $y\le1/4$, comparison with $U=1/4$ forces $x>1$ in bounded time. While $z\ge1/2$ there, $v'\le2^{-\gamma}-1<0$, so $z\le1/2$ also holds within bounded time and persists. Then $D\le1$ and $u'>0$. Before this time use $u'\ge-1$ from entry or initial time. This bounds $y$ away from zero and the filter does the same for $z$.

The characteristic polynomial at $(1,1,1)$ is

$$
 t^3+(a+b+\gamma+p\beta)t^2+[(a+b)\gamma+ap\beta+b+\beta\gamma]t+\gamma(b+a\beta).
$$

The coefficients are positive and $(a+b+\gamma)(b+\beta\gamma)>\gamma(b+a\beta)$. The cubic Hurwitz criterion gives local asymptotic stability. The compact omega-limit set $\Omega$ of an arbitrary positive orbit has a complete trajectory in it through each point, by taking limits of time translates and using uniqueness. If $\Omega$ contains the equilibrium, the original orbit enters its attracting neighborhood and converges.

For $\beta=0$ use $\eta(t)=t-1-\log t$. The derivative of $\eta(x)/b+\eta(y)$ is $-A(x-1)^2/x$. The energy is nonnegative and tends to a limit, hence is constant on $\Omega$. Along a complete trajectory there $x=1$, then $y=1$ by (1), then $z=1$ by the bounded complete filter. This settles zero saturation. Henceforth $\beta>0$.

## 2. Bounds on the limit set

All extrema below are on $\Omega$. We have $S\le X$ by (1) at a maximum. In particular $y\le A/a$ and, writing $t_+=\max(t,0)$,

$$
 a u_+\le .25,\qquad a u_+^2\le .86 .
$$

Indeed $a\log^j((9/4)/a)$ is increasing for $j=1,2$ on this interval, and $2<\log(31.5)<3.46$.

At either extremum of $z$ we have $y=z$. At a maximum $Z$ average into the past along a complete trajectory with density $\gamma e^{-\gamma t}$ for $t\ge0$. The filter gives $Z^\gamma=\langle y^\gamma\rangle$, so $\langle y\rangle\ge Z$ and $\langle u\rangle\le\log Z=u$ by Jensen's inequality. Thus $\langle P\rangle=1+\gamma(u-\langle u\rangle)\ge1$ by integration by parts, and $\langle x\rangle\ge1-\beta$. Integrating $S'$ in the same way and using $S\ge bZ$ there gives

$$
 A=cS+(\ell-c)\langle x\rangle+(1-\gamma)\langle y\rangle
 \ge Z+(\ell-c)(1-\beta).
$$

It follows that $Z\le1+c+(\ell-c)\beta\le1.25+\beta$. We need a second bound at larger $\beta$.

### A stronger bound at a maximum of the delayed variable

On $z\ge1$ put $g(u)=1+\beta\max(pu,-1)\le D$, $\Phi(u)=\int_0^u g(t)\,dt$ and $\sigma=.15+\ell\beta p\le.775$. Then

$$
 (S+a\Phi)'/b=1-y-\ell\beta\max(pu,-1)+\ell(g-D)P .
$$

We claim that for every real $u$,

$$
 .15(y-1)+\ell\beta\max(pu,-1)\ \ge\ \sigma(y^\gamma-1)/\gamma . \tag{2}
$$

For $u\ge0$, termwise comparison of power series gives $(e^{\gamma u}-1)/\gamma-u\le\gamma(e^u-1-u)$ and $\sigma\gamma\le.775/42<.15$. For $u=-t$ with $0\le t\le6$ use $\max(pu,-1)\ge pu$ and

$$
 e^{-t}-1+t\ge t^2/[2(1+t)]\ge t^2/14,\qquad
 (e^{-\gamma t}-1)/\gamma+t\le\gamma t^2/2.
$$

Integrate $s/(1+t)\le1-e^{-s}\le s$ for the first lower bound and use the linear upper bound with argument $\gamma s$ for the second. Now $.15/14>.775/84$. For $t\ge6$ the left side of (2) is at least $-.775$, while the right side is at most $-.15(6-18/42)<-.775$.

Let $L_0(z)=1+\sqrt{1-1/z}$ and set

$$
 H_0^\sharp(z)=.85\int_1^z L_0(\xi)\,d\xi+\sigma(z^\gamma-1)/\gamma,\qquad
 J_0=H_0^\sharp(z)+c(S+a\Phi).
$$

Concavity of $t^{2\gamma}$ gives $z'\le2\gamma(\sqrt{yz}-z)$. Since $2L_0(z)(\sqrt{yz}-z)+1-y=-(\sqrt y-L_0(z)\sqrt z)^2$, (2) gives

$$
 J_0'/\gamma\le-.85(\sqrt y-L_0(z)\sqrt z)^2-\sigma(z^\gamma-1)/\gamma<0
 \quad(z>1).
$$

If $Z>1$, the maximum of $J_0$ on $\Omega\cap\{z\ge1\}$ must therefore be at $z=1$, using a complete trajectory through a maximizer. There $a\Phi\le .25+.43\beta p$ by the upper bounds on $u$. At $z=Z$ we have $y=Z$ and $\Phi\ge0$. Hence $H_0^\sharp(Z)\le(X+.25+.43\beta p)/4$. For $Z\ge1.45$ the term $\ell\beta p\log Z$ absorbs $.43\beta p/4$, since $\log1.45>.37$. Use $(Z^\gamma-1)/\gamma\ge\log Z$ and integrate $\sqrt{(\xi-1)/Z}$ as a lower bound to get

$$
 .85(Z-1)\left(1+\frac23\sqrt{(Z-1)/Z}\right)+.15\log Z\le(X+.25)/4 .
$$

At $Z=1.5$ the left side exceeds $(7/3+.25)/4$ using $\sqrt{1/3}>.577$ and $\log1.5>.405$. At $Z=1.45$ it exceeds $(2+.25)/4$ using $\sqrt{.45/1.45}>.55$. By monotonicity,

$$
 Z\le1.5,\qquad Z\le1.45\ \text{if }\ell\ge1 . \tag{3}
$$

### Lower excursions and logarithmic bounds

While $y\le1/4$, (3) gives $D\le1.25$. The quantity $N=S-b/4\le x$ satisfies $N'=b(A-\ell N-a/4-my)\ge b(A-1/4-\ell N)$. Put $r_0=(1+.75/\ell)/1.25$, which is at least $1.28$ and at least $1.4$ for $\ell\le1$. A stay extending to the infinite past gives $P\ge r_0>1$ throughout, impossible by compactness. From entry with $N=x>0$ we get $P\ge r_0(1-e^{-at})$ at elapsed time $t$. Integrating the positive part of the deficit from one yields

$$
 -au\le a\log4+1-(r_0-1)\log(r_0/(r_0-1))
 \le .68,\qquad -au\le .60\ \text{if }\ell\le1.
$$

Here the deficit decreases with $r_0$ and $\log4<1.4$, $\log(32/7)>1.51$, $\log(3.5)>1.25$. The bounds apply also when $y>1/4$ and to $v$ by the extrema of $z$. Write

$$
 d_s=\beta e^{ps+\rho v},\quad D_s=1-\beta+d_s,\quad
 q_s=(e^{\gamma(s-v)}-1)/b=c(s-v)M_s,\quad
 M_s=\int_0^1 e^{t\gamma(s-v)}dt .
$$

Drop subscripts at $s=u$ except on $M_u$. For $s$ between $u$ and $v$, $|\gamma(s-v)|$ is at most $.85/3$ if $\ell\le1$ and $.93/4$ otherwise. By the tangent and chord bounds and $e^{.29}<1.34$,

$$
 |\gamma(s-v)|\le.29,\qquad |bq_s|\le.34,\qquad .85\le M_s\le1.2,\qquad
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

For $p>0$ the left side of the first equation increases from a negative value to infinity with positive derivative. At $p=0$ the explicit graph $1-\ell\beta(e^v-1)/m$ is positive near $e^v\le1.5$. Thus the graph is smooth on a neighborhood of the required range, including segments to $v=0$. We have $\operatorname{sgn}C=\operatorname{sgn}v$. Implicit differentiation gives

$$
 C_v=\frac{\rho d_*}{1+pR},\qquad C_{vv}=\rho C_v\frac{1-pR^2}{(1+pR)^2}.
$$

For $v\ge0$ we have $\hat y\le1$ and $C\le\beta(z^\rho-1)\le\beta\rho(z-1)\le.5\beta$. Hence $d_*\le.75$, $m-\ell C>.616$, $\hat y\ge.66$ and $R\le1.53$. Thus $pR^2<1$ for $p\le.4$. For $.4\le p\le.6$ use $C\le.15$, $d_*\le.65$ to get $R\le1.10$. For $.6\le p<1$ use $C\le.10$, $d_*\le.60$ to get $R\le.94$. For $v\le0$ we have $-\beta<C\le0$, $R\le.674$, $C_v\le\beta$, $1\le\hat y\le1.674$ and $\hat y\le1.54$ if $\ell\le1$. Thus throughout,

$$
 0<C_v\le.75,\qquad 0\le C_{vv}\le\rho C_v .
$$

Write $Y=y-1$, $G=y-\hat y$, $\Delta=d-d_*$, $L=uY$ and $T=Cv$ (a product). Then $L,T,G\Delta\ge0$. For $v\le0$ we have $C^2\le\beta T$ by integration. For $v\ge0$ the increasing secant $(e^v-1)/v$ and $\log1.5>.405$ give $C^2\le.62T$.

Set

$$
 r=1+b-S+C-bku,\quad B=Y+ku,\quad J=\Delta+bB,\quad
 H=mG-ak u+C_vq,\quad F=DH+kJ .
$$

Then $D u'=-(r+J)$ and $r'=b(H-\ell r-ku')$. Define $\Psi$ by

$$
 \Psi_u=F,\qquad
 \Psi_v(v,v)=C_v\left[e^v-1+kv+\frac{\beta e^v-d_*}{b}\right]+\ell k C/c .
$$

Take $\int_v^u F(s,v)\,ds$ plus a primitive in $v$ of $F(v,v)+\Psi_v(v,v)$ with the displayed diagonal prescription. For $\mathcal E=r^2/(2b)+\Psi$ we find
$-\mathcal E'=(\ell-k/D)r^2+JH+kJ^2/D-bq\Psi_v$. Rearranging gives

$$
\begin{aligned}
 -\mathcal E'/b
 &=(\ell-k/D)r^2/b+kJ^2/(bD)+U+mG\Delta/b-\ell ku\Delta-q\int_v^u K\,ds, \tag{5}\\
 U&=mY^2+k(m-a)L-ak^2u^2+\ell CY+\ell k M_u T+\ell k(1-M_u)Cu,\\
 K&=\rho d_s[m(e^s-\hat y)+k(1-as)]-(p/b)C_vd_s
      +[\ell(d_s-\beta)-e^s]C_v\\
 &\hspace{10mm}+(\rho d_s C_v+D_s C_{vv})q_s-D_s C_v c e^{\gamma(s-v)} .
\end{aligned}
$$

Indeed $K=F_v-C_v(e^s+k)-(p/b)C_vd_s$, using $2k=\ell$. Integrate at fixed $v$ to get $\Psi_v=C_vJ/b+\ell k C/c+\int_v^u K\,ds$ since $\partial_s d_s=p d_s$. Now use $mG=mY+\ell C$ and $q/c=M_u(u-v)$ to obtain (5).

We will prove

$$
 U+mG\Delta/b-\ell ku\Delta-q\int_v^u K\,ds\ \ge\ .01(Y^2+L+T). \tag{6}
$$

Use $t/(1-e^{-t})\le1+t$ for $t>0$ and $u^2\le L$ for $u\ge0$ to get $au^2\le(a+.68)L$. Thus

$$
 k(m-a)L-ak^2u^2\ge .215 L,\qquad
 k(m-a)L-ak^2u^2\ge .38\ell L\quad (|u|\le1).
$$

For the first bound minimize $k(1-2/14)-k^2(1/14+.68)$ at the two endpoints. For the second use $u^2\le2L$. Also $|\Delta|\le(d_*/\hat y)|G|$ by comparing $(y/\hat y)^p$ with $1,y/\hat y$.

## 4. Pointwise estimates for the kernel

For $h=e^s$ write

$$
 W_s=\rho d_s/C_v=(1+pR)(h/\hat y)^p,\quad
 A_s=m(h-1)+\ell C+k(1-as),\quad B_s=\rho d_s+D_s C_{vv}/C_v .
$$

Here $0\le B_s\le\rho(1-\beta+2d_s)$. Since $1/b\ge14\ell$, (5) gives

$$
 K/C_v\le W_s A_s-h-\ell\beta+(1-14p)\ell d_s+B_s q_s. \tag{7}
$$

**For $h\le1$ and $A_s>0$** use the exact splitting

$$
 W_s-1=\frac{p\ell d_s}{m-\ell C}+(h/\hat y)^p-1.
$$

The last difference is nonpositive if $v\le0$. If $v>0$, write it as $(d_s/d_*)[1-(\hat y/h)^p]$. The bracket is at most $p\log(h/\hat y)\le-p\log\hat y\le p\ell C/(m-\ell C)$. Since $C\le.5\beta$ gives $C\le d_*/3$, we have $W_s-1\le(4/3)p\ell d_s/(m-\ell C)$. Since $A_s\le\ell(.25+.5(1+.68))=1.09\ell$, we get $(W_s-1)A_s\le4p\ell d_s$. Therefore

$$
 K/C_v\le -m+k(1-as)-ah+\ell(C-\beta)+(1-10p)\ell d_s+B_s q_s . \tag{8}
$$

If $A_s\le0$, use (7) with $W_s A_s$ dropped.

**For $1\le h\le z$** we have $0<A_s\le.5+.3125+.625=1.4375$ and $d_s\ge\beta$. By the same splitting and concavity,

$$
 W_s-1\le p\left[\frac{\ell(d_s+C)}{m-\ell C}+\frac{h-1}{\hat y}\right].
$$

The first term in brackets times $A_s$ is at most $3.51\ell d_s$ by $C\le.5d_s$. Since $1/\hat y=1+\ell C/(m-\ell C)\le1+1.02\beta$, the first upper bound on $Z$ gives

$$
 A_s(h-1)/\hat y\le1.4375(.25+\beta)(1+1.02\beta)\le.36+2.54\beta\le.36+3.4\ell d_s .
$$

Using $A_s-h\le-1+k+\ell C$ we obtain

$$
 K/C_v\le-1+k+\ell(C-\beta+d_s)+p(.36-7\ell d_s)+B_s q_s. \tag{9}
$$

## 5. Reversed integral

Suppose $u\le v$. Then $q_s\le0$, and $I=q\int_v^u K\,ds=|q|\int_u^v K\,ds$.

### Mixed term

If $v\le0$, then $u\le0$ and $\hat y\ge1$, so $a|u|\le(a+.68)|Y|\le(a+.68)|G|$. Hence $mG\Delta/b-\ell k u\Delta\ge0$.

If $v>0$, then $\hat u\le0$, $|\hat u|\le\ell C/.616$, $|\Delta|\le1.14|G|$ and

$$
 a|u-\hat u|\le(a+.68)|G|/.66\le1.14|G|.
$$

Indeed for $u\ge\hat u$ use the logarithm bound $\log(y/\hat y)\le G/\hat y$. Otherwise use $t/(1-e^{-t})\le1+t$ for $t=\hat u-u\le |u|$. This leaves $m-1.14k\ge.216$. Completing the square gives

$$
 mG\Delta/b-\ell k u\Delta
 \ge .216 G\Delta/b-.812\ell^3|C\Delta|
 \ge-\frac{.812^2\ell^6\cdot1.14 b C^2}{4\cdot .216}
 \ge-.08\ell^2 T,
$$

using $b\le1/(14\ell)$ and $C^2\le.62T$.

### Nonpositive $v$ or $p\ge .1$

First suppose $v\le0$ or $p\ge.1$. For $1\le h\le z$ with $p\ge.1$, (9) is at most $-1+k+\ell\beta+p(.36-7\ell\beta)$ since $C+d_s-\beta\le\beta$ and $d_s\ge\beta$. This is negative by checking $p=.1,1$ and $\beta=0,.5$. When $v\le0$ we only need $h\le1$.

For $h\le1$, (7) is nonpositive if $A_s\le0$ since either $d_s\le\beta$ or $1-14p\le0$. For $A_s>0$ the terms $\ell(C-\beta)+(1-10p)\ell d_s$ in (8) are nonpositive in both cases. For $-6\le s\le0$ also $-m+k(1+a|s|)\le0$.

For $s<-6$ we have $W_s\le e^{p(R+s-\hat u)}\le1$ by $R\le1.53$ and $\log.66>-.42$. Return to (7). Use $mW_s h\le h$, $\ell W_s C-\ell\beta+(1-14p)\ell d_s\le0$, $-m+k(1-as)\le.122$ and $B_s\ge W_s C_v$. This gives

$$
 K/C_v\le W_s(.122-C_v|q_s|).
$$

Thus $I\le0$ if $u\ge-6$. Otherwise integrate the positive part of $.122-.85c C_v(v-s)$ over $s\le v$, using $|q|\le c(v-u)$, to obtain

$$
 I\le\frac{.122^2}{2\cdot.85}(v-u)\le.009(v-u).
$$

For $v\le0$, both $CY$ and $(1-M_u)Cu$ are nonnegative, and in the tail $L\ge.63|u|$ and $v-u\le|u|$. This proves (6) for $v\le0$.

### Positive $v$ and small $p$

For $v>0$ write $Z_0=1.5$ if $\ell\le1$, $Z_0=1.45$ otherwise. We have $z\le Z_0$ and $v<.41$. Suppose $p\le.1$. Then

$$
 C_{vv}/C_v\ge .9(1-.1\cdot1.53^2)/(1+.1\cdot1.53)^2>.5,
 \qquad B_s\ge .25+1.4d_s .
$$

By (7) when $A_s\le0$, (8) when $h\le1$ and $A_s>0$, and (9) when $h\ge1$, we have

$$
 K/C_v\le .122+\ell[d_s-(2-Z_0)\beta]-(.25+1.4d_s)|q_s| .
$$

Use $C\le(Z_0-1)\beta$ and $-1+k+.36p\le.122$. Replace $\beta$ by $d_s/Z_0$ on the right. The resulting affine function of $d_s\in[0,Z_0/2]$ has endpoint bounds $.122-.25|q_s|$ and $.685-1.26|q_s|$, respectively, since $.122+\ell(Z_0-1)\le.685$. The positive part of the second dominates that of the first (check $|q_s|=0,.122/.25$). Integrating the triangle as before,

$$
 I\le\frac{.75\cdot.685^2}{2\cdot.85\cdot1.26}(v-u)\le.165(v-u). \tag{10}
$$

This holds also for $p\ge.1$ by the preceding tail estimate.

### Closing the reversed estimate for $v>0$

For $u<-1$ use $|Y|\ge.63$, $L\ge|u|-.37$ (since $t e^{-t}\le1/e$), $mY^2+\ell CY\ge.432Y^2$ and $\ell k(1-M_u)Cu\ge-.03|u|$. After the mixed term the $T$ coefficient is at least $.345\ell^2$. By (10), after reserving $.01(Y^2+L+T)$ in (6), the remainder is at least

$$
 .422\cdot.63^2+.205(|u|-.37)-.195|u|-.165\cdot.41>0.
$$

For $-1\le u\le v$ we have $M_u\ge.98$ by $\gamma\le1/42$ and $v<.41$. We claim $K/C_v\le.19\ell^2$. For $p\ge.1$ the tail analysis gives $K\le0$ here. For $p\le.1$ and $A_s\le0$, use $-1/e+\ell\beta(Z_0-1)<0$ in (7). Otherwise (8) and (9) give

$$
 K/C_v\le -1+k+\ell(Z_0-1)+.091\le .19\ell^2 .
$$

Indeed $C-\beta+d_s\le2(Z_0-1)\beta$, $a(1-1/e)+ka\le.091$ for $-1\le s\le0$, and $.36p\le.036$. For the last inequality the difference of the left and right bounds increases on each ratio subinterval, so check the right endpoints separately. Hence

$$
 I\le.095\ell^2 C_v(v^2+u^2)\le\ell^2(.117T+.143 L).
$$

Here $C_{vv}\le C_v$ gives $C\ge(1-e^{-v})C_v$ by integration, so $v C_v\le1.23 C$ by monotonicity of $v/(1-e^{-v})$ and $\log1.5<.41$. Also $u^2\le2L$. Use $\ell CY\ge-.8Y^2-\ell^2(.62/3.2)T$ and $|Cu|\le L+.31T$. The left side of (6) is bounded below by

$$
 (m-.8)Y^2+(.38\ell-.153\ell^2)L+
 \ell^2(.49-.08-.62/3.2-.0031-.117)T.
$$

Each coefficient exceeds $.01$, proving (6) for $u\le v$.

## 6. Forward integral

Let $u>v$. Now $q_s\ge0$ and $d_s\le\beta h$. We use a product derivative **only for $s\ge0$**. Set $\Delta_s=d_s-d_*$,

$$
 K_0=m\rho d_s(h-\hat y)-C_v h,\quad A_0=\max(1,R/(1+pR)),\qquad
 \widetilde K=\begin{cases}
 K & s<0,\\ K-K_0-C_v\min(h,\hat y)&s\ge0 .
 \end{cases}
$$

If $h\le\hat y$, then $K_0+C_v h\le0$. If $h\ge\hat y$, use $\rho d_*=(1+pR)C_v$ to write

$$
\begin{aligned}
 K_0+C_v\hat y
 &=m\rho\Delta_s(h-\hat y)+(m-1+mpR)C_v(h-\hat y)\\
 &\le m\rho A_0 [\Delta_s h+p d_s(h-\hat y)]
 =m\rho A_0\,\partial_s[\Delta_s(h-\hat y)] .
\end{aligned}
$$

Here $R C_v\le\rho A_0 d_s$ on this segment and $m\le1$. Integrate the derivative from $\max(v,0,\hat u)$ to $u$ if this segment exists. The lower endpoint contributes a nonpositive term. In all cases, including $p=0$,

$$
 q\int_v^u(K-\widetilde K)\,ds\le bq\rho A_0\, mG\Delta/b .
$$

The integral vanishes when $u\le0$. Write $I=q\int_v^u\widetilde K\,ds$. By (5), for $s\ge0$ we have

$$
 \widetilde K/C_v\le k(1-as)W_s+\ell(d_s-\beta)-\min(h,\hat y)-(p/b)d_s+B_s q_s. \tag{11}
$$

### Mixed term

For $v\ge0$ we have $bq\le e^{.25/3}-1\le.09$, $A_0\le1.53$ and $G\ge Y\ge u$. Thus $(1-bq\rho A_0)m\ge ak$ and there is no loss in replacing the last three terms on the left of (6) by $-I$.

For $v<0$ we have $A_0=1$, $bq\le.34$. If $u\le0$ the product cost is zero and $a|u|\le(a+.68)|G|$ as before. For $u>0$ only $\Delta>0$ can give a loss. In that case $u\le Y=G+\ell|C|/m$ and $.66m-ak\ge.56$. Therefore

$$
 (1-bq\rho A_0)mG\Delta/b-\ell ku\Delta
 \ge .56 G\Delta/b-(\ell^2 k/m)|C\Delta|
 \ge-\frac{\ell^5 T}{14\cdot64\cdot.56(13/14)^2}
$$

by completing the square with $|\Delta|\le.5|G|$, $C^2\le.5T$ and $b\le1/(14\ell)$. Thus it suffices to prove $U-\epsilon T-I\ge.01(Y^2+L+T)$ with $\epsilon=0$ for $v\ge0$, and for $v<0$ with $\epsilon=.003$ if $\ell\le1$ and $.008$ otherwise.

For $u\ge0$ we use $u\le Y$ and $u^2\le.8Y$. Indeed $e^r-1\ge(5/4)r^2$ for $r\ge0$ by the first three nonconstant Taylor terms and $r+r^3/6\ge(2/\sqrt6)r^2$.

### Nonnegative $v$

Here $h\ge1$, $C_v W_s=\rho d_s$ and $B_s\le1.5h$. Use $\int_v^u e^s\,ds\le Y$ in (11) and drop the negative terms to get

$$
 I\le.30uY[.3125+.75(.625+.45u)]\le.34Y^2.
$$

Since $CY\ge0$, $0\le C\le.62v$ and $\ell k(1-M_u)Cu\ge-.2\cdot.78125\cdot.62 L$, (6) follows.

### Negative $v$

Put $t=-v$. We use two sets of constants, with the first in each pair for $\ell\le1$ and the second for $\ell>1$. We need

$$
 C_v t\le|C|,\qquad \rho C_v t^2\le D_0|C|,\qquad
 D_0=1.232\ \text{or}\ 1.34. \tag{12}
$$

For the first integrate the increasing derivative $C_v$. For the second put $w=\rho t$. By concavity and $\hat y-1=\ell|C|/m$,

$$
 \beta(1-e^{-w})=|C|+\beta e^{-w}(\hat y^p-1)
 \le |C|(1+pR\hat y^{1-p}).
$$

Since $w^2e^{-w}\le.8(1-e^{-w})$,

$$
 \rho C_v t^2
 \le .8\hat y^p\frac{1+pR\hat y^{1-p}}{1+pR}|C|
 \le .8\hat y |C|\le D_0|C|.
$$

**Part with $s\le0$.** Use the original kernel for $s<0$. Since $h\le1$, $d_s\le\beta$ and $C<0$, (8) when $A_s>0$ and (7) otherwise imply

$$
 K/C_v\le [k(1+a|s|)-m]_++1.5\rho\cdot.30(s+t).
$$

The first term vanishes when $\ell\le1$ by $at\le.60$. Otherwise its integral over $[-t,0]$ is bounded by the integral of $[.625\cdot.68 |s|/t+.625-13/14]_+$, at most $.036t$ by the triangle area. Integrate the nonnegative bound all the way to zero even if $u<0$. By (12),

$$
\begin{aligned}
 I_-&=q\int_v^{\min(u,0)}\widetilde K\,ds\\
 &\le .30 C_v(u_++t)[\delta_0 t+.225\rho t^2]
 \le\alpha(T+|C|u_+), \tag{13}
\end{aligned}
$$

where $\delta_0=0$ or $.036$, and $\alpha=.084$ or $.102$, respectively. Indeed $.30\delta_0+.0675D_0\le\alpha$.

If $v<u\le0$ then $I=I_-$, $CY\ge0$ and $0\le Cu\le T$. Since $M_u\ge1$, $M_u T+(1-M_u)Cu\ge T$. This implies (6).

**Part with $s\ge0$ when $v<0<u$.** Use (11) with $\min(h,\hat y)\ge1$, $B_s\le1.5\rho h$ and $d_s\le\beta h^p$. In $W_s=(h/\hat y)^p+p\ell d_s/(m-\ell C)$ the second term times $k$ is absorbed by $(p/b)d_s$ since $k/(m-\ell C)\le.625/m<14$. Thus

$$
 \widetilde K/C_v\le(k+\ell\beta)p(h-1)+.45\rho h(s+t)
 \le\ell p(h-1)+.45\rho h(s+t).
$$

Here we used $k\le1$ and concavity at one. The chord bound gives $\int_0^u(e^s-1)\,ds\le uY/2$, so

$$
\begin{aligned}
 I_+&=q\int_0^u\widetilde K\,ds\\
 &\le.30 C_v(u+t)Y[.5\ell p u+.45\rho(u+t)]\\
 &\le.30 C_v Y[\max(.5\ell,.45)u^2+.90tu+.45\rho t^2]\\
 &\le d_0Y^2+e_0|C|Y . \tag{14}
\end{aligned}
$$

Here $d_0=.195$ or $.21$ and $e_0=.167$ or $.181$. Use $u^2\le.8Y$, $C_v\le.5$, $C_v t\le|C|\le.5$, $u\le Y$ and (12).

Finally $Cu<0$, $M_u\ge1$ and $I=I_-+I_+$. By (13)–(14), after reserving $.01(Y^2+L+T)$ the remaining expression in (6) is at least

$$
 A_1Y^2+(.5\ell^2-B_1)T-(\ell+E_1)|C|Y,\qquad
 (A_1,B_1,E_1)=
 \begin{cases}
 (.723,.097,.251)&\ell\le1,\\
 (.708,.120,.283)&\ell>1 .
 \end{cases}
$$

Indeed $m-d_0-.01\ge A_1$, $\epsilon+\alpha+.01=B_1$ and $\alpha+e_0=E_1$. Since $C^2\le.5T$ it suffices that

$$
 4A_1(.5-B_1/\ell^2)>.5(1+E_1/\ell)^2 .
$$

The left side increases and the right side decreases. At the left endpoints $3/4$ and $1$ the gaps exceed $.056$ and $.253$, respectively. This proves (6) in the last case.

## 7. Conclusion

Equations (5) and (6) give throughout the compact positive limit set in the small-rate argument

$$
 \boxed{-\mathcal E'/b\ge (\ell-k/D)r^2/b+kJ^2/(bD)+.01(Y^2+L+T).}
$$

Here $D>1/2$ and $k=\ell/2$, so $\ell-k/D>0$. Also $T=0$ forces $v=0$ since $\rho,\beta>0$. A zero derivative therefore requires $y=z=1$ and then $r=1-x=0$. At a minimum on $\Omega$ the derivative along a complete trajectory in $\Omega$ vanishes. Hence the equilibrium belongs to $\Omega$, giving convergence by Section 1. The inverse change of variables preserves convergence and stability.

The coefficient $.01$ is a bound in these variables on the limit set. The weight $T$ can degenerate as saturation or $1-p$ tends to zero. No parameter-independent convergence time follows. This result concerns the autonomous reduced equations only and makes no assertion at $b=0$ or $\gamma=0$.
