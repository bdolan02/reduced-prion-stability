# Stability through half saturation for every incidence exponent

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematics with OpenAI Codex (GPT-6)

**Theorem.** Consider [Gabriel’s autonomous limiting moment equations](https://arxiv.org/pdf/1406.1807#page=7) under the hypotheses of Section 1 with $R_0>1$. The endemic equilibrium is Lyapunov stable and attracts every positive solution if

$$
 \boxed{a=b>0,\qquad 0\le\beta\le\tfrac12,\qquad p\ge0,\qquad 0<\gamma\le b/4.}
$$

Here $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$ is the normalized saturation fraction. At equal rates $R_0=2/(1-\beta)$, so the saturation interval is equivalent to $2\le R_0\le4$ **with the other conditions retained**. In particular there is no nonconstant positive periodic solution in this range.

This extends the [half-saturation proof](https://github.com/bdolan02/reduced-prion-stability/blob/e46364c92fe9f821801d13ae7f9f0c3e7f7dccf2/all-exponents/PROOF.md). We give one small-rate argument for every $0<\beta\le1/2$ and $0\le p<1$. In the reversed integral the upper bound for $z$ improves when $\beta$ decreases. In the forward integral the curvature estimate retains $1-p$ and the final quadratic estimate retains $\beta$. These features allow both parameters to degenerate without imposing a positive cutoff. The [verification guide](VERIFICATION.md) separates the new checks from the earlier results used at larger rates and exponents. This is a written partial answer to the [Left to Solve question](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability). The unrestricted problem remains open.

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

Take $x=V/V_\ast$, $z=Q/Q_\ast$, $y=zW^{1/\gamma}$ and multiply time by $\mu$. The inverse has $W=(y/z)^\gamma$. With $u=\log y$, $v=\log z$, $\rho=1-p$, $D=1-\beta+\beta y^p z^\rho$, $P=x/D$ and $S=x+by$, the equations for $a=b$ become

$$
 x'=b(2-x-yP),\qquad u'=P-1,\qquad v'=e^{\gamma(u-v)}-1,\qquad
 S'=b(2-x-y),\qquad (z^\gamma)'=\gamma(y^\gamma-z^\gamma). \tag{1}
$$

For $p\ge1$ use the [earlier entropy result](https://github.com/bdolan02/reduced-prion-stability/blob/e46364c92fe9f821801d13ae7f9f0c3e7f7dccf2/NOTE.md). For $b\ge1/14$ use the [computer-assisted one-fourteenth theorem](https://github.com/bdolan02/reduced-prion-stability/blob/e46364c92fe9f821801d13ae7f9f0c3e7f7dccf2/uniform-rates/strip/FOURTEENTH.md) since $a=b$. For the rest of the proof take $0<b\le1/14$, $0\le p<1$ with $0\le\beta\le1/2$. Put

$$
 c=\gamma/b\in(0,1/4],\qquad m=1-b,\qquad k=1/2 .
$$

All finite decimals below are rationals.

Every positive orbit has compact closure inside the positive orthant. Indeed $S'\le b(2-S)$ bounds $x,y$ above, and the filter bounds $z$ above. With $A$ bounding $y$, $D\ge1/2$ gives $x'\ge b[2-(1+2A)x]$ and $u',v'\ge-1$ ensure continuation and a positive lower bound for $x$. On any sufficiently long interval with $y\le1/4$, comparison with $A=1/4$ forces $x>1$ in bounded time. While $z\ge1/2$ there, $v'\le2^{-\gamma}-1<0$, so $z\le1/2$ also holds within bounded time and persists. Then $D\le1$ and $u'>0$. Before this time use $u'\ge-1$ from entry or initial time. This bounds $y$ away from zero and the filter does the same for $z$.

The characteristic polynomial at $(1,1,1)$ is

$$
 t^3+(2b+\gamma+p\beta)t^2+(2b\gamma+bp\beta+b+\beta\gamma)t+b\gamma(1+\beta).
$$

The coefficients are positive and $(2b+\gamma)(b+\beta\gamma)>b\gamma(1+\beta)$. The cubic Hurwitz criterion gives local asymptotic stability. The compact omega-limit set $\Omega$ of an arbitrary positive orbit has a complete trajectory in it through each point, by taking limits of time translates and using uniqueness. If $\Omega$ contains the equilibrium, the original orbit enters its attracting neighborhood and converges.

For $\beta=0$ use $\ell(t)=t-1-\log t$. The derivative of $\ell(x)/b+\ell(y)$ is $-2(x-1)^2/x$. The energy is nonnegative and tends to a limit, hence is constant on $\Omega$. Along a complete trajectory there $x=1$, then $y=1$ by (1), then $z=1$ by the bounded complete filter. This settles zero saturation. Henceforth $\beta>0$.

## 2. Bounds on the limit set

At a maximum of $S$ we have $x+y=2$, so $S\le2$. At a maximum of $y$ we have $x=D\ge1/2$, giving $y\le1.5/b$. At either extremum of $z$ we have $y=z$. For a maximum $Z$ of $z$, average into the past with probability density $\gamma e^{-\gamma t}$ for $t\ge0$. The bounded complete filter gives $Z^\gamma=\langle y^\gamma\rangle$. Jensen's inequality gives $\langle y\rangle\ge Z$ and $\langle u\rangle\le\log Z=u$. Thus $\langle P\rangle=1+\gamma(u-\langle u\rangle)\ge1$ by integration by parts. Retaining $D\ge1-\beta$ gives $\langle x\rangle\ge1-\beta$. Integrating $S'$ the same way gives

$$
 2=cS+(1-c)\langle x\rangle+(1-\gamma)\langle y\rangle
 \ge Z+(1-c)(1-\beta),
$$

since $S\ge bZ$ at this point. In particular

$$
 z\le1.25+.75\beta\le13/8,\qquad bu\le b\log(1.5/b)\le(\log21)/14<.22 . \tag{2}
$$

While $y\le1/4$, the weighted geometric mean gives $D\le1+(5/8)\beta\le21/16$. On such a stretch $N=S-b/4\le x$ satisfies $N'\ge b(7/4-N)$. A stay extending to the infinite past would give $x\ge7/4$ and $u'\ge1/3$ throughout, contradicting compactness. From entry with $N=x>0$ we get $P\ge(4/3)(1-e^{-bt})$ at elapsed time $t$. Integrate the positive part of the deficit from one to obtain $-bu\le1-(1/3-b)\log4<.64$. At the extrema of $z$ these bounds on $bu$ apply to $bv$ as well.

For a variable $s$ write

$$
 d_s=\beta e^{ps+\rho v},\qquad D_s=1-\beta+d_s,\qquad
 q_s=\frac{e^{\gamma(s-v)}-1}{b}=c(s-v)M_s,\qquad
 M_s=\int_0^1 e^{t\gamma(s-v)}dt .
$$

Drop subscripts at $s=u$ except on $M_u$. For every $s$ between $u$ and $v$, the tangent and chord bounds on the exponential and $e^{.215}<1.24$ give

$$
 -.64\le bu,bv\le.22,\qquad |\gamma(s-v)|\le.215,\quad
 |bq_s|\le.24,\quad .892\le M_s\le1.12,\quad
 |q_s|\le.28|s-v| . \tag{3}
$$

For $s\le v$ we also have $M_s\le1$.

## 3. Reference graph and energy

For each $v$ define $\hat y>0$ by

$$
 m(\hat y-1)+d_*-\beta=0,\quad d_*=\beta\hat y^p e^{\rho v},\quad
 \hat u=\log\hat y,\quad C=d_*-\beta=m(1-\hat y),\quad R=d_* /(m\hat y).
$$

For $p>0$ the left side increases from a negative value to infinity with positive derivative. At $p=0$ the explicit graph $1-\beta(e^v-1)/m$ is positive near the required range $e^v\le13/8$, including segments to zero in $v$. The smooth graph has $\operatorname{sgn}C=\operatorname{sgn}v$, and implicit differentiation gives

$$
 C_v=\frac{\rho d_*}{1+pR},\qquad
 C_{vv}=\rho C_v\frac{1-pR^2}{(1+pR)^2}.
$$

For $v\ge0$ we have $\hat y\le1$, $d_*\le(13/8)\beta$ and $C\le(5/8)\beta$. For $v\le0$ we have $\hat y\ge1$, $-\beta<C\le0$, $d_*\le\beta$ and $R\le.54$. Hence

$$
 .66\le\hat y\le1.54,\quad m-C>.616,\quad
 R\le\frac{13/16}{13/14-5/16}<1.32,\qquad
 0<C_v\le13/16,\quad 0\le C_{vv}\le\rho C_v . \tag{4}
$$

Indeed $pR^2<1$ when $p\le1/2$. For $p\ge1/2$, $v\ge0$ gives $d_*\le\beta\sqrt{13/8}<.64$ and $C\le\beta(\sqrt{13/8}-1)<.14$, so $R<.82$. For $v\le0$ use $R\le.54$.

Write $Y=y-1$, $G=y-\hat y$, $\Delta=d-d_*$, $L=uY$ and $T=Cv$ (a product). Then $L,T,G\Delta\ge0$. Integrating the derivative bound gives $C^2\le(13/16)T$, and $C^2\le\beta T$ for $v\le0$. Introduce

$$
 r=1+b-S+C-bku,\quad B=Y+ku,\quad J=\Delta+bB,\quad
 H=mG-bku+C_vq,\quad F=DH+kJ .
$$

Since $D u'=-(r+J)$ and $r'=b(H-r-ku')$, the potential is chosen with

$$
 \Psi_u=F,\qquad
 \Psi_v(v,v)=C_v\left[e^v-1+kv+\frac{\beta e^v-d_*}{b}\right]+kC/c .
$$

Explicitly, take $\int_v^u F(s,v)ds$ plus a primitive in $v$ of $F(v,v)+\Psi_v(v,v)$ with the displayed diagonal prescription. This defines a smooth potential on the domain needed above. For $\mathcal E=r^2/(2b)+\Psi$, direct differentiation gives $-\mathcal E'=(1-k/D)r^2+JH+kJ^2/D-bq\Psi_v$. The rearrangement we need is

$$
\begin{aligned}
 -\mathcal E'/b
 &=(1-k/D)r^2/b+kJ^2/(bD)+U+mG\Delta/b-ku\Delta-q\int_v^u K\,ds, \tag{5}\\
 U&=mY^2+k(m-b)L-bk^2u^2+CY+kM_u T+k(1-M_u)Cu,\\
 K&=\rho d_s[m(e^s-\hat y)+k(1-bs)]-(p/b)C_vd_s
      +(d_s-\beta-e^s)C_v\\
 &\hspace{10mm}+(\rho d_s C_v+D_s C_{vv})q_s-D_s C_v c e^{\gamma(s-v)} .
\end{aligned}
$$

Indeed $K=F_v-C_v(e^s+k)-(p/b)C_vd_s$. Integrating at fixed $v$ gives $\Psi_v=C_vJ/b+kC/c+\int_v^u K\,ds$, since $\partial_s d_s=p d_s$. Use $q/c=M_u(u-v)$ to obtain (5). The numerator $d_s-\beta$ comes from $D_s-2k$ and varies with saturation.

## 4. Product derivative in the forward orientation

For $u>v$, put $h=e^s$, $\Delta_s=d_s-d_*$ and split off

$$
 K_0=m\rho d_s(h-\hat y)-C_v h,\qquad
 A=\max(1,R/(1+pR)).
$$

If $h\le\hat y$, then $K_0\le-C_v h$. If $h\ge\hat y$, use $\rho d_*=(1+pR)C_v$ to write

$$
\begin{aligned}
 K_0+C_v\hat y
 &=m\rho\Delta_s(h-\hat y)+(m-1+mpR)C_v(h-\hat y)\\
 &\le m\rho A [\Delta_s h+p d_s(h-\hat y)]
 =m\rho A\,\partial_s[\Delta_s(h-\hat y)] .
\end{aligned}
$$

Here $R C_v\le\rho A d_s$ on this segment and $m\le1$. Integrate the derivative only on the part with $s\ge\hat u$. The lower endpoint contributes a nonpositive term since the product is nonnegative. If that segment is empty, $G\Delta$ is still nonnegative. Thus

$$
 q\int_v^u [K_0+C_v\min(e^s,\hat y)]\,ds
 \le .32\,mG\Delta/b ,
$$

because $0\le bq\le.24$ and $\rho A\le1.32$. There is no factor $\rho/p$, even at $p=0$.

### The mixed term

Define $\widetilde K=K-K_0-C_v\min(e^s,\hat y)$ for $u>v$ and $\widetilde K=K$ for $u\le v$. With $k=1/2$ the following lower bound holds for the last three terms of (5).

$$
 mG\Delta/b-ku\Delta-q\int_v^u K\,ds
 \ge -\epsilon T-q\int_v^u\widetilde K\,ds,\qquad
 \epsilon=\begin{cases}.003&u>v,\\ .035&u\le v.\end{cases} \tag{B}
$$

Indeed $|\Delta|\le(d_*/\hat y)|G|\le1.24|G|$ and $|\hat u|\le |C|/(m\cdot.66)\le1.64|C|$. The first estimate follows by comparing $t^p$ with $1,t$ at $t=y/\hat y$. For $y\ge\hat y$ use $\log(y/\hat y)\le G/\hat y$. For $y<\hat y$ use $t/(1-e^{-t})\le1+t$ at $t=\hat u-u$. In either case

$$
 b|u-\hat u|\le \frac{(1+.44)/14+.64}{.66}|G|\le1.13|G|
$$

using $\log1.54<.44$. This leaves at least $(.68m-.565)G\Delta/b\ge0$ for $u>v$, and $(m-.565)G\Delta/b\ge.36G\Delta/b$ otherwise, before charging $-k\hat u\Delta$.

For $u\le v$, completing the square costs at most $.82^2(1.24)C^2/(14\cdot4\cdot.36)\le.035T$. For $u>v$, the only adverse case $\hat u\Delta>0$ requires $v<0$ and $u>\hat u>0$. Indeed $v\ge0$ would force $\hat u\le0$ and $\Delta\ge0$. In the adverse case $b|u-\hat u|\le b|G|$, $|\hat u|\le |C|/m$, $|\Delta|\le.5|G|$ and $C^2\le.5T$. Use $.68m-b/2\ge.59$ instead of the coarser coefficient. The cost is at most $.54^2(.5)C^2/(14\cdot4\cdot.59)\le.003T$. This proves (B).

## 5. Reversed integral

Set $I=q\int_v^u\widetilde K\,ds$. Our aim for both orders is

$$
 U-\epsilon T-I\ge .01(Y^2+L+T). \tag{6}
$$

By (3), $bu^2\le(b+.64)L$ using $t/(1-e^{-t})\le1+t$ at $t=-u>0$ and $u^2\le L$ for $u\ge0$. Therefore $k(m-b)L-bk^2u^2\ge.25L$. For $|u|\le1$ we have $u^2\le2L$ and can improve $.25$ to $.39$.

Suppose $u\le v$. Then $\widetilde K=K$, $\epsilon=.035$ and $q_s\le0$. Put

$$
 h=e^s,\qquad W_s=\frac{\rho d_s}{C_v}=(1+pR)(h/\hat y)^p,\qquad
 A_s=m(h-1)+C+\tfrac12(1-bs),\qquad B_s=\rho d_s+D_s C_{vv}/C_v .
$$

These are auxiliary functions. By (4) and (5) we have $B_s\ge0$ and

$$
 K/C_v\le W_s A_s-h-\beta+(1-14p)d_s+B_s q_s. \tag{7}
$$

If $v\le0$, then $h\le1$, $d_s\le\beta$, $\hat y\ge1$ and $W_s\le1.54$. For $h\le.1$, $A_s\le-(13/14)(.9)+.5+.32<0$. Otherwise $-\log h\le\log10<2.4$, so $A_s\le(13/14)(h-1)+.5+2.4/28\le.59h$. Thus $K\le0$ and the reversed orientation gives $I\le0$. Both $CY$ and $(1-M_u)Cu$ are nonnegative, proving (6).

### Controlling the saturation dependence when $v>0$

Now $0<v<.49$, $h\le z$ and $d_s\le(13/8)\beta$. We estimate the term involving $W_s$ without putting a positive lower bound on $\beta$. Use the exact splitting

$$
 W_s-1=\frac{p d_s}{m-C}+(h/\hat y)^p-1 .
$$

**When $h\le1$ and $A_s>0$**, write $(h/\hat y)^p-1=(d_s/d_*)[1-(\hat y/h)^p]$. The square bracket is at most $p\log(h/\hat y)\le-p\log\hat y\le pC/(m-C)$. Thus $W_s-1\le2p d_s/(m-C)$ by $C\le d_*$. Since $A_s\le5/16+.5+.32$, we get $(W_s-1)A_s\le4p d_s$. Also $A_s-h=-bh-m+C+.5-.5bs$. Substitution in (7) gives

$$
 K/C_v\le -.108-.375\beta+(1-10p)d_s+B_s q_s . \tag{8}
$$

If $s\ge-1$, replace $-.108$ by $-.392$ using $-.5bs\le1/28$.

**When $h\ge1$**, $0<A_s\le 5/8+5/16+.5=1.4375$ and $d_s\ge\beta$. By concavity,

$$
 W_s-1\le p\left[\frac{d_s+C}{m-C}+\frac{h-1}{\hat y}\right] .
$$

The first term in the brackets times $A_s$ is at most $3.8d_s$ by $C\le.625d_s$ and (4). For the second, $1/\hat y=1+C/(m-C)\le1+1.02\beta$. Use (2) and $\beta^2\le\beta/2$ to obtain

$$
 A_s(h-1)/\hat y\le1.4375(.25+.75\beta)(1+1.02\beta)\le.36+2\beta.
$$

Hence $(W_s-1)A_s\le p(.36+6d_s)$. Since $A_s-h\le-.5+C$,

$$
 K/C_v\le-.5-.375\beta+d_s+p(.36-8d_s)+B_s q_s . \tag{9}
$$

**When $A_s\le0$**, (7) directly gives $K/C_v\le-h-\beta+(1-14p)d_s+B_s q_s$.

### Integration

For $p\ge.15$ the three bounds are nonpositive. In (9) use $1-8p\le0$ and $.36p\le.36$. For $p\le.15$, (4) and the curvature formula give

$$
 C_{vv}/C_v\ge.85(1-.15\cdot1.32^2)/(1+.15\cdot1.32)^2>.43,
 \qquad B_s\ge .215+1.28d_s .
$$

If $A_s>0$, (8) and (9) imply

$$
 K/C_v\le-.108+(10/13)d_s-(.215+1.28d_s)|q_s|
$$

using $\beta\ge(8/13)d_s$. If $A_s\le0$ replace $-.108+(10/13)d_s$ by $(5/13)d_s$. Both affine bounds in $d_s$ are nonpositive at zero and at most $.52-1.24|q_s|$ at $13/16$. Consequently in all cases

$$
 (K/C_v)_+\le (.52-1.24\cdot.89c(v-s))_+,
$$

where $t_+=\max(t,0)$. Integrating this triangle and using $|q|\le c(v-u)$ gives

$$
 I\le C_v(v-u)\frac{.52^2}{2\cdot1.24\cdot.89}\le .1(v-u). \tag{10}
$$

For $u<-1$ we have $|Y|\ge.63$, $L\ge.63|u|$, $mY^2+CY\ge(m-(5/16)/.63)Y^2$ and $k(1-M_u)Cu\ge-.017|u|$. Hence

$$
 U-.035T-I\ge
 \left(m-\frac{5/16}{.63}-\frac{.049}{.63^2}\right)Y^2+
 \left(.25-\frac{.117}{.63}\right)L+(.446-.035)T ,
$$

which implies (6).

For $-1\le u\le v$, we can use $K/C_v\le.234$. For $p\le.15$ and $A_s>0$ use the improved constant in (8), or $-.5+.36p\le-.446$ in (9), and $d_s-.375\beta\le1.25\beta$. For $A_s\le0$ use $h\ge1/e>1/3$. Integrating this constant gives

$$
 I\le.234\,c\,C_v(v-u)^2\le.117 C_v(v^2+u^2)\le.15T+.096u^2.
$$

Indeed $C_{vv}\le C_v$ gives $C\ge(1-e^{-v})C_v$ by integration. Thus $v C_v\le1.27C$ by monotonicity of $v/(1-e^{-v})$ on $0<v\le\log(13/8)$. Also $C^2\le.65T$ by $C\le(e^v-1)/2$ and the increasing secant on that interval. Use $CY\ge-.72Y^2-C^2/(4\cdot.72)$ and $|Cu|\le L+.325T$. Since $1-M_u\in[0,.108]$,

$$
 U-.035T-I\ge(m-.72)Y^2+(.39-.054-.192)L+
 \left(.446-.035-\frac{.65}{4\cdot.72}-.054\cdot.325-.15\right)T .
$$

The last coefficient exceeds $.01$. This finishes (6) for $u\le v$.

## 6. Forward integral

Let $u>v$ and $\epsilon=.003$. Keep $h,W_s,B_s$ from Section 5. Since $q_s\ge0$,

$$
 \widetilde K/C_v
 \le \tfrac12(1-bs)W_s+d_s-\beta-\min(h,\hat y)+B_s q_s,\qquad
 B_s\le\rho(1-\beta+2d_s). \tag{11}
$$

This follows by the definition of $\widetilde K$ and dropping $-(p/b)d_s$ and $-D_s c e^{\gamma(s-v)}$ after division by $C_v$. Now $s\ge v$, so $d_s\le\beta h$. We will use $u\le Y$ and $u^2\le.8Y$ when $u\ge0$. Indeed $e^r-1\ge(5/4)r^2$ for $r\ge0$ by the first three nonconstant Taylor terms and $r+r^3/6\ge(2/\sqrt6)r^2$.

**Case $v\ge0$.** Then $h\ge1$, $C_v W_s=\rho d_s$ and $B_s\le1.5h$. Integrating the bound from (11) and using $\int_v^u e^s ds\le Y$ yields

$$
 I\le .28uY[.25+(13/16)(.5+.42u)]\le.261Y^2.
$$

Here $CY\ge0$, $0\le C\le.65v$ and $k(1-M_u)Cu\ge-.06\cdot.65 L$. This proves (6) in this case.

**Case $v<0$.** Set $t=-v$, so $\hat y\ge1$, $C_v\le\beta$, $C^2\le\beta T$. We need the two bounds

$$
 C_v t\le|C|,\qquad \rho C_v t^2\le1.232|C| . \tag{12}
$$

For the first integrate the increasing derivative $C_v$. For the second put $r_0=\rho t$. By concavity,

$$
 \beta(1-e^{-r_0})=|C|+\beta e^{-r_0}(\hat y^p-1)
 \le |C|(1+pR\hat y^{1-p}).
$$

Since $r_0^2 e^{-r_0}\le.8(1-e^{-r_0})$,

$$
 \rho C_v t^2
 \le .8\hat y^p\frac{1+pR\hat y^{1-p}}{1+pR}|C|
 \le .8\hat y |C|\le1.232|C|.
$$

### The part with $s\le0$

Here $B_s\le\rho(1+\beta)$ and $\min(h,\hat y)=h$. For $s\le-.54$, $W_s\le(1+.54p)e^{ps}\le1$. For $-.54\le s\le0$, $W_s\le1.54$ and $h-d_s\ge.5e^{-.54}>.27(1+.54/14)$. In both ranges

$$
 \widetilde K/C_v\le\tfrac12(1+b|s|)-\beta+.28\rho(1+\beta)(s+t).
$$

Integrate this nonnegative upper bound from $v$ all the way to zero even if $u<0$. By $bt\le.64$, (12) and $u_+=\max(u,0)$,

$$
\begin{aligned}
 I_-&=q\int_v^{\min(u,0)}\widetilde K\,ds\\
 &\le.28 C_v(u_++t)[(.66-\beta)t+.14(1+\beta)\rho t^2]\\
 &\le(.24-.2\beta)(T+|C|u_+).
\end{aligned} \tag{13}
$$

In the last step use $.28[.66-\beta+.14(1+\beta)1.232]\le.24-.2\beta$. If $v<u\le0$ this is all of $I$. We have $CY\ge0$, $0\le Cu\le T$ and $M_u\ge1$, giving $M_u T+(1-M_u)Cu\ge T$. This implies (6).

### The part with $s\ge0$ when $v<0<u$

Here $W_s\le1.54h^p$, $d_s\le\beta h^p$, $\min(h,\hat y)\ge1$ and $B_s\le1.5\rho h$. Retain the power in (11) and use concavity at one to get

$$
 \widetilde K/C_v\le1.27(h^p-1)+.42\rho h(s+t)
 \le1.27p(h-1)+.42\rho h(s+t).
$$

The exponential lies below its chord, so $\int_0^u (e^s-1)ds\le uY/2$. Thus

$$
\begin{aligned}
 I_+&=q\int_0^u\widetilde K\,ds\\
 &\le.28 C_v(u+t)Y[.635p u+.42\rho(u+t)]\\
 &\le.28 C_v Y[.635u^2+.84tu+.42\rho t^2]\\
 &\le.19Y^2+.15|C|Y .
\end{aligned} \tag{14}
$$

The middle line uses $p+\rho=1$. In the last line use $u^2\le.8Y$, $C_v\le.5$, $C_v t\le |C|\le.5$, $u\le Y$ and (12).

Finally $Cu<0$, $M_u\ge1$ and $I=I_-+I_+$. Combining (13) and (14),

$$
 U-.003T-I\ge .73Y^2+.25L+(.257+.2\beta)T-1.39|C|Y .
$$

After reserving $.01(Y^2+L+T)$, the remaining coefficient of $T$ satisfies $.247+.2\beta\ge.69\beta$. Since $C^2\le\beta T$ and $4\cdot.72\cdot.69>1.39^2$, the quadratic remainder is nonnegative. This proves (6) in the last case.

## 7. Conclusion

Equations (5), (B) and (6) give, throughout the compact positive limit set in the small-rate argument,

$$
 \boxed{-\mathcal E'/b\ge (1-k/D)r^2/b+kJ^2/(bD)+.01(Y^2+L+T).}
$$

Here $D>k$, and $T=0$ forces $v=0$ because $\rho,\beta>0$. A zero derivative therefore requires $y=z=1$ and then $r=1-x=0$. At a minimum on $\Omega$ the derivative along a complete trajectory in $\Omega$ vanishes. Hence the equilibrium belongs to $\Omega$, giving convergence by Section 1. The inverse change of variables preserves convergence and stability.

The coefficient $.01$ is a bound in these variables on the limit set. The weight $T$ can degenerate as saturation or $1-p$ tends to zero. No parameter-independent convergence time follows, and no assertion is made at $b=0$ or $\gamma=0$.
