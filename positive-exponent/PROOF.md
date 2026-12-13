# Positive exponents from one half upward at equal rates

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematics with OpenAI Codex (GPT-6)

**Theorem.** For [Gabriel's autonomous reduced system](https://arxiv.org/pdf/1406.1807#page=7) with $R_0>1$, the positive equilibrium is Lyapunov stable and attracts every positive solution if

$$
 a=b>0,\qquad \beta=\tfrac12,\qquad p\ge\tfrac12,\qquad 0<\gamma\le b/4.
$$

In particular this includes $p=1/2$ and $\gamma=b/4$ for every $b>0$. This is a written partial result for the [Left to Solve problem](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability). The open question focuses on $p<1$ or $a<1$. The overlap $p\ge1$, $a\ge1$ is already in Gabriel’s cooperative case. The unrestricted conjecture remains open. The [checks](VERIFICATION.md) cover algebra and scalar bounds. There is no Lean verification of this theorem.

The main estimate is for $1/2\le p<1$ and $0<b\le3/20$. It uses the [shifted average](https://github.com/bdolan02/reduced-prion-stability/blob/7c6a45eb0184e76f27cf5437ad30fdf772c0447d/simultaneous/analysis/SHIFT.md) with a different estimate for its derivative. The key is to keep a favorable difference *inside* the integral. Below the diagonal it controls the entire integrand. Above the diagonal a monotone difference pays for the only large positive term, with a cubic error controlled by the two logarithmic variables.

## 1. Scope and reduction

Let $\lambda,\delta,\mu,\tau,M_p,\gamma>0$, $\omega\ge0$, $h=\omega M_p$, $R_0=\lambda\tau/(\delta\mu)>1$ and $f(I)=\tau/(1+hI)$. The system under consideration is

$$
 \dot V=\lambda-\delta V-f(I)VW^{1/\gamma}Q,\quad
 \dot W=\gamma W(f(I)V-\mu W),\quad
 \dot Q=\mu Q(W-1),\quad I=W^{p/\gamma}Q .
$$

Its unique positive equilibrium is $(V_\ast,1,Q_\ast)$ with

$$
 V_\ast=\frac{\mu+\lambda h}{\tau+\delta h},\quad
 Q_\ast=\frac{R_0-1}{\tau/\delta+h},\quad
 a=\frac{\delta}{\mu},\quad b=\frac{Q_\ast}{V_\ast},\quad
 \beta=\frac{hQ_\ast}{1+hQ_\ast}.
$$

Indeed $\tau V_\ast=\mu(1+hQ_\ast)$ and $\lambda=\delta V_\ast+\mu Q_\ast$. Use $x=V/V_\ast$, $z=Q/Q_\ast$, $y=zW^{1/\gamma}$ and time multiplied by $\mu$. The inverse has $W=(y/z)^\gamma$. The [earlier note](https://github.com/bdolan02/reduced-prion-stability/blob/7c6a45eb0184e76f27cf5437ad30fdf772c0447d/NOTE.md) covers $p\ge1$ and $p+\gamma\ge1$. For the remaining cases with $b\ge3/20$, the [divided difference theorem, (1)](https://github.com/bdolan02/reduced-prion-stability/blob/7c6a45eb0184e76f27cf5437ad30fdf772c0447d/DIVIDED.md) applies. In fact for $0<x<1$, writing $\ell(x)=x-1-\log x$, one has

$$
 (1-\gamma)\frac{x\ell(x)}{1-x}
 \le\sqrt x-x < \tfrac3{20}(2-x)\le b+a(1-x).
$$

Here $-\log x\le (1-x)/\sqrt x$ follows from $2\sinh(t/2)\ge t$ for $t=-\log x\ge0$. The strict gap is $[(17\sqrt x-10)^2+2]/340$. These two earlier results are used as written theorems.

Henceforth take $0<b\le3/20$, $a=b$, $\beta=1/2$, $1/2\le p<1$, $\rho=1-p$ and $c=\gamma/b\in(0,1/4]$. All finite decimals denote exact rationals. Put $u=\log y$, $v=\log z$ and define, for a variable $s$,

$$
 d_s=\tfrac12 e^{ps+\rho v},\qquad D_s=\tfrac12+d_s,\qquad
 q_s=(e^{\gamma(s-v)}-1)/b.
$$

Omit the subscript for evaluation at $s=u$. With $P=x/D$, $S=x+by$ the equations give

$$
 x'=b(2-x-yP),\quad u'=P-1,\quad v'=bq,\quad
 S'=b(2-x-y),\quad (z^\gamma)'=\gamma(y^\gamma-z^\gamma). \tag{1}
$$

Every positive orbit has compact closure in the positive orthant, as in [the orbit bounds](https://github.com/bdolan02/reduced-prion-stability/blob/7c6a45eb0184e76f27cf5437ad30fdf772c0447d/FILTERS.md). Indeed $S'\le b(2-S)$ and the last filter bound $x,y,z$ above. With an upper bound $A$ for $y$, $x'\ge b[2-(1+2A)x]$, $u',v'\ge-1$ give continuation and a positive lower bound for $x$. On a sufficiently long excursion $y\le1/4$, the same comparison with $A=1/4$ forces $x>1$ within bounded time. While $z\ge1/2$ on that excursion, $v'\le2^{-\gamma}-1<0$, so $z\le1/2$ also holds after a bounded time and persists. Then $D<1$ and $u'>0$. Before that time use $u'\ge-1$ from entry or initial time. This bounds $y$ away from zero, hence also $z$ by the filter.

The characteristic polynomial at $(1,1,1)$ in $(x,y,z)$ is

$$
 t^3+(2b+\gamma+p\beta)t^2+(2b\gamma+bp\beta+b+\beta\gamma)t+b\gamma(1+\beta).
$$

Its coefficients are positive and the product of the middle two exceeds the constant term, already by retaining $(2b+\gamma)(b+\beta\gamma)$. Thus the equilibrium is locally asymptotically stable by the cubic Hurwitz criterion.

## 2. Uniform estimates on a limit set

Let $\Omega$ be the compact omega-limit set of any positive orbit. Each point lies on a complete trajectory in $\Omega$ by compactness, translation in time and uniqueness. We will use only bounds on this set. First,

$$
 S\le2,\quad z\le13/8,\qquad -.5\le bu,bv\le .35 . \tag{2}
$$

At a maximum of $S$ one has $x+y=2$, so $S\le2$. At a maximum of $y$, $x=D\ge1/2$, hence $y\le1.5/b$ everywhere. Thus $bu\le b\log(1.5/b)\le .15\log 10<.35$. At either extremum of $z$ one has $y=z$, so both bounds on $bu$ carry over to $bv$.

At a maximum $Z$ of $z$, use the average $\langle\cdot\rangle$ into the complete past with density $\gamma e^{-\gamma t}$ for $t\ge0$. The filter gives $Z^\gamma=\langle y^\gamma\rangle$. By Jensen's inequality $\langle y\rangle\ge Z$ and $\langle u\rangle\le\log Z=u$. Integrating (1) by parts gives $\langle P\rangle=1+\gamma(u-\langle u\rangle)\ge1$, so $\langle x\rangle\ge1/2$. The same operation on $S'$ gives

$$
 2=c S+(1-c)\langle x\rangle+(1-\gamma)\langle y\rangle
 \ge Z+(1-c)/2
$$

since $S\ge bZ$ at this point. Thus $Z\le13/8$.

For the lower bound, when $y\le1/4$ we have $d\le\frac12\max(y,\sqrt{yz})$ since $p\ge1/2$, and consequently $D\le.82$. On such an interval $N=S-b/4\le x$ satisfies $N'\ge b(7/4-N)$. An interval extending to the infinite past is impossible, since then $x\ge7/4$ throughout and $u'$ is bounded below by a positive constant, contradicting compactness. From entry with $N=x>0$ this gives $P\ge 2.13(1-e^{-bt})$ at elapsed time $t$. Integrating the positive part of $1-2.13(1-e^{-bt})$ gives

$$
 -bu\le b\log 4+1-1.13\log(213/113)
 <.15(1.4)+1-1.13(.63)<.5.
$$

Outside these intervals the bound holds directly. This proves (2).

For every $s$ between $u$ and $v$, $|\gamma(s-v)|\le.2125$. Write $q_s=c(s-v)M_s$ where $M_s=\int_0^1 e^{t\gamma(s-v)}\,dt$. The tangent and chord bounds for the exponential give

$$
 .88\le1-.2125/2\le M_s\le(1+e^{.2125})/2<1.12,\quad
 |q_s|\le.28|s-v|,\quad |bq_s|\le.24 . \tag{3}
$$

## 3. A reference value depending on the lag

Set $m=1-b\ge.85$ and $k=1/2$. For fixed $v$, define $\hat y>0$ by

$$
 m(\hat y-1)+d_*-\tfrac12=0,\qquad
 d_*=\tfrac12\hat y^p e^{\rho v},\qquad
 C=d_*-\tfrac12=m(1-\hat y),\quad \hat u=\log\hat y .
$$

The left side of the defining equation is strictly increasing from a negative value to infinity, with positive derivative. Thus $\hat y$ is unique and smooth. Evaluation at one gives $\operatorname{sgn} C=\operatorname{sgn}v$. Subscripts $v$ on $C$ denote ordinary derivatives. Implicit differentiation gives

$$
 R=\frac{d_*}{m\hat y},\qquad C_v=\frac{\rho d_*}{1+pR},\qquad
 C_{vv}=\rho C_v\frac{1-pR^2}{(1+pR)^2}.
$$

For $v\ge0$ we have $\hat y\le1$ and $C\le(\sqrt{13/8}-1)/2<.14$. For $v\le0$ we have $-.5<C\le0$. Consequently

$$
 .83\le\hat y\le1.6,\quad d_*\le.64,\quad R\le.91,\quad
 0<C_v\le.26,\quad 0\le C_{vv}\le\rho C_v. \tag{4}
$$

Indeed $R\le.64/(.85\cdot.83)$ and even $R\le.5/.85<.6$ when $v\le0$. For $d_*\le.52$ the first derivative bound is immediate. Otherwise $\hat y<1$, so $R\ge.52$ and $C_v\le.32/1.26$. Integrating the bound on $C_v$ from zero gives $C^2\le.26\,T$ for $T=Cv$ (a product).

For $v\le0$ we also have

$$
 C_v\le.8\rho e^{\rho v},\qquad |C|\ge(1-e^{\rho v})/3.2 . \tag{5}
$$

The first follows from $\hat y^p\le1.6$. For the second, use
$(1-e^{\rho v})/2=|C|+\tfrac12 e^{\rho v}(\hat y^p-1)\le(1+.5/.85)|C|$.

## 4. Energy and the signed integral

Write $Y=y-1$, $G=y-\hat y$, $\Delta=d-d_*$, $L=uY\ge0$. Thus $mG=mY+C$, $G\Delta\ge0$. Set

$$
\begin{aligned}
 r&=1+b-S+C-bku,\qquad B=Y+ku,\qquad J=\Delta+bB,\\
 H&=mG-bku+C_vq,\qquad F=DH+kJ .
\end{aligned}
$$

Then $u'=-(r+J)/D$ and $r'=b(H-r-ku')$ by (1). Take a smooth potential $\Psi$ with

$$
 \Psi_u=F,\qquad \Psi_v(v,v)=C_v\left[e^v-1+kv+\frac{e^v/2-d_*}{b}\right]+kC/c .
$$

Explicitly, take $\int_v^u F(s,v)\,ds$ plus a primitive in $v$ of $F(v,v)+\Psi_v(v,v)$ with the displayed diagonal prescription. For $\mathcal E=r^2/(2b)+\Psi$ we obtain

$$
 -\mathcal E'=(1-k/D)r^2+JH+kJ^2/D-bq\Psi_v .
$$

The key rearrangement is

$$
\begin{aligned}
 -\mathcal E'/b
 &= (1-k/D)r^2/b+kJ^2/(bD)+U+mG\Delta/b-ku\Delta
     -q\int_v^u K(s,v)\,ds, \tag{6}\\
 U&=B(mY+C-bku)-kCq/c,\\
 K(s,v)&=\rho d_s[m(e^s-\hat y)+k(1-bs)]-\frac p b C_v d_s
       +(d_s-\tfrac12-e^s)C_v\\
 &\hspace{12mm}+(\rho d_s C_v+D_s C_{vv})q_s-D_s C_v c\, e^{\gamma(s-v)} .
\end{aligned}
$$

Indeed $K=F_v-C_v(e^s+k)-(p/b)C_v d_s$, with the partial derivative taken at fixed $s$. Since $\partial_s d_s=p d_s$, we have $\Psi_v=C_v(B+\Delta/b)+kC/c+\int_v^u K(s,v)\,ds$. Substitution yields (6). In particular the term $-p C_v d_s/b$ retains its sign even at very small $b$.

## 5. The scalar part

With $M_u$ as in (3),

$$
 U=mY^2+k(m-b)L-bk^2u^2+CY+kM_u T+k(1-M_u)Cu .
$$

We use $bu^2\le.65L$. For $u\ge0$ this follows from $e^u-1\ge u$. For $u<0$ use $t/(1-e^{-t})\le1+t$ at $t=-u$ and (2). Also $|Cu|\le L+T$. For $|u|\ge1$ use $|Y|\ge.5\ge|C|$. Otherwise $u^2\le2L$ by the same elementary bounds, and $2|Cu|\le u^2+C^2$. Using $CY\ge-(Y^2+C^2)/2$ and $C^2\le.26T$ now gives

$$
 U\ge .35Y^2+.1275L+.25T. \tag{7}
$$

## 6. Below the diagonal

Suppose $u\le v$. We show $K(s,v)\le0$ for $u\le s\le v$. Since $q_s\le0$, the last two terms of $K$ in (6) are nonpositive by (4). Write $h_s=e^s$ and $A_s=m(h_s-\hat y)+(1-bs)/2$.

**If $v\le0$**, then $h_s\le1\le\hat y$ and $d_s\le.5$. For $h_s\le.1$, $A_s\le-.85(.9)+.75<0$. For $.1\le h_s\le1$,

$$
 A_s\le.85(h_s-1)+.5-.075\log h_s\le.5h_s .
$$

For the last step subtract $.5h_s$ and use convexity and the endpoint values. Since $C_v/(\rho d_s)=(\hat y/h_s)^p/(1+pR)\ge1/1.6$, the term $-h_s C_v$ suffices.

**If $v>0$**, then $d_*\ge.5$ and

$$
 \frac{p C_v}{b\rho}\ge\frac{.25}{.15(1+.5\cdot.91)}>1.14
$$

by monotonicity of $p/(1+pR)$ in $p$. For $h_s\le1$ we have $A_s\le C+.75\le.89$ and $d_s-.5-h_s<0$ since $d_s\le\frac12\max(h_s,\sqrt{(13/8)h_s})$ and $\frac12\sqrt{(13/8)h_s}-h_s\le13/128$. For $1\le h_s\le z\le13/8$ we have $d_s\le13/16$ and $A_s\le.625+.14+.5=1.265$, while

$$
 \frac{(.5+h_s-d_s)C_v}{\rho d_s}
 \ge \frac{(11/16)(.5/1.91)}{13/16}>.22 .
$$

This proves the desired sign in both cases. With the reversed integral and $q\le0$ we get $q\int_v^u K\,ds\le0$.

## 7. Above the diagonal

Suppose $w=u-v>0$. First,

$$
 \int_v^u \rho d_s (e^s-\hat y)\,ds\le(\rho/p)\Delta G .
$$

If $u\le\hat u$ the integral is nonpositive. Otherwise discard any negative part, use $e^s-\hat y\le G$ on the positive part, and integrate $d_s$ from $\max(v,\hat u)$ to $u$. Since $\rho\le p$ and $bq\le.24$, the cost after multiplication by $mq$ is at most $.24\,mG\Delta/b$.

By (4) and $q_s\ge0$, the remaining integrand satisfies

$$
\begin{aligned}
 K-\rho d_s m(e^s-\hat y)
 \le C_v\left[
 \frac{1-bs}{2}(1+pR)(e^s/\hat y)^p
 -\tfrac12-e^s
 -\left(\frac{p-2\rho bq_s}{b}-1\right)d_s+\frac{\rho q_s}{2}\right].
\end{aligned}
$$

The coefficient in parentheses is at least $.26/.15-1>.73$. All terms in the square brackets except the last have nonpositive sum.

* For $v\le0\le s$, the first term is at most $.8 e^s$ by $\hat y\ge1$ and $R\le.6$.
* For $v\le s\le0$, put $t=e^{s/2}$. The first term is at most $.8(1-bs)t\le.8t+.09\le t^2+.25$ using $-s e^{s/2}\le2/e<.75$ and $(t-.4)^2\ge0$.
* For $0\le v\le s$, $d_s\ge.5 e^{ps}$ and the first term is at most $(.955/.83)e^{ps}<1.16e^{ps}$. Thus the sum is at most $(1.16-.365)e^{ps}-e^s-.5<0$.

Write $u_+=\max(u,0)$, $v_-=\max(-v,0)$. By (3), the residual cost is at most

$$
 q\int_v^u \tfrac12\rho C_v q_s\,ds
 \le \tfrac{.28^2}4 \rho C_v w^3
 \le .0784\rho C_v(u_+^3+v_-^3).
$$

For $t\ge0$, $e^t-1\ge(5/4)t^2$ by the first three nonconstant Taylor terms and $t+t^3/6\ge(2/\sqrt6)t^2$. Hence $u_+^3\le.8L$. Also $\rho C_v\le.13$ and for $v<0$, (5) gives, at $t=\rho v_-$,

$$
 \rho C_v v_-^3\le .8 t^2 e^{-t}v_-
 \le .8^2(1-e^{-t})v_-\le 2.048 T .
$$

Together with Section 6 this yields for either order

$$
 q\int_v^u K\,ds\le .24\,mG\Delta/b+.009 L+.161 T. \tag{8}
$$

## 8. Mixed term and convergence

By $0<p\le1$ and comparison of $t^p$ with $1,t$ at $t=y/\hat y$,

$$
 |\Delta|\le(d_*/\hat y)|G|\le.78|G|.
$$

We also have $b|u-\hat u|\le.87|G|$. When $y\ge\hat y$ use $\log(y/\hat y)\le G/\hat y$. When $y<\hat y$ use $t/(1-e^{-t})\le1+t$ at $t=\hat u-u$ and

$$
 b(1+\hat u-u)/\hat y
 \le(.15+.15\cdot.48+.5)/.83<.87
$$

since $\log 1.6<.48$. Finally $|\hat u|\le|C|/(.85\cdot.83)\le1.42|C|$ by the mean value theorem. Thus

$$
\begin{aligned}
 .76\,mG\Delta/b-ku\Delta
 &\ge .21\,G\Delta/b-.71|C\Delta|\\
 &\ge -\frac{.71^2\cdot.78\cdot.15}{4\cdot.21}C^2
 \ge -.019T ,
\end{aligned}
$$

where the second line uses $G\Delta\ge\Delta^2/.78$ and completes the square. Equations (6)–(8) give

$$
 \boxed{-\mathcal E'/b\ge(1-k/D)r^2/b+.35Y^2+.11L+.07T.} \tag{9}
$$

Here $D>k$, $L,T\ge0$, and $T=0$ implies $v=0$ by the strict sign of $C$. Equality with zero forces $y=z=1$, then $r=0$ forces $x=1$. At a minimum of $\mathcal E$ on $\Omega$ its derivative along a complete trajectory in $\Omega$ is zero. Consequently the equilibrium belongs to $\Omega$. Local asymptotic stability gives an attracting neighborhood that the original orbit enters, so the orbit converges. The smooth inverse change of variables preserves convergence and Lyapunov stability. This proves the theorem.

The argument uses $\rho>0$ only in the new range $p<1$. It requires no uniform positive lower bound on $b$, $c$ or $\rho$. It does not establish a convergence rate uniform in those parameters, global stability for the unrestricted model, or a theorem about the full growth-fragmentation equation.
