# Stability for unequal rates with zero incidence exponent

**bdolan02** · 13 December 2026 · AI-assisted mathematical research with OpenAI Codex (GPT-6)

## 1. Theorem

Consider the positive autonomous limiting ODE from [Pierre Gabriel (2015), equations (13)–(18)](https://arxiv.org/abs/1406.1807) in the [Left to Solve question](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability). Use $\lambda_0$ for the original production rate and reserve $\lambda$ for a ratio. Assume $\lambda_0,\delta,\mu,\tau,\gamma,M_p>0$, $\omega\ge0$, $p=0$, $h=\omega M_p$, and $R_0=\lambda_0\tau/(\delta\mu)>1$. Thus
$$
 \dot V=\lambda_0-\delta V-\frac{\tau VW^{1/\gamma}Q}{1+hQ},\qquad
 \dot W=\gamma W\left(\frac{\tau V}{1+hQ}-\mu W\right),\qquad
 \dot Q=\mu Q(W-1).
$$
Define
$$
 V_*=\frac{\mu+\lambda_0 h}{\tau+\delta h},\quad
 Q_*=\frac{R_0-1}{\tau/\delta+h},\quad
 a=\frac{\delta}{\mu},\quad b=\frac{Q_*}{V_*},\quad
 \beta=\frac{hQ_*}{1+hQ_*}.
$$
**Claim.** The equilibrium $(V_*,1,Q_*)$ is Lyapunov stable and attracts every positive solution if
$$
 \boxed{p=0,\quad b>0,\quad
 \frac34\le\lambda=\frac ab\le\frac54,\quad
 0\le\beta\le\frac23,\quad 0<\gamma\le b/4.}
$$
In particular there is no nonconstant positive periodic solution in this range.

The argument extends the [equal-rate proof](https://github.com/bdolan02/reduced-prion-stability/blob/da904b6909159c457310afd2209477d6ba9f2b29/equal-rates/PROOF.md). For $b\le1/6$ we use a nonlinear function of $z$ to bound its maximum. We then choose the logarithmic term in the shifted energy so that the derivative loses its dependence on $x$. The derivative forces $y=z=1$ on a minimizing trajectory and the equation for $y$ recovers $x=1$. The remaining rates follow from the entropy and filter arguments in Section 6.

## 2. Reduction to a compact limit set

Use $x=V/V_*$, $z=Q/Q_*$ and $y=zW^{1/\gamma}$. The inverse uses $W=(y/z)^\gamma$. Write $u=\log y$, $v=\log z$, $D=1-\beta+\beta z$, $P=x/D$, $A=1+\lambda$, $c=\gamma/b$. Since $\tau V_*=\mu(1+hQ_*)$ and $\lambda_0=\delta V_*+\mu Q_*$, in time scaled by $\mu$ we have
$$
 x'=b(A-\lambda x-yP),\qquad u'=P-1,\qquad
 v'=e^{cb(u-v)}-1. \tag{1}
$$
The smooth positive coordinate change and constant positive time scaling preserve convergence and stability. The normalized equilibrium is $(1,1,1)$.

Put $S=x+by$. Then $S'=b(A-\lambda x-y)\le bA-\min(a,1)S$, bounding $x,y$ above. The filter $(z^\gamma)'=\gamma(y^\gamma-z^\gamma)$ bounds $z$ above. Since $D\ge1/3$, $x'=b[A-(\lambda+y/D)x]$ bounds $x$ away from zero. Also $u',v'\ge-1$, so standard continuation gives a positive solution for all positive time.

During an excursion with $y\le1/8$, $x'\ge b[A-(\lambda+3/8)x]$ forces $x\ge1$ after a fixed time and keeps it there. While $z\ge1/2$ we have $v'\le 4^{-\gamma}-1<0$, so after another bounded time $z\le1/2$ and cannot increase through that value on the excursion. Then $P\ge1$. Integrating $u'\ge-1$ up to the time these bounds hold, from the entrance or initial time, gives a positive lower bound on $y$ independent of the excursion. The filter gives a positive lower bound on $z$.

The orbit therefore has a compact nonempty omega-limit set $\Omega$ in the positive octant. Through each point of $\Omega$ passes a trajectory defined for all real time in $\Omega$. Indeed take time translates converging at time zero and use bounded velocities, compactness and diagonal extraction on bounded time intervals. The limiting functions solve the integral equations. In particular derivatives at smooth extrema on $\Omega$ vanish.

The characteristic polynomial at equilibrium in coordinates $(x,u,v)$ is
$$
 t^3+(a+b+\gamma)t^2+[(a+b)\gamma+b+\beta\gamma]t+\gamma(a\beta+b).
$$
The middle coefficients have product greater than $\gamma(a\beta+b)$, already by retaining $\gamma b+(a+b)\beta\gamma$ and observing the remaining positive terms. The cubic Hurwitz criterion and linearization give local asymptotic stability. Thus membership of the equilibrium in $\Omega$ proves convergence.

For $\beta=0$, let $\ell(t)=t-1-\log t$. Then $(\ell(x)/b+\ell(y))'=-A(x-1)^2/x$. The energy has a limit, hence is constant on $\Omega$. There $x=1$, then $y=1$ by (1), and boundedness throughout the past in the filter gives $z=1$. Assume $\beta>0$ below.

## 3. Bounds when $0<b\le1/6$

In this range $a\le5/24$ and $\gamma\le1/24$. We work on $\Omega$. At a maximum of $S$ one has $\lambda x+y=A$, so $S\le X:=1+1/\lambda$. Thus $y\le X/b$. Since $b\log(X/b)$ is increasing here,
$$
 bu\le b\log(X/b)\le \tfrac16\log 14<4/9,\qquad au\le5/9. \tag{2}
$$

### 3.1. An upper bound for $z$

For $z\ge1$ use
$$
 H(z)=\int_1^z(1+\sqrt{1-1/t})\,dt,\qquad
 J=H(z)+c(S+a u).
$$
Since $0<2\gamma\le1$, concavity applied to $(\sqrt{y/z})^{2\gamma}$ yields $z'\le2cb(\sqrt{yz}-z)$. Write $L=H'(z)$. Then
$$
 \begin{aligned}
 J'/(cb)&\le 2L(\sqrt{yz}-z)+1-y+\lambda x(1/D-1)\\
 &=-(\sqrt y-L\sqrt z)^2+1-z+(L-1)^2z+\lambda x(1/D-1).
 \end{aligned}
$$
The middle two terms cancel. Thus $J'<0$ if $z>1$. If $Z=\max_\Omega z>1$, a maximum of $J$ on $\Omega\cap\{z\ge1\}$ must be attained at $z=1$, by two-sided differentiability at any point with $z>1$. At a maximum of $z$, $y=Z$ and $S+a u>0$. Consequently
$$
 H(Z)\le c(X+4\lambda/9)\le 2/3 .
$$
For the last inequality the convex function $1+1/\lambda+4\lambda/9$ has maximum at an endpoint of $[3/4,5/4]$, at most $8/3$. But
$$
 H(3/2)\ge \tfrac12+\int_1^{3/2}\sqrt{(t-1)/(3/2)}\,dt
 =\tfrac12+\frac1{3\sqrt3}>\tfrac23 .
$$
Hence $z\le3/2$ in all cases. Set $d=\beta z$, $C=D-1$, $K=\lambda D$, $C_+=\max(C,0)$. We have
$$
 D\le4/3,\quad d\le1,\quad d/D\le3/4,\quad C_+/d\le1/3,\quad
 \lambda C-1\le-7/12,\quad K\le5/3,\quad v\le41/100. \tag{3}
$$
The fraction $d/D$ is increasing in each of $\beta,z$.

### 3.2. Low excursions and exponential slopes

While $y\le1/4$, let $N=S-b/4$. Then $N\le x$ and $N'\ge b(A-1/4-\lambda N)$, since $a\le1$. At the entrance $N=x>0$, so at elapsed time $t$,
$$
 x\ge(1+3/(4\lambda))(1-e^{-at}),\qquad P\ge(6/5)(1-e^{-at}).
$$
An excursion extending indefinitely into the past is impossible. Comparison starting arbitrarily far back with bounded $N$ would give $P\ge6/5$ throughout, contradicting bounded $u$. Thus integrating the negative part of $u'$ gives
$$
 -au\le a\log4+\int_0^\infty [1-(6/5)(1-e^{-s})]_+\,ds
 =a\log4+1-\tfrac15\log6\le a\log4+13/20. \tag{4}
$$
Here $[r]_+=\max(r,0)$. This holds also for $y>1/4$. Hence $-bu\le (\log4)/6+(4/3)(13/20)\le11/10$. At the extrema of $z$ we have $y=z$, so every logarithmic bound (2), (4) holds for $v$ too.

For $s$ between $u$ and $v$ put
$$
 w=u-v,\quad q_s=(e^{cb(s-v)}-1)/b,\quad q=q_u,\quad R(s)=1-a(1+s).
$$
Then
$$
 0<R(s)\le7/4,\qquad |q_s|\le(31/100)|s-v|,\qquad
 0\le q/c-w\le b|q||w|. \tag{5}
$$
Indeed $1-5/24-5/9>0$ and $1+13/20+(5/24)(\log4-1)<7/4$. Also $|cb(s-v)|\le(4/9+11/10)/4<39/100$. Convexity gives $\int_0^1 e^{rt}\,dr\le(1+e^t)/2$, and $e^{39/100}<37/25$. For $s\le v$ we have the better $|q_s|\le |s-v|/4$. Finally $0\le e^t-1-t\le |t||e^t-1|$ by integration.

## 4. A shift that cancels the dependence on $x$

Continue with $b\le1/6$. Define
$$
 Y=y-1,\quad G=Y+\lambda C,\quad T=uY+\lambda C v,\quad
 B=G+K u,\qquad r=D-x-bB .
$$
The nonnegative $T$ vanishes exactly at $u=v=0$. The choice $K=\lambda D$ gives
$$
 r=D R(u)-S+a+b,\qquad r'=b[G+R(u)d q] .
$$
The $x$ terms cancel because $D u'=x-D$ and $S'=b(A-\lambda x-y)$. Set
$$
 \begin{aligned}
 F(u,v)&=D[G+R(u)d q],\\
 W(u,v)&=\int_v^u F(s,v)\,ds+
 \int_0^v [F(t,t)+d(t)R(t)B(t,t)+\lambda K(t)C(t)/c]\,dt,\\
 \mathcal E&=r^2/(2b)+W(u,v).
 \end{aligned}
$$
Here $d(t)=\beta e^t$, $C(t)=d(t)-\beta$, $K(t)=\lambda(1+C(t))$. Evaluation at $(s,v)$ sets $y=e^s$ and replaces $q$ by $q_s$.

Since $W_u=F$, $v'=bq$ and $D u'=-(r+bB)$, direct differentiation gives
$$
 -\mathcal E'/b=BG+q[dR(u)B-W_v].
$$
The prescribed partial derivative on the diagonal is $W_v(v,v)=dR(v)B(v,v)+\lambda K C/c$. Off this diagonal, $D_v=d_v=d$, $\partial_v q=-c e^{cbw}$ and $B_u=y+K$ give
$$
 \begin{aligned}
 [F_v-\partial_u(dR B)]/d&=\mathcal L(u,v),\\
 \mathcal L(s,v)&=(1+a)(\lambda C-1)+a K(1+2s)+a(2+s)e^s\\
 &\quad +R(s)[(d+D)q_s-D c e^{cb(s-v)}].
 \end{aligned} \tag{6}
$$
Integrate from $v$ to $u$ and use $uG=T+\lambda C w$ to obtain
$$
 -\mathcal E'/b=G^2+KT-I,\qquad
 I=\lambda K C(q/c-w)+d q\int_v^u\mathcal L(s,v)\,ds. \tag{7}
$$
The right side is independent of $x$.

## 5. Bounding the two integral terms

Let $\langle f\rangle=\int_0^1 f(v+t w)\,dt$ be the segment average, including when $w=0$. Put $f(s)=(2+s)e^s$. Because $qw\ge0$, an upper bound on the averaged kernel in (7) gives an upper bound on its cost in either orientation. By (5) the first term of $I$ is at most $d q w\,a K C_+/d$. Discard the nonpositive term $-R(s)D c e^{cb(s-v)}$ from (6). Thus $I\le I_0+I_1$, where
$$
 \begin{aligned}
 N_0&=(1+a)(\lambda C-1)+a K(1+u+v+C_+/d),\\
 I_0&=d q w\, [N_0+a\langle f\rangle],\\
 I_1&=d(d+D)q\int_v^u R(s)q_s\,ds.
 \end{aligned} \tag{8}
$$

### 5.1. The cubic cost $I_1$

For $u\le v$, the integral in $I_1$ is nonnegative by orientation and $q\le0$. Hence $I_1\le0$. For $u>v$, (3) and (5) give
$$
 I_1\le K\frac{(7/4)^2(31/100)^2}{2\lambda}\,d w^3. \tag{9}
$$
For $t\ge0$, $e^t-1\ge(5/4)t^2$ by the first three positive terms of its series and $t+t^3/6\ge(3/4)t^2$. Therefore $u_+^3\le(4/5)uY$ and $d v_-^3\le(4/5)Cv$, using $u_+=\max(0,u)$, $v_-=\max(0,-v)$.

* If $0\le v<u$, then $d w^3\le(4/5)T$.
* If $v<u\le0$, then $d w^3\le(4/5)Cv\le(16/15)T$.
* If $v<0<u$, then $d\le2/3$. Convexity using weights $2/5,3/5$ gives
$$
 d w^3\le(25/4)d u^3+(25/9)d v_-^3
 \le(10/3)uY+(20/9)Cv\le (10/3)T.
$$

In particular $I_1\le(2/3)KT$ whenever $u>v$, since the worst coefficient is $47089/72000$. For $0\le v<u$ we have $I_1\le KT/6$.

### 5.2. The case $v\le0$

Here $C\le0$, $D\le1$, $K\le5/4$. If $u\le0$ then $f(s)\le2$ on the segment, so
$$
 N_0+a\langle f\rangle\le-1+a(1/4+2)<0.
$$
Thus $I_0\le0$. Suppose now $u>0$. We have
$$
 N_0\le -1+a/4+(5/4)au<0
$$
by (2). We split according to $y$.

**If $y\ge3$**, $a(2+s)\le 2a+au\le35/36<1$. Also $d w\le(2/3)u+2/(3e)\le u$ since $u\ge\log3>1$. Using $G\ge y-11/6\ge7y/18$ and $u\le(3/8)y$ by $\max_{y>0}(\log y)/y=1/e$ gives
$$
 I_0\le (31/100)d w(y-z)\le(4/5)G^2. \tag{10}
$$

**If $1<y\le3$**, the average $\langle f\rangle$ is at most $3+2/\log3<5$. Indeed $f(s)\le2$ for $s\le0$, and on $[0,\log3]$ it increases from two. Thus the largest possible average occurs on $[0,\log3]$ and follows by the primitive $(1+s)e^s$. Consequently
$$
 \frac{N_0+a\langle f\rangle}{\lambda}
 \le-\frac1\lambda+b[-1+\lambda(1+\log3)+5]
 \le-\frac45+\frac16[-1+(5/4)(21/10)+5]<\frac13 . \tag{11}
$$
To bound $w^2$, first observe
$$
 \frac{d}{D} v^2\le\frac{\sqrt z}{D} C v\le \frac98 C v.
$$
The first inequality uses $-\log z\le (1-z)/\sqrt z$, equivalently $t\le2\sinh(t/2)$ for $t=-\log z\ge0$. The second follows from $D\ge(1+2z)/3$ and $3/(2\sqrt2)\le9/8$. Since $d/D\le2/3$ for $z\le1$ and $u^2\le uY$,
$$
 \frac{d}{D} w^2\le \frac{d}{D}(3u^2+3v^2/2)\le2uY+(27/16)Cv\le(9/4)T.
$$
From (5) and (11) we obtain $I_0\le(93/400)KT$.

### 5.3. The case $v>0$

**If $u>v$**, then (2) and (3) give
$$
 N_0\le -7/12+(5/3)[(5/24)(1+41/100+1/3)+5/9]=91/96<1.
$$
As before $a(2+s)\le1$. Now $w^2\le uY$, $w(y-z)\le uY$ and $d\le K$ by $d/D\le3/4\le\lambda$. Hence
$$
 I_0\le(31/100)d[w^2+w(y-z)]\le(31/50)KT.
$$
Here the better $I_1\le KT/6$ applies.

**If $u\le v$**, first consider $u<-1$. On $[-1,v]$ the average of $f$ is $e^v$ by the same primitive. Extending down to $u$ only decreases it because $f(s)\le e^{-1}$ for $s\le-1$. Consequently
$$
 N_0+a\langle f\rangle\le
 -7/12+(5/24)[-7/12+(5/3)(41/100+1/3)+3/2]<0.
$$
Thus $I_0\le0$.

Finally suppose $-1\le u\le v$. By (3), $\langle f\rangle\le(2+41/100)(3/2)$. Therefore
$$
 \begin{aligned}
 (N_0+a\langle f\rangle)/\lambda
 &\le -7/15+(1/6)[-7/12+(5/3)(1+82/100+1/3)+(241/100)(3/2)]\\
 &<2/3 .
 \end{aligned}
$$
Here $uY\ge u^2/2$ and $v(z-1)\ge v^2$. Hence
$$
 \frac{d}{D}w^2\le \tfrac32 u^2+3\beta v^2\le4T
$$
by $z/D\le3/2$. Since $|q|\le|w|/4$ in this orientation, $I_0\le(2/3)KT$. We have $I_1\le0$ throughout $u\le v$.

### 5.4. Minimum on the limit set

The largest combined coefficient charged to $KT$ above is at most
$$
 \max\{2/3,\ 2/3+93/400,\ 31/50+1/6\}<9/10.
$$
Thus on $\Omega$,
$$
 \boxed{\displaystyle -\mathcal E'/b\ge (1/5)G^2+(1/10)KT.} \tag{12}
$$
Start a trajectory at a minimum of $\mathcal E$ on $\Omega$. It stays in $\Omega$ and the energy cannot increase, so the whole forward trajectory remains at this minimum. By (12) it satisfies $T=0$ at every time. Since $\beta>0$, this gives $y=z=1$ identically. Equation (1) then gives $x=1$. The local stability in Section 2 proves convergence.

## 6. The complementary rates

These are direct specializations of the [divided-difference](https://github.com/bdolan02/reduced-prion-stability/blob/da904b6909159c457310afd2209477d6ba9f2b29/DIVIDED.md) and [filter](https://github.com/bdolan02/reduced-prion-stability/blob/da904b6909159c457310afd2209477d6ba9f2b29/FILTERS.md) arguments. We include them to show the overlap without relying on any computer-assisted parameter cover.

### 6.1. $1/6\le b<1/\lambda$

Now $0<\gamma\le b/4<1$. Let $\ell(t)=t-1-\log t$, $h_1(y)=\gamma y^{\gamma-1}$. Set
$$
 \begin{aligned}
 E_0 &=\ell(y^\gamma)/\gamma+
 \frac\beta\gamma\int_1^{z^\gamma}
       \frac{t^{1/\gamma}-1}{1-\beta+\beta t^{1/\gamma}}\,dt,\\
 E &=E_0+\frac{\ell(x)}b
 \begin{cases}
 h_1(y)& x<1,\\
 \gamma& x\ge1 .
 \end{cases}
 \end{aligned}
$$
This is $C^1$ at $x=1$ since $\ell(1)=\ell'(1)=0$. Write $X_1=1-x$, $Q_x=X_1^2/x$, $\Delta=1-D$, $U=\Delta(1-z^\gamma)\ge0$ and $J_1=1-y^\gamma+h_1(y)(y-D)$. Then
$$
 D E_0'=X_1(1-y^\gamma)-U,\qquad
 D(\ell(x)/b)'=X_1(y-D)-A D Q_x .
$$
For $x<1$ we get
$$
 D E'=-U+X_1 J_1-A D h_1(y)Q_x+
 (x-D)y h_1'(y)\ell(x)/b. \tag{13}
$$
If $D\le x<1$, then $z\le D$. The tangent to $t^\gamma$ at $y$ gives $J_1\le1-z^\gamma+h_1(y)(z-D)\le1-z^\gamma$. Hence $X_1 J_1\le U$ and the term with $h_1'$ is nonpositive, so $E'<0$.

If $x<1$ and $x<D$, the same tangent evaluated at one gives $J_1\le h_1(y)\Delta$. Since $X_1\Delta-DQ_x=-X_1(D-x)/x$,
$$
 D E'/h_1(y)
 \le -U/h_1(y)-\lambda DQ_x
 +(D-x)[(1-\gamma)\ell(x)/b-X_1/x].
$$
Use $-\log x\le(1-x)/\sqrt x$ as in the estimate following (11) and the polynomial comparison
$$
 \frac{(1-\gamma)x\ell(x)}{X_1}
 \le\sqrt x-x\le \frac16[1+(3/4)X_1]\le b(1+\lambda X_1).
$$
The gap in the middle inequality is $[(21\sqrt x-12)^2+3]/504$. The bracket in the derivative bound is thus at most $\lambda Q_x$, giving $D E'/h_1(y)\le -U/h_1(y)-\lambda xQ_x<0$.

Finally let $x\ge1$ and $Z_1=x-1$. Concavity at one gives
$$
 D E'\le -U+\gamma Z_1(D-1)-A\gamma DQ_x .
$$
For $D\le1$ this is nonpositive, strictly so if $x>1$. For $D>1$ put $j=1-1/D$. Since $z\ge D$, $z^\gamma-1\ge\gamma\log D\ge\gamma j$, whence $U/D\ge\gamma j^2$. Also $jZ_1-j^2\le Q_x$ because
$$
 (1+Z_1)(Q_x-jZ_1+j^2)=(1-j)(Z_1^2-jZ_1+j^2)+j^3\ge0 .
$$
This leaves $E'\le-\lambda\gamma Q_x$. The energy has a limit on the compact orbit closure and is constant on $\Omega$. There $x=1$ and then $DE'=-U=0$ forces $z=1$ since $\beta>0$. Along an entire trajectory in $\Omega$, (1) yields $y=1$ too.

### 6.2. $b\ge1/\lambda$

On an entire trajectory in $\Omega$, set $f(t)=\int_0^\infty a e^{-as}y(t-s)\,ds$. Then $f'=a(y-f)$ and $S'=b(A-\lambda S)+b(a-1)y$. Boundedness throughout the past gives $S=A/\lambda+(a-1)f/\lambda$. Equivalently,
$$
 x-1=-b(y-1)+(b-1/\lambda)(f-1).
$$
Let $M=\max_\Omega|y-1|$. Both $|f-1|$ and $|z-1|$ are at most $M$, the latter by $y=z$ at extrema of $z$. If $M>0$, at an attaining point $u'=0$ and $x=D$. This implies
$$
 b M\le (b-1/\lambda+\beta)M<bM
$$
since $\beta\le2/3<4/5\le1/\lambda$. Therefore $y=1$ throughout $\Omega$, and $z=x=1$ follows. This completes the proof.

## 7. Scope

The theorem includes all $b>0$. The proof needs no common lower bound on either $\gamma/b$ or positive $\beta$. It gives no uniform speed of convergence. It concerns the autonomous ODE only. Positive incidence exponents and saturation fractions beyond $2/3$ are outside this theorem. The unrestricted problem remains open. The [exact checks](VERIFICATION.md) support the written argument. No Lean proof of this result or clinical conclusion is claimed.
