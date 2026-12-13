# Global stability at equal rates through a quarter of the coupling

**bdolan02** · 13 December 2026 · AI-assisted mathematical research with OpenAI Codex (GPT-6)

## 1. Statement and normalization

Consider the positive autonomous limiting ODE in [Pierre Gabriel (2015), equations (13)–(18)](https://arxiv.org/abs/1406.1807) as specified by the [Left to Solve question](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability). Let $\lambda,\delta,\mu,\tau,M_p,\gamma>0$, $\omega\ge0$, and $p=0$. Set $h=\omega M_p$ and $R_0=\lambda\tau/(\delta\mu)>1$. The system in this case reads

$$
 \dot V=\lambda-\delta V-\frac{\tau VW^{1/\gamma}Q}{1+hQ},
 \qquad \dot W=\gamma W\left(\frac{\tau V}{1+hQ}-\mu W\right),
 \qquad \dot Q=\mu Q(W-1).
$$

Write
$$
 V_*=\frac{\mu+\lambda h}{\tau+\delta h},\qquad
 Q_*=\frac{R_0-1}{\tau/\delta+h},\qquad
 a=\frac{\delta}{\mu},\quad b=\frac{Q_*}{V_*},\quad
 \beta=\frac{h Q_*}{1+hQ_*}.
$$

**Theorem.** The equilibrium $(V_*,1,Q_*)$ is Lyapunov stable and attracts every positive forward solution whenever
$$
 \boxed{p=0,\qquad a=b>0,\qquad 0\le\beta\le\tfrac12,\qquad 0<\gamma\le b/4.}
$$
In particular this includes $\beta=1/2,\ \gamma=b/4$ at every positive $b$. It rules out nonconstant positive periodic solutions under these hypotheses.

The key estimate below works for $0<b\le3/20$. It sharpens the [previous shifted energy](https://github.com/bdolan02/reduced-prion-stability/blob/6c5c575d8a1cad3b39000fae85559dfef4cff88c/simultaneous/history/SIGN.md) using the bound on $\beta$, a bound for $z$ at a maximum of a combined quantity, and separate estimates according to the order of the logarithms. For larger $b$ we give the direct specializations of the [divided difference](https://github.com/bdolan02/reduced-prion-stability/blob/6c5c575d8a1cad3b39000fae85559dfef4cff88c/DIVIDED.md) and [filter](https://github.com/bdolan02/reduced-prion-stability/blob/6c5c575d8a1cad3b39000fae85559dfef4cff88c/FILTERS.md) arguments. This proof needs no limiting return map or numerical covering.

Set $x=V/V_*$, $z=Q/Q_*$, $y=zW^{1/\gamma}$, $u=\log y$, $v=\log z$, $D=1-\beta+\beta z$, $P=x/D$. With primes denoting derivatives in time scaled by $\mu$, the identities $\tau V_*=\mu(1+hQ_*)$ and $\lambda=\delta V_*+\mu Q_*$ give
$$
 x'=b(2-x-yP),\qquad u'=P-1,\qquad v'=e^{\gamma(u-v)}-1. \tag{1}
$$
The inverse is $V=V_*x,\ Q=Q_*z,\ W=(y/z)^\gamma$. Both maps are smooth on the positive octant and the time scaling is positive. The equilibrium becomes $(1,1,1)$.

## 2. Why a sign on the limit set suffices

For clarity we include the compactness and local arguments. Write $S=x+by$. Then $S'=b(2-x-y)$, so $S'\le 2b-\min(b,1)S$. This bounds $x,y$ above and $(z^\gamma)'=\gamma(y^\gamma-z^\gamma)$ bounds $z$ above. With $D\ge1/2$ and $y$ bounded, $x'=2b-b(1+y/D)x$ bounds $x$ away from zero. Since $u',v'\ge-1$, no variable can reach zero in finite time. Standard continuation gives global existence.

During a stretch with $y\le1/4$, $x'\ge b(2-3x/2)$ forces $x\ge1$ after a fixed time and maintains it thereafter. Also $v'\le2^{-\gamma}-1<0$ while $z\ge1/2$, so $z\le1/2$ after a fixed time and stays there on the stretch. Then $P\ge1$ and $y$ cannot decrease. Integrate $u'\ge-1$ up to the larger of these two times from the initial time or from each entrance at $y=1/4$. This bounds $y$ away from zero and the filter for $z^\gamma$ gives the same for $z$.

Every positive orbit therefore has a nonempty compact omega-limit set $\Omega$ inside the octant. Time translates through convergent sequences of points with times tending to infinity have subsequences converging on every bounded time interval, by compactness, bounded velocity and a diagonal argument. Passing to the integral equations gives an entire trajectory in $\Omega$ through each point. In particular derivatives at smooth extrema on $\Omega$ vanish. The linearization in $(x,u,v)$ at $(1,0,0)$ has characteristic polynomial
$$
 t^3+(2b+\gamma)t^2+(2b\gamma+b+\beta\gamma)t+b\gamma(1+\beta).
$$
All coefficients are positive and the product of the middle two exceeds the constant, already from $\gamma b+2b\beta\gamma$ and the remaining positive terms. The cubic Hurwitz test and linearization give local asymptotic stability. Thus finding the equilibrium anywhere in $\Omega$ proves convergence.

For $\beta=0$, let $\ell(t)=t-1-\log t$. The derivative of $\ell(x)/b+\ell(y)$ is $-2(x-1)^2/x$. This nonnegative energy has a limit along the orbit, so is constant on $\Omega$. On an entire trajectory there $x=1$, then $y=1$ by (1), then $z=1$ by boundedness of $z^\gamma$ throughout the past. Henceforth $\beta>0$.

## 3. Uniform estimates for the small rates

Suppose $0<b\le3/20$. Write $c=\gamma/b\le1/4$, $d=\beta z$, $C=D-1$, $K=D/2$. All bounds below are on $\Omega$. At a maximum of $S$ we have $x+y=2$, hence $S\le2$. Thus
$$
 bu\le b\log(2/b)\le (3/20)\log(40/3)<2/5 .
$$
The function in the middle increases on this interval. By concavity, $z'\le cb(y-z)$. Consequently
$$
 (z+cS+cb u)'\le cb(1-z+x(1/D-1)),
$$
which is negative if $z>1$. At a maximum of the expression in parentheses on the left, $z\le1$, so the expression is at most $1+c(2+2/5)\le8/5$. At a maximum of $z$ above one, $y=z$ and $u>0$. Hence $z\le8/5$ everywhere. In particular
$$
 D\le13/10,\quad K\le13/20,\quad d\le4/5,\quad d/D\le8/13,\quad
 C_+/d\le3/8, \qquad C_+=\max(C,0).
$$
For the ratio $d/D$ use $\beta\le1/2$, giving $d/D\le z/(1+z)$.

On a low excursion $y\le1/4$, starting at its entrance and writing $t$ for elapsed time, $x\ge(4/3)(1-e^{-3bt/2})$. Since $4/3>13/10$, this gives $u'\ge-e^{-3bt/2}$. An excursion extending indefinitely into the past would give $x\ge4/3$ throughout, hence $u'>0$ by a uniform margin, contradicting compactness. Integrating from the entrance gives $-bu\le b\log4+2/3<9/10$. At both extrema of $z$ we have $y=z$. Therefore
$$
 -9/10\le bu,bv\le2/5,\qquad b u^2\le(21/20)u(y-1). \tag{2}
$$
For $u\ge0$ the last factor $21/20$ can be replaced by $3/20$. For $u<0$ use $1-e^u\ge |u|/(1+|u|)$.

Put $w=u-v$, $q_s=(e^{cb(s-v)}-1)/b$, $q=q_u$, $R(s)=1-b(1+s/2)$. For every $s$ between $u,v$,
$$
 13/20\le R(s)\le29/20,\quad
 |q_s|\le(7/20)|s-v|,\quad
 0\le q/c-w\le b|q||w| . \tag{3}
$$
Indeed $|cb(s-v)|\le13/40$, $e^{13/40}<7/5$ and $0\le e^t-1-t\le |t||e^t-1|$ by integration. For $s\le v$, $|q_s|\le|s-v|/4$.

## 4. An exact energy identity

Here and through Section 5, keep $0<b\le3/20$. Set
$$
 Y=y-1,\quad G=Y+C,\quad T=uY+C v,\quad
 B=G+K u,\quad r=D-x-bB .
$$
In particular $T\ge0$ with equality exactly at $u=v=0$. For a function of $(u,v)$, evaluation at $(s,v)$ replaces $y$ by $e^s$ and $q$ by $q_s$. Define
$$
 \begin{aligned}
 F(u,v)&=D[G-bB/2+R(u)dq],\\
 W(u,v)&=\int_v^u F(s,v)\,ds+
 \int_0^v [F(t,t)+d(t)R(t)B(t,t)+K(t)C(t)/c]\,dt,\\
 \mathcal E&=r^2/(2b)+W(u,v).
 \end{aligned}
$$
In the diagonal integral $d(t)=\beta e^t$, $K(t)=(1-\beta+d(t))/2$ and $C(t)=d(t)-\beta$. This defines a smooth function for every fixed parameter choice. We require no lower bound on $\mathcal E$ outside $\Omega$.

The exact dissipation is
$$
 -\mathcal E'/b=\frac{r^2}{2b}+G^2+KT-\frac b2B^2
 -K C(q/c-w)-d q\int_v^u L(s,v)\,ds, \tag{4}
$$
where
$$
 L(s,v)=3D/2-2+b(1+s/2)e^s
 +R(s)[(d+D)q_s-D c e^{cb(s-v)}]. \tag{5}
$$
For verification, $B_u=y+K,\ B_v=d(1+u/2)$, $u'=-(r+bB)/D$, $v'=bq$ and
$$
 r'=b[G-bB+R(u)dq-r-Ku'].
$$
Using $W_u=F$ in the energy derivative yields
$$
 -\mathcal E'/b=r^2/(2b)+BG-bB^2/2+q[dR(u)B-W_v].
$$
On the diagonal $W_v(v,v)=dR(v)B(v,v)+KC/c$. For the difference off the diagonal, $F_v-\partial_u(dR(u)B)=dL(u,v)$ follows by $D_v=d_v=d$ and $q_v=-c e^{cbw}$. Integrating from $v$ to $u$ gives (4) since $uG=T+Cw$.

## 5. A strict sign on every compact limit set

The first cost in (4) satisfies
$$
 \frac b2 B^2\le 3bG^2+\frac35 b K^2 u^2
 \le \frac9{20} G^2+
 \begin{cases} (3/50)KT & u>0,\\ (21/50)KT & u\le0 .
 \end{cases} \tag{6}
$$
Use $(A+B)^2\le6A^2+(6/5)B^2$ and (2).

For the last two costs use
$$
 I=KC(q/c-w)+d q\int_v^u L(s,v)\,ds.
$$
Because $q$ has the sign of $w$, an upper bound on the integrand gives an upper bound on the product for either orientation. By (3), replacing $KC(q/c-w)$ by $d q\int_v^u bK C_+/d\,ds$ can only increase $I$. But
$$
 3D/2-2+bK C_+/d\le -1/20+(3/20)(13/20)(3/8)<0. \tag{7}
$$
Discard the nonpositive term $-R(s)D c e^{cb(s-v)}$ in (5). Split the resulting upper bound as $I\le I_0+I_1$, with
$$
 \begin{aligned}
 I_0 &=d q\int_v^u [3D/2-2+bK C_+/d+b(1+s/2)e^s]\,ds,\\
 I_1 &=d(d+D)q\int_v^u R(s)q_s\,ds .
 \end{aligned}
$$

### 5.1. The term with $e^s$

If $y\ge3$, then $y>z$, $G\ge y-3/2\ge y/2$ and $d w\le(4/5)u$. Indeed this last estimate is immediate for $v\ge0$. For $v<0$ use $d\le1/2$, $d|v|\le1/(2e)$ and $u\ge\log3>1$. Now $b(1+s/2)\le7/20$ by (2). By (3) and (7), since $\log y\le y/2$,
$$
 I_0\le (7/20)^2 d w(y-z)\le \tfrac15 G^2. \tag{8}
$$

Suppose $y\le3$ and $z\le1$. Then $C_+=0$, $D\le1$ and $b(1+s/2)\le6/25$ by $\log 3<6/5$. The average of $e^s$ on the interval between $u$ and $v$ is
$$
 \int_0^1 y^t z^{1-t}\,dt\le\int_0^1 3^t\,dt=2/\log3<2 .
$$
Therefore the average integrand of $I_0$ is at most $-1/2+12/25<0$, giving $I_0\le0$. This also holds at $u=v$ by zero length.

Suppose $y\le3$ and $z>1$. For $u>v$ we have $w(y-z)\le uY$ and $d\le2K$, so
$$
 I_0\le (6/25)(7/20)d w(y-z)\le (17/100)KT. \tag{9}
$$
For $u\le v$, $s\le v\le\log(8/5)<1/2$ and $b(1+s/2)\le3/16$. We claim
$$
 \beta|w|(z-y)\le (16/5)T. \tag{10}
$$
If $u\ge0$, use $|w|\le v$ and $z-y\le z-1$. If $-1\le u<0$, the exponential is $8/5$-Lipschitz on $[u,v]$ and $\beta(u^2+v^2)\le T$ by $1-e^u\ge|u|/2$ and $\beta\le1/2$. Apply $w^2\le2(u^2+v^2)$. If $u<-1$, $|w|\le3|u|/2$, $z-y\le8/5$ and $T\ge |u|/2$. This proves (10). Consequently, by $z\le8/5$ and $K\ge1/2$,
$$
 I_0\le (3/16)(1/4)d|w|(z-y)\le (12/25)KT. \tag{11}
$$

### 5.2. The term with $q_s$

When $u\le v$ the integral of $R(s)q_s$ from $v$ to $u$ is nonnegative and $q\le0$, so $I_1\le0$. For $u>v$, integrate the bound $|q_s|\le(7/20)(s-v)$. Since $d+D\le(21/13)D$,
$$
 I_1\le K\,(29/20)(21/13)(7/20)^2 d w^3. \tag{12}
$$
For $t\ge0$, $e^t-1\ge(5/4)t^2$, by keeping the linear, quadratic and cubic terms and using $t+t^3/6\ge(3/4)t^2$. Thus $u_+^3\le(4/5)uY$ and $d v_-^3\le(4/5)Cv$ for $u_+=\max(u,0)$, $v_-=\max(-v,0)$.

* If $u\le0$, then $w\le v_-$ and $d w^3\le(4/5)T$.
* If $u>0$ and $v\ge0$, then $w\le u$ and the same estimate holds since $d\le1$.
* If $u>0$ and $v<0$, then $d\le1/2$. Convexity with weights $2/5$ and $3/5$ yields
$$
 d w^3\le (25/4)d u^3+(25/9)d v_-^3
 \le (5/2)uY+(20/9)Cv\le (5/2)T .
$$

Hence $I_1\le(23/100)KT$ for $u\le0$ and $I_1\le(18/25)KT$ for $u>0$ whenever $u>v$.

### 5.3. Combining the estimates

For $u\le v$ the total cost in units of $KT$ is at most $21/50+12/25=9/10$. For $u>v$ with $u\le0$ it is at most $21/50+23/100$. For $u>v$ with $u>0$ it is at most $3/50+17/100+18/25=19/20$. The cost in units of $G^2$ never exceeds $9/20+1/5=13/20$. This accounting uses inequalities valid even when either quantity vanishes. We obtain
$$
 \boxed{\displaystyle -\mathcal E'/b\ge r^2/(2b)+(7/20)G^2+(1/20)KT.} \tag{13}
$$
At a minimum of $\mathcal E$ on $\Omega$ the derivative vanishes. Thus $u=v=0$ and $r=0$, forcing $x=y=z=1$. This proves the small-rate part.

## 6. The complementary rates

Here are the details so that the result for all $b$ does not depend on a large computer-assisted bound.

### 6.1. When $3/20\le b<1$

Now $0<\gamma\le b/4<1$. With $\ell(t)=t-1-\log t$, put
$$
 \begin{aligned}
 H(y)&=\gamma y^{\gamma-1},\qquad
 E_0=\ell(y^\gamma)/\gamma+
 \frac{\beta}{\gamma}\int_1^{z^\gamma}
 \frac{t^{1/\gamma}-1}{1-\beta+\beta t^{1/\gamma}}\,dt,\\
 E&=E_0+\frac{\ell(x)}b
 \begin{cases}H(y)&x<1,\\ \gamma&x\ge1.\end{cases}
 \end{aligned}
$$
The energy is $C^1$ at $x=1$ because $\ell(1)=\ell'(1)=0$. Write
$$
 X=1-x,\quad Q_x=X^2/x,\quad \Delta=1-D,\quad
 A=\Delta(1-z^\gamma)\ge0,\quad J=1-y^\gamma+H(y)(y-D).
$$
Differentiating gives $D E_0'=X(1-y^\gamma)-A$ and
$D(\ell(x)/b)'=X(y-D)-2D Q_x$. Thus for $x<1$,
$$
 D E'=-A+XJ-2D H(y)Q_x+(x-D)y H'(y)\ell(x)/b. \tag{14}
$$
If $D\le x<1$, then $z\le D$ and the tangent to $t^\gamma$ at $y$ gives
$J\le 1-z^\gamma+H(y)(z-D)\le 1-z^\gamma$. Hence $XJ\le A$, and the term with $H'$ is nonpositive. We have $E'<0$.

If $x<1$ and $x<D$, the same tangent evaluated at one gives $J\le H(y)\Delta$. Use $X\Delta-DQ_x=-X(D-x)/x$ to get
$$
 D E'/H(y)\le -A/H(y)-D Q_x+
 (D-x)[(1-\gamma)\ell(x)/b-X/x].
$$
For $0<x<1$, $-\log x\le (1-x)/\sqrt{x}$ follows from $2\sinh(t/2)\ge t$ at $t=-\log x$. Hence
$$
 (1-\gamma)x\ell(x)/X\le\sqrt{x}-x\le(3/20)(2-x)\le b(1+X).
$$
The middle gap is $[(17\sqrt{x}-10)^2+2]/340$. The square bracket in the estimate for $D E'/H(y)$ is therefore at most $Q_x$. This leaves at most $-A/H(y)-xQ_x<0$.

Finally suppose $x\ge1$, and set $Z=x-1$. Concavity at one yields
$$
 D E'\le -A+\gamma Z(D-1)-2\gamma D Q_x .
$$
If $D\le1$ this is strictly negative for $x>1$. If $D>1$, let $h_1=1-1/D$. Since $z\ge D$, $z^\gamma-1\ge\gamma\log D\ge\gamma h_1$ and $A/D\ge\gamma h_1^2$. The inequality $h_1 Z-h_1^2\le Q_x$ follows from
$$
 (1+Z)(Q_x-h_1Z+h_1^2)=(1-h_1)(Z^2-h_1 Z+h_1^2)+h_1^3\ge0 .
$$
Again $E'<0$ if $x>1$. Thus $E$ is nonincreasing and bounded below on the compact orbit closure. It is constant on $\Omega$, where equality requires $x=1$ and then $A=0$, giving $z=1$. On an entire trajectory there, (1) forces $y=1$.

### 6.2. When $b\ge1$

Along a bounded entire trajectory in $\Omega$ let $f(t)=\int_0^\infty b e^{-bs}y(t-s)\,ds$. Then $f'=b(y-f)$ and $S'=b(2-S)+b(b-1)y$. Boundedness throughout the past gives $S=2+(b-1)f$, so
$$
 x-1=-b(y-1)+(b-1)(f-1).
$$
Let $M=\max_\Omega |y-1|$. Both $|f-1|$ and $|z-1|$ are at most $M$, the latter by $y=z$ at extrema of $z$. At a point attaining $M>0$, $u'=0$, hence $x=D$. It follows that $bM\le (b-1+\beta)M$, impossible since $\beta<1$. Thus $y=1$ throughout $\Omega$, and $z=x=1$ follows. This completes the proof.

## 7. Scope and checks

This is a written argument for the autonomous ODE. It does not settle unrestricted stability, extend to the full growth-fragmentation equation or assert a clinical result. The [verification notes](VERIFICATION.md) distinguish the analytic arguments from the exact algebra and coefficient checks. No Lean formalization of this theorem is claimed.
