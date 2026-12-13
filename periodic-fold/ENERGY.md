# Global asymptotic stability through gamma 1/131328

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematics with OpenAI Codex (GPT-6)

We consider the positive autonomous limiting ODE of [Pierre Gabriel](https://doi.org/10.3934/mbe.2015.12.789) on the parameter line through [Taprooted's periodic example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). For $p=0$ the equations are
$$
 \dot V=\lambda-\delta V-\frac{\tau V W^{1/\gamma}Q}{1+\omega M_p Q},
 \qquad
 \dot W=\gamma W\left(\frac{\tau V}{1+\omega M_p Q}-\mu W\right),
 \qquad
 \dot Q=\mu Q(W-1).
$$

**Theorem.** Fix $\lambda=\mu=M_p=1$, $\delta=1/16384$, $\tau=1/8192$, $\omega=512$ and $p=0$. For
$$
 \boxed{0<\gamma\le 1/131328}
$$
the positive equilibrium is Lyapunov stable and every positive solution exists globally forward and converges to it.

This doubles the sufficient upper endpoint in the [earlier proof on this line](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/witness-line/STABILITY.md). We reuse its coordinates, comparison with a hyperbolic tangent and energy construction, taking $\kappa=\ell$. The new estimates retain the negative quadratic contribution in the forward integral. For negative $v$ we exploit the factor $e^v$, avoiding any quantitative lower bound on either logarithm. The derivative now vanishes on a line, so invariance is needed at the end. No transition value or result off this parameter line is claimed.

All finite decimals are exact rationals. [energy.py](energy.py) checks the algebra and numerical inequalities, including the polynomial certificates detailed in Section 6.

## 1. Coordinates, compactness and local stability

Solving the stationary equations gives the unique positive equilibrium
$$
 (V_\ast,W_\ast,Q_\ast)=(4202496/257,1,1/514).
$$
Write
$$
 a=\delta=1/16384,\quad b=Q_\ast/V_\ast=1/8404992,\quad \ell=a/b=513,
 \quad c=\gamma/b\in(0,64],\quad
 \beta=512Q_\ast /(1+512Q_\ast)=256/513,\quad \alpha=1-\beta .
$$
Set $x=V/V_\ast$, $z=Q/Q_\ast$, $y=zW^{1/\gamma}$, $u=\log y$, $v=\log z$, $d=\beta z$, $C=d-\beta$, $D=1+C=\alpha+d$, $P=x/D$ and $S=x+by$. The inverse uses $W=(y/z)^\gamma$. Direct substitution yields
$$
 \begin{aligned}
 x'&=a+b-ax-byP, & u'&=P-1, & v'&=e^{\gamma(u-v)}-1,\\
 S'&=a+b-ax-by, &&& (z^\gamma)'&=\gamma(y^\gamma-z^\gamma).
 \end{aligned} \tag{1}
$$

From $S'\le a+b-aS$ both $x,y$ are bounded above, and the last equation bounds $z$ above. Since $D>1/2$, the linear equation for $x$ bounds it away from zero. Also $u',v'\ge-1$, giving forward continuation. While $y\le1/4$ we have $x'\ge a+b-(a+b/2)x$, and $v'\le2^{-\gamma}-1<0$ whenever $z\ge1/2$. If such an excursion lasts long enough, the two comparisons give $x\ge1$ and $z\le1/2$, within a time uniform over excursions of this solution. Both bounds persist until exit. Then $u'\ge0$. Integrating $u'\ge-1$ up to this time from entry or initial time bounds $y$ away from zero, and the equation for $z^\gamma$ does the same for $z$.

The omega-limit set $\Omega$ of each positive solution is therefore compact in the positive region. An entire trajectory in $\Omega$ passes through each point there, by subsequential limits of time translates on bounded intervals using bounded velocities and the integral equations. At $(x,u,v)=(1,0,0)$ the characteristic polynomial has successive coefficients
$$
 1,\qquad A_1=a+b+\gamma,\qquad A_2=(a+b)\gamma+b+\beta\gamma,
 \qquad A_3=\gamma(b+a\beta).
$$
All are positive and $A_1 A_2-A_3=A_1(a+b)\gamma+(a+b)b+b\beta\gamma+\beta\gamma^2>0$. The cubic Hurwitz criterion and linearization give local asymptotic stability. If $\Omega$ contains this equilibrium, the solution enters a locally attracting neighborhood and therefore converges.

## 2. Upper bounds on the limit set

At a maximum of $S$ on $\Omega$, (1) gives $S\le X=1+1/\ell=2\alpha$. Throughout $\Omega$ this implies $y\le X/b<e^{16}$ and $u<16$. At a maximum $v_m$ of $v$ one has $u=v_m$, so $v\le16$. Let $\nu=\log(257/256)<.004$. Then
$$
 u'\le X/D-1=-\tanh((v-\nu)/2).
$$
If $v_m>\nu$, follow an entire trajectory backwards from a maximizer at time zero until $v=\nu$, or indefinitely if there is no such time. While $v>\nu$, $u$ decreases in forward time, so $u\ge v_m\ge v$ there and $v$ increases weakly. In the unbounded case $v$ tends to $\nu$ in the past, since any larger limit contradicts boundedness of $u$.

Let $J(t)=\int_0^t\tanh(s/2)\,ds$. Since $e^{16\gamma}<1.001$, on this interval $v'\le1.001\gamma u$. Thus $J(v-\nu)+1.001\gamma u^2/2$ is nonincreasing and $J(v_m-\nu)\le1.001\gamma\,16^2/2$. For $0\le s\le.064$ one has $\tanh(s/2)\ge s/2-s^3/24\ge.49s$ by integrating $1-\tanh^2 r\ge1-r^2$. Consequently $J(.064)\ge.245(.064)^2>1.001\cdot 64b\cdot16^2/2$. This proves, including the case $v_m\le\nu$,
$$
 v<.068,\qquad C_+=\max(C,0)\le.036,\qquad d\le.536,\qquad D\le1.036. \tag{2}
$$

## 3. Energy identity

Use the quantities
$$
 \begin{aligned}
 Y&=y-1, &w&=u-v, &q_s&=(e^{\gamma(s-v)}-1)/b, & q&=q_u,\\
 K&=\ell D, &G&=Y+\ell C, &B&=G+Ku, &T&=uY+\ell Cv,\\
 R(s)&=1-a(1+s), &r&=D-x-bB, & F&=D[G+dR(u)q].
 \end{aligned}
$$
Here $T\ge0$ and $R(s)\ge.998$ between $u$ and $v$. For $B,F$ a subscript $s$ means evaluation at $(s,v)$. Define
$$
 \begin{aligned}
 \Psi(u,v)&=\int_v^u F_s\,ds+
 \int_0^v [F(t,t)+d(t)R(t)B(t,t)+\ell K(t)C(t)/c]\,dt,\\
 \mathcal E&=r^2/(2b)+\Psi(u,v),
 \end{aligned}
$$
where $d(t),K(t),C(t)$ use log coordinate $t$. From (1),
$$
 Du'=-(r+bB),\qquad r'=b[G+dR(u)q],\qquad v'=bq .
$$
Indeed $B'=(y+K)u'+\ell d(1+u)v'$ and $Ku'=\ell(x-D)$. Also
$$
 \Psi_u=F,\qquad
 \Psi_v=dR(u)B+\ell KC/c+d\int_v^u L(s,v)\,ds,
$$
where $dL=\partial_v F_s-\partial_s(dR(s)B_s)$. Expanding, using $e^{\gamma(s-v)}=1+bq_s$, gives
$$
 \begin{aligned}
 L&=L_0+R(s)[(d+D-D\gamma)q_s-Dc],\\
 L_0&=-1+\ell C+a[(2+s)e^s+\ell C-1+\ell D(1+2s)].
 \end{aligned} \tag{3}
$$
Since $BG=G^2+KT+\ell KCw$, differentiation yields
$$
 -\mathcal E'/b=G^2+KT-\ell KC(q/c-w)-dq\int_v^u L\,ds. \tag{4}
$$

The last two subtracted quantities together are bounded above by
$$
 I=dq\int_v^u(L+\xi)\,ds,\qquad
 \xi=aK C_+/d\le.003 .
$$
Indeed $0\le q/c-w\le b|q||w|$ by integrating $e^t-1$ between zero and $\gamma w$, and $qw=|q||w|$. For positive $C$ use $d\ge\beta$ in the bound for $\xi$. Either orientation permits pointwise upper bounds on $L+\xi$.

The estimates from (3) used below are
$$
 L_0\le\ell C_+ +.0012 e^s,\qquad L_0\le0\quad\text{when }s\le v\le0. \tag{5}
$$
Indeed $a(2+s)\le18a<.0011$. With the term $\ell C$ outside the brackets removed, the remaining terms other than $a(2+s)e^s$ are bounded by $-1+a\ell[.036+1.036(1+2s_+)]$. This is negative through $s=12$ and less than $.08$ through $s=16$, absorbed by $.0001e^s$ when $s>12$. For $s\le v\le0$ use $-1+a(2+\ell)<0$ directly.

## 4. Reversed integral

Suppose $u\le v$. For $v\le0$, (3) and (5) give $I\le0$. For $v>0$ we have
$$
 L+\xi\le19-.998c-.74c\min(v-s,1/\gamma). \tag{6}
$$
In fact $\ell C_++\xi+.0012e^s<19$ since $s\le v<.068$. Use $1-e^{-t}\ge\min(t,1)/2$ for $t\ge0$ and $R(s)(d+D-D\gamma)\ge.998(\beta+1-64b)>1.48$.

As $|q|\le c|w|$, for $u\ge-1$ we can use $T\ge u^2/2+256v^2$, hence $w^2\le(2+1/256)T$. The first estimate uses $1-e^{-t}\ge t/(1+t)$ for $0\le t\le1$ and $e^t-1\ge t$ for $t\ge0$. Using the positive part of $19-.998c$ in (6) and completing the square gives
$$
 I\le .536\cdot2.01\cdot19^2 T/(4\cdot.998)\le .19KT .
$$
For $u<-1$ we have $|w|\le1.068|u|\le2.136 T$. The positive part of (6) has area at most $19^2/(2\cdot.74c)$, since $19/(.74c)<1/\gamma$. Thus $I\le .536\cdot2.136\cdot19^2 T/(2\cdot.74)\le.55KT$.

## 5. Forward integral

Suppose $u>v$. The $.0012e^s$ term in (5) contributes at most $.006KT$. To see this, put $t=\max(-v,0)$ and $\rho=.999$. For $v\le s\le u$ we have
$$
 q_s\le1.001 e^{\gamma t}c(s-v),\qquad (d/D)e^{\gamma t}\le e^{-\rho t}.
$$
Use $e^h-1\le he^h$ for $h\ge0$, $u\le16$, $e^{16\gamma}<1.001$, $\gamma<.001$ and $d/D\le e^{-t}$, the last by $\beta<\alpha$ when $v<0$. Then
$$
 e^{-\rho t}w(y-z)\le40T. \tag{7}
$$
For $v\ge0$ use $w\le u$ and $y-z\le Y$. For $u\le0$ use $w\le t$, $y-z\le1-z$ and $\ell Cv=256t(1-e^{-t})$. In the remaining case $v<0<u$, use $y-z\le wy$, $w^2\le2(u^2+t^2)$ and $u^2 y\le(1+u)uY\le17uY$. Here
$$
 t^2e^{-\rho t}\le t(1-e^{-t}),\qquad
 t^3e^{-\rho t}\le t(1-e^{-t}),\qquad
 t^2 e^{-\rho t}\le1 . \tag{8}
$$
Indeed $1-e^{-t}\ge t e^{-t/2}$ by the hyperbolic sine inequality and $te^{-.499t}\le1$ by maximization. When $u\le1$ use $y\le3$ on the $t^2$ term, and when $u>1$ use $y\le2uY$. This proves (7). The asserted cost follows from $.0012\cdot1.001\cdot64\cdot40/\ell<.006$.

Write $I_0=I-.0012dq(y-z)$ for the remaining cost.

### 5.1. Nonnegative v

Here $R(s)\le1$, $q\ge cw$ and $q_s\le1.001c(s-v)$. In (3) bound the factor $d+D-D\gamma$ above by $d+D$, and use $q\ge cw$ in the negative term from $-R(s)Dc$. Integrating $s-v$ gives $w^2/2$, so
$$
 I_0\le d w^2\left[
 c^2\left(\frac{1.001^2}{2}(d+D)w-.998D\right)
 +1.001c(\ell C+\xi)\right]. \tag{9}
$$
Replace the isolated $c$ in the positive last term by $32+c^2/128$, valid by $(64-c)^2\ge0$. This makes the expression affine in $c^2$. At its lower endpoint $c^2=0$ it is bounded by $.536\cdot1.001\cdot32\cdot19w^2\le.98 KT$ since $uY\ge w^2$.

For the other endpoint $c^2=64^2$, split $[0,.068]$ into eight equal intervals $[l,h]$ with $l=17i/2000$, $h=17(i+1)/2000$, $0\le i\le7$. Define
$$
 \begin{aligned}
 D_l&=1+\beta l,& d_h&=\beta(1+h+.52h^2),&
 D_h&=\alpha+d_h,& H_h&=\ell(d_h-\beta)+.003,\\
 E_8(w)&=\sum_{j=0}^8 w^j/j!,& Z&=(1+l)E_8(w)-1 .
 \end{aligned}
$$
We have $D_l\le D\le D_h$, $d\le d_h$, $\ell C+\xi\le H_h$ and $Y\ge Z\ge0$, using $e^h\le1+h+h^2/[2(1-h/3)]$. In the other direction $\ell C=256(e^v-1)\ge256l$, so
$$
 N=\ell D_l[(w+l)Z+256l^2]+(Z+256l)^2\le KT+G^2 .
$$
If the bracket in (9) at this endpoint is negative the bound is immediate. Otherwise replace $d$ outside it by $d_h$ and bound the bracket above. In each interval the polynomial inequality checked in Section 6 is
$$
 d_h w^2\left[64^2\left(\frac{1.001^2}{2}(d_h+D_h)w-.998D_l\right)
 +64\cdot1.001 H_h\right]\le .98 N
 \qquad(w\ge0). \tag{10}
$$
Thus $I_0\le.98(KT+G^2)$ at both endpoints and throughout.

### 5.2. Negative v

Now $t=-v>0$, $\xi=C_+=0$, $d=\beta e^{-t}$, $d/D\le\beta$ and $R(s)\le1+at$. The positive cubic part uses $q_s\le1.001e^{\gamma t}c(s-v)$ and $q\le1.001 e^{\gamma t}cw$. The negative quadratic part uses $q\ge cw$. Since $(d/D)(d+D)=d(1+d/D)\le\beta(1+\beta)e^{-t}$,
$$
 \begin{aligned}
 I_0/(Dc^2)&\le
 e^{-t}\left[\frac{1.001^2}{2}\beta(1+\beta)(1+at)e^{2\gamma t}w^3
 -.998\beta w^2\right]\\
 &\le e^{-\rho t}(.376w^3-.498w^2+.0005t w^2).
 \end{aligned} \tag{11}
$$
Here $a+2\gamma<.001$ and $e^{-.001t}\ge1-.001t$.

Set $U=\max(u,0)$ and $f(s)=.376s^3-.498s^2$. For $u\ge0$ expand $w=U+t$, discard $-.498t^2$, and use $Ut^2\le U^2t/10+5t^3/2$ by completing a square. For $u<0$ use $0<w<t$ and drop the negative term. In both cases
$$
 f(w)+.0005tw^2\le f(U)+(1.25U^2-.996U)t+3.3t^3 .
$$
The two scalar inequalities from Section 6, with $s\ge0$, are
$$
 s(.376s-.498)\le.104(E_8(s)-1),\qquad
 s(1.25s-.996)^2\le1.3(E_8(s)-1). \tag{12}
$$
Since $U(e^U-1)\le uY$, they give $f(U)\le.104uY$ and $(1.25U^2-.996U)^2\le1.3uY$. By Young's inequality the linear term in $t$ is at most $.015uY+1.3t^2/(4\cdot.015)$. Multiply by $e^{-\rho t}$ and use (8) to obtain
$$
 I_0/(Dc^2)\le .119uY+\left(\frac{1.3}{4\cdot.015}+3.3\right)t(1-e^{-t})
 \le .119T.
$$
Thus $I_0\le.951KT$ by $.119\cdot64^2/\ell<.951$.

## 6. Exact polynomial checks and conclusion

To verify (10) and (12) take each right side minus its left side as a polynomial $p$ of degree $n$ in one variable. For $j=0,\ldots,15$ form
$$
 (1+s)^n p\left(\frac j4+\frac{s}{4(1+s)}\right)
$$
and also form $p(4+s)$. Each has only nonnegative rational coefficients. In detail, if $p(j/4+r)=\sum_k a_k r^k$, the coefficient of $s^i$ after clearing denominators is $\sum_{k=0}^i a_k4^{-k}\binom{n-k}{i-k}$. These substitutions with $s\ge0$ cover the full nonnegative axis. The routine `positive` in [energy.py](energy.py) expands the shifted polynomial by the binomial theorem and checks all $8\cdot17\cdot17+2\cdot17\cdot9=2618$ coefficients. Run `python3 -B energy.py` with assertions enabled. The script also checks the identities and rational endpoint bounds, using the exponential series through degree 60 with a geometric tail bound where needed.

Combining the two orientations of the integral gives $I\le.986(G^2+KT)$. Equation (4) now yields
$$
 \boxed{-\mathcal E'/b\ge .014(G^2+KT).}
$$
Choose a minimizer of $\mathcal E$ on $\Omega$ and follow its trajectory in $\Omega$ forward. Since $\mathcal E$ cannot decrease below this minimum, it is constant along the whole forward trajectory. Hence $T=0$ there, forcing $u=v=0$ throughout. The equation $u'=x/D-1$ then gives $x=1$. This is the equilibrium, so Section 1 gives global attraction and Lyapunov stability for each fixed $\gamma$ in the stated interval.
