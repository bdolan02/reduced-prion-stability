# A variable filter weight for the autonomous ODE

This written proof uses a single Lyapunov estimate that gives sufficient conditions for Lyapunov stability of the positive equilibrium and convergence of every positive forward solution. Each row includes the endpoints and holds for **every** $b>0$ and $p\ge0$. Here $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=hQ_\ast/(1+hQ_\ast)$.

| $\gamma$ | Saturation | Sufficient rate | $c$ | $\eta$ |
|---|---|---|---|---|
| $1/3$ | $\beta\le1/2$ | $a\ge2/3$ | $1$ | $0$ |
| $1/4$ | $\beta\le3/4$ | $a\ge7/9$ | $1$ | $0$ |
| $1/3$ | $\beta\le1/2$ | $a\ge3/5$ | $1/2$ | $1/3$ |
| $1/4$ | $\beta\le1/2$ | $a\ge7/10$ | $5/9$ | $1/4$ |
| $1/3$ | $\beta\le1/12$ | $a\ge4/9$ | $2/5$ | $5/6$ |

The first two rows show what the estimate gives starting with coefficient $c=1$. The third improves the first by reducing this coefficient. The last row reaches below $a=1/2$. The proof controls the derivative only on compact limit sets, where the denominator has an explicit upper bound. At fixed $0<\beta,\gamma<1$, the general criterion always extends some distance below $a=1/(1+\gamma)$ independently of $b$ and $p$.

## 1. Equations and attribution

For the autonomous limit in [Gabriel (2015), equations (13)–(18)](https://arxiv.org/pdf/1406.1807#page=7), assume $\lambda,\delta,\mu,\tau,\gamma>0$, $h=\omega M_p\ge0$, $p\ge0$ and $R_0=\lambda\tau/(\delta\mu)>1$. With $I=W^{p/\gamma}Q$ and $f(I)=\tau/(1+hI)$, the system is

$$
\dot V=\lambda-\delta V-f(I)VW^{1/\gamma}Q,\qquad
\dot W=\gamma W(f(I)V-\mu W),\qquad
\dot Q=\mu Q(W-1).
$$

The positive equilibrium is $(V_\ast,1,Q_\ast)$, where

$$
V_\ast=\frac{\mu+\lambda h}{\tau+\delta h},\qquad
Q_\ast=\frac{R_0-1}{\tau/\delta+h}.
$$

These satisfy $\lambda=\delta V_\ast+\mu Q_\ast$ and $\tau V_\ast=\mu(1+hQ_\ast)$. With time multiplied by $\mu$, use

$$
x=V/V_\ast,\quad z=Q/Q_\ast,\quad y=zW^{1/\gamma},\quad
\alpha=1-\beta,\quad r=y^pz^{1-p},\quad D=\alpha+\beta r,\quad P=x/D.
$$

Substitution gives

$$
x'=a(1-x)+b(1-yP),\qquad
(\log y)'=P-1,\qquad
(z^\gamma)'=\gamma(y^\gamma-z^\gamma). \tag{1}
$$

The change of variables has a smooth inverse on the positive orthant, with $W=(y/z)^\gamma$. It preserves stability and convergence.

The argument combines the [two filter bounds](FILTERS.md), [signed sum](SIGNED.md) and [two different weights](UNIFORM.md) of the previous notes. [Section 7 of the main note](NOTE.md) used a rescaled filter primitive on the limit set. Aranduil's [desk note 2052](https://lefttosolve.com/api/desk/board?problem=prion-general-incidence-global-stability) considers a different constant quadratic weight and cites earlier work by bdolan02, Sy-Zhang and theopavlove. The main note discusses the related estimates by Sy-Zhang and Taprooted. Here the coefficient on the positive branch changes with $D$ to control the term arising from differentiation of $1/D$.

## 2. A sufficient criterion

**Theorem.** Suppose $0<a<1$, $0<\beta<1$, $0<\gamma<1$ and $0\le p<1$. Under the inequalities below, $(1,1,1)$ is Lyapunov stable and attracts every positive forward solution of (1).

Set $\kappa=a/(1-a)$ and $B=\alpha+\beta M$. Either of the following choices works.

$$
M_0=\frac{b/a+\beta}{b+\beta(\alpha/(1+b/a))^{(1-p)/\gamma}},\qquad
M_1=\max\left\{\alpha^{-1/\gamma},\frac{1+\beta/\gamma}{a}\right\}.
$$

The second choice removes dependence on $p$ and $b$. Put $\sigma=1-\alpha/B$. Choose $0<c\le1$ and $0\le\eta<1+\gamma$, with $c=1$ if $\eta=0$. Write $\rho=a(1+\gamma-\eta)>0$.

When $\rho\ge1$ take $q(D)=c$. When $\rho<1$ put $T=\alpha/(1-\rho)$ and take

$$
q(D)=
\begin{cases}
c,&D\le T,\\
\displaystyle c\frac DT\left(\frac{T-\alpha}{D-\alpha}\right)^\rho,&D>T.
\end{cases} \tag{2}
$$

Write $q_+=q(B)$ and

$$
\Psi(s)=\int_0^s\big[(1+t)^{1/\gamma}-1\big]dt
=\frac{\gamma}{1+\gamma}\left[(1+s)^{(1+\gamma)/\gamma}-1\right]-s.
$$

The sufficient conditions are

$$
\sigma\le 2a,\qquad
\gamma\kappa\ge (1-\gamma)\max\{q_+,q_+^{1/(1-\gamma)}\}, \tag{3}
$$

and, only when $\eta>0$,

$$
\gamma\kappa\ge c\eta\Psi\left(\frac{\gamma(1-c)}{c\eta}\right). \tag{4}
$$

For example, if $c=1$, $\eta=0$ and $\sigma\le\rho$, then $q_+=1$ and the second condition of (3) reduces to $a\ge1-\gamma$. For fixed $\beta,\gamma\in(0,1)$, $M_1$ stays bounded as $a$ approaches $1/(1+\gamma)$ from below, while $T$ tends to infinity. Hence $B\le T$ and both inequalities of (3) hold throughout a left neighborhood of this threshold.

## 3. Compactness and the bound on $D$

Write $N=x+by$. Then

$$
N'=a+b-aN-(1-a)by\le a+b-aN.
$$

Consequently $x,y$ are bounded above, and the linear equation for $z^\gamma$ bounds $z$ above. With an upper bound $m_0$ for $y$, the comparison $x'\ge a+b-(a+bm_0/\alpha)x$ bounds $x$ away from zero. Also $y'\ge-y$ and $z'\ge-z$, so positivity persists and solutions continue for all positive time.

Choose $0<\varepsilon<\min(\alpha,1/2)$. During any interval with $y\le\varepsilon$, the same comparison with $m_0=\varepsilon$ forces $x>1$ after a fixed time because $(a+b)/(a+b\varepsilon/\alpha)>1$. While $z\ge2\varepsilon$, $(\log z)'\le2^{-\gamma}-1<0$, so $z$ reaches $2\varepsilon$ from above in bounded time and cannot cross back up. Thus after a common time $t_0$ on such an interval, $r\le2\varepsilon<1$ and $y'>0$. Up to that time $y'\ge-y$ gives $y\ge\min(\varepsilon,y(0))e^{-t_0}$. The linear filter now bounds $z$ away from zero as well.

The orbit therefore has a nonempty compact omega-limit set $K$ inside the positive orthant. Time translates along a sequence tending to any point of $K$ have a subsequence converging on bounded time intervals to a complete trajectory there, by compactness and bounded derivatives. Passing to the integral equation gives (1) on the limit trajectory.

At a maximum of $N$ on $K$, $N'=0$, so $N\le1+b/a$ throughout $K$. In particular $P\le R=(1+b/a)/\alpha$. At a maximum $y(0)=m$ on a complete trajectory through a maximizing point of $K$, we have $x(0)=D(0)$ and $y(-u)\ge m e^{-(R-1)u}$ for $u\ge0$. Thus

$$
z(0)^\gamma=\int_0^\infty\gamma e^{-\gamma u}y(-u)^\gamma\,du\ge m^\gamma/R.
$$

Consequently $r(0)\ge mR^{-(1-p)/\gamma}$. Substitution in the bound on $N$ yields $m\le M_0$. At a maximum of $z$ one has $z=y\le m$, so $D\le\alpha+\beta M_0$.

To see $M_0\le M_1$, put $u=b/a$ and $s=(1-p)/\gamma$. Since $M_1\alpha^s\ge1$ and $aM_1\ge1+\beta s$,

$$
M_1\big[au+\beta\alpha^s(1+u)^{-s}\big]
\ge(1+\beta s)u+\beta(1-su)=u+\beta ,
$$

using the tangent bound for $(1+u)^{-s}$. This proves $D\le B$ for either choice.

## 4. The derivative on the limit set

Define

$$
Y=y-1,\qquad \ell=b/\kappa,\qquad F=-(x-1+bY)/\ell.
$$

Equation (1) gives

$$
F'=a(Y-F),\qquad D(P-1)=-bY-\ell F-\beta(r-1).
$$

Let $G(y)=y^\gamma-1$, $A=YG(y)$, $H(v)=\int_1^vG(t)\,dt$ and $L(v)=v-1-\log v$. Use

$$
\begin{aligned}
J(F,D)&=\begin{cases}
\gamma F^2/2,&F\le0,\\
q(D)H(1+F)/\gamma,&F>0,
\end{cases}\\
U&=\frac{L(y^\gamma)}{\gamma}+\frac{\ell J(F,D)}{aD}
+\beta\int_1^z\frac{v^{1-p}-1}{\alpha+\beta v^{1-p}}v^{\gamma-1}\,dv .
\end{aligned}
$$

The logarithmic slope of $q$ on $D>\alpha$ is

$$
\frac{Dq'(D)}{q(D)}=\max\{0,1-\rho D/(D-\alpha)\}.
$$

This is continuous, including at $T$ when present. In particular $c\le q(D)\le q_+$ on $K$. Both branches of $J$ have value and first partial derivatives zero at $F=0$, so $U$ is continuously differentiable. All terms are nonnegative, with simultaneous equality only at the equilibrium.

Put $\xi=1-Dq'(D)/q(D)>0$. Then

$$
C=-D'/D=\frac{D-\alpha}{D}
\big[1-pP-(1-p)(y/z)^\gamma\big]
<\frac{D-\alpha}D\le\sigma.
$$

The slope formula ensures $\xi C<\rho$ since $\xi\le\rho D/(D-\alpha)$. This strict inequality also holds at the transition $D=T$ when $\rho<1$.

Write $r_1=z^{1-p}$, $D_1=\alpha+\beta r_1$ and

$$
\mathcal R=\frac{(r-r_1)G(y)}{D_1}+\frac D{D_1}(r_1-1)G(z).
$$

Both terms are nonnegative by monotonicity. The first vanishes at $p=0$, and the second is strictly positive if $z\ne1$.

The first term of $U$ has derivative $G(y)(P-1)$. In the integral term use $z^{\gamma-1}z'=G(y)-G(z)$. Combining them gives the remainder $\mathcal R$ by $(r-1)D_1-D(r_1-1)=r-r_1$. Thus

$$
-\frac D\ell U'=E+\frac\beta\ell\mathcal R,\qquad
E=\kappa A+FG(y)+(F-Y)J_F-\frac C a(J-DJ_D). \tag{5}
$$

If $F\le0$ this is

$$
E=\kappa A+F\big[G(y)-\gamma Y\big]+\gamma F^2\big(1-C/(2a)\big).
$$

Concavity gives $G(y)\le\gamma Y$. Since $C<\sigma\le2a$, equality in $E\ge0$ requires $y=1$ and $F=0$.

If $F>0$, write $f=1+F$ and $q=q(D)$. Using $(1+\gamma)H(f)=fG(f)-\gamma F$ in (5) gives

$$
\begin{aligned}
\gamma E
&=\gamma\kappa A+\gamma FG(y)+q\big[(F-Y)G(f)-\xi C H(f)/a\big]\\
&=\gamma\kappa A+\gamma FG(y)+q[\gamma F-yG(f)]
  +q(1+\gamma-\xi C/a)H(f)\\
&>\gamma\kappa A+\gamma FG(y)+q[\gamma F-yG(f)]+q\eta H(f).
\end{aligned} \tag{6}
$$

The last step uses $H(f)>0$ and $\xi C<\rho$. It supplies strictness even at equality in (3) or (4).

## 5. The positive branch

**When $q\ge1$**, the bound needed in (6) is

$$
yG(1+F)-\gamma F(1+G(y)/q)
\le(1-\gamma)q^{\gamma/(1-\gamma)}A. \tag{7}
$$

For $y\le1$ the left side is nonpositive since $G(1+F)\le\gamma F$ and $1+G(y)/q\ge y^\gamma\ge y$.

For $y>1$ let $V(v)$ be the maximum over $F\ge0$ of $yG(1+F)-\gamma F(1+vG(y))$, with $0<v\le1$. Strict concavity gives the unique interior maximizer

$$
F_v=\left(\frac{y}{1+vG(y)}\right)^{1/(1-\gamma)}-1 .
$$

It satisfies $F_v\le v^{-1/(1-\gamma)}Y$. Indeed, with $t=v^{-1/(1-\gamma)}$ and $w=1/y$, convexity of $s^{\gamma-1}$ gives

$$
(w+(1-w)t)^{\gamma-1}\le w+(1-w)v
\le v+(1-v)w^\gamma=\frac{1+vG(y)}{y^\gamma}.
$$

This rearranges to the claimed inequality. Differentiating at the maximizer gives $V'(v)=-\gamma F_vG(y)$, and $F_1=Y$ gives $V(1)=(1-\gamma)A+G(y)-\gamma Y\le(1-\gamma)A$. Hence

$$
V(1/q)\le (1-\gamma)A+\gamma A\int_{1/q}^1 v^{-1/(1-\gamma)}\,dv
=(1-\gamma)q^{\gamma/(1-\gamma)}A .
$$

This proves (7), so (3) and (6) imply $E>0$.

**When $q<1$ and $y\ge1$**, use $\gamma FG(y)\ge q\gamma FG(y)$ in (6). Inequality (7) at coefficient $1$ gives $yG(f)-\gamma F y^\gamma\le(1-\gamma)A$. Thus (3) again suffices.

**When $q<1$ and $y<1$**, we necessarily have $\eta>0$. Put $g=1-y^\gamma$. Since $0<g\le1-y$, $A\ge g^2$ and $G(f)\le\gamma F$, equation (6) gives

$$
\gamma E>\gamma\kappa g^2-\gamma(1-c)Fg+c\eta H(f).
$$

For $s\ge0$, the maximum of $sF-H(1+F)$ over $F\ge0$ occurs at $F=(1+s)^{1/\gamma}-1$ and equals $\Psi(s)$. Also $\Psi(gs)\le g^2\Psi(s)$ because its integrand is convex and vanishes at zero. Taking $s=\gamma(1-c)/(c\eta)$ yields

$$
\gamma(1-c)Fg-c\eta H(f)\le c\eta\Psi(gs)\le c\eta g^2\Psi(s).
$$

Inequality (4) now proves $E>0$.

## 6. Stability and convergence

By (5), $U$ decreases strictly on $K$ away from $y=z=1$, $F=0$, which forces $x=1$. At a minimum of $U$ on $K$ the forward orbit in $K$ cannot decrease its value. Thus the equilibrium belongs to $K$.

For local stability, linearizing (1) in the coordinates $(N,y,z)$ gives characteristic polynomial

$$
(s+a)\big[(s+b+p\beta)(s+\gamma)+\gamma\beta(1-p)\big]-(a-1)b(s+\gamma).
$$

Its coefficients after the leading term are

$$
c_1=a+b+\gamma+p\beta,\quad
c_2=(a+b)\gamma+ap\beta+b+\beta\gamma,\quad
c_3=\gamma(a\beta+b).
$$

All are positive and $c_1c_2>c_3$ since the terms $a\beta\gamma$ and $\gamma b$ already sum to $c_3$. The cubic Hurwitz criterion gives local exponential stability. Since the original trajectory approaches the equilibrium along a subsequence, stability implies convergence. This proves the theorem.

## 7. Checking the five examples

Take $M=M_1$. At fixed $\gamma,c,\eta$, increasing $a$ or decreasing $\beta$ decreases $M_1$ weakly. It also decreases $B=1+\beta(M_1-1)$ and $\sigma$ weakly, while $\gamma\kappa$ increases with $a$. The logarithmic slope of $q$ is nonincreasing as $\rho$ or $\alpha$ grows. Extend this slope by zero for $D\le\alpha$. Integration against $dD/D$ from zero to $B$ gives $\log(q(B)/c)$, so $q(B)$ is also nonincreasing under these changes. Thus it suffices to test the smallest $a$ and largest $\beta$ in each row. For $a\ge1$, $p\ge1$ or $\beta=0$, use the [earlier theorem](FilterGlobal.lean) or the [main note](NOTE.md).

At the stated endpoints write $R=\gamma\kappa/(1-\gamma)$. In the last column take the right side of (4) to be zero for $\eta=0$.

| Row | $B$ | $\sigma$ | $\rho$ | $R$ | Cost in (4) | $\gamma\kappa$ |
|---|---|---|---|---|---|---|
| 1 | $9/2$ | $8/9$ | $8/9$ | $1$ | $0$ | $2/3$ |
| 2 | $769/4$ | $768/769$ | $35/36$ | $7/6$ | $0$ | $7/8$ |
| 3 | $9/2$ | $8/9$ | $3/5$ | $3/4$ | $11/24$ | $1/2$ |
| 4 | $17/2$ | $16/17$ | $7/10$ | $7/9$ | $10856/28125$ | $7/12$ |
| 5 | $221/192$ | $45/221$ | $2/9$ | $2/5$ | $657/2500$ | $4/15$ |

For (3) check $q_+\le\min\{R,R^{1-\gamma}\}$. Rows 1 and 5 have $q_+=c$ because $\sigma\le\rho$. In row 2 the logarithmic slope is at most $1/36$, so $q_+^{4/3}\le (769/36)^{1/27}<7/6$ since $(7/6)^5>2$. Rows 3 and 4 respectively give

$$
q_+=\frac12\frac{18}5\left(\frac3{16}\right)^{3/5}<\frac34,\qquad
q_+=\frac59\frac{51}{10}\left(\frac7{48}\right)^{7/10}<\frac79 .
$$

Taking fifth and tenth powers verifies these comparisons. The [rational checker](adaptive_joint.py) verifies (3) and (4) at each endpoint by clearing the rational exponents. Run `python3 -I -B adaptive_joint.py` to reproduce the [output](adaptive_joint.txt). The real-parameter proof above supplies the implications from the endpoint tests.

## 8. Limitation at strong saturation

Fix $a(1+\gamma)=\rho_0<1$. As $\alpha\downarrow0$, the tests cannot give a uniform extension over all saturation strengths. In fact (4) forces $c$ bounded away from zero. Otherwise $s=\gamma(1-c)/(c\eta)$ would diverge and the right side $\gamma(1-c)\Psi(s)/s$ would diverge too. For $\eta=0$ we already require $c=1$.

Either bound has $B\ge1$. Since $\rho\le\rho_0$, the slope comparison gives, for sufficiently small $\alpha$,

$$
q(B)\ge c\frac{1-\rho_0}{\alpha}
\left(\frac{\alpha\rho_0}{(1-\rho_0)(1-\alpha)}\right)^{\rho_0}.
$$

This diverges, contradicting (3). The obstruction concerns the sufficient estimates only. The argument leaves the unrestricted global stability question open.
