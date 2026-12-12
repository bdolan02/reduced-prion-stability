# Explicit bounds on the remaining box

This supplement makes both widths in the [compactness theorem](COMPACT.md) explicit. It uses the same positive autonomous equations and $R_0>1$. It gives conservative bounds in closed form, including two successive small quantities inside exponentials. The formulas can establish uniformity without producing a practical grid for a numerical proof.

**Theorem.** Fix $0<A<2/7$. Define $b_0=A/\Lambda(A)$ as in [SMALL_UNIFORM](SMALL_UNIFORM.md) and take $g,e$ from (2) and (5) below. They are positive and depend only on $A$. For $a\ge A$, global asymptotic stability holds unless all of
$$
 A\le a<2/7,\quad b_0<b<1,\quad
 e<\beta<1-e,\quad g<\gamma<1-p,\quad 0\le p<1-g
$$
hold. Here $a=\delta_{\rm original}/\mu$, $b=Q_\ast/V_\ast$ and $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. In the remaining box the omega-limit sets are contained in $[m_2,B]^3$ in normalized variables. This result leaves the interior and the limit of vanishing rate ratio open.

## 1. Making the slow-coordinate estimates explicit

Use [COMPACT, Sections 1–2](COMPACT.md) including its preliminary reductions and write
$$
 \Sigma=1+1/A,\quad B=\Sigma/b_0,\quad
 \delta=b_0/4,\quad \beta_0=\delta/B,\quad \nu=\beta_0\delta/4 .
$$
Choose the times, exponents and lower bound
$$
\begin{aligned}
 L&=\frac1A\log\frac{\Sigma+1}{\delta},&
 T&=\frac{\Sigma/A+(1+\nu)\log B+1}{\nu},&
 \gamma_1&=\frac{\delta}{2BT},\\
 R&=1+\delta/2,& p_0&=\frac{\delta}{4R(\Sigma T+\log R)},&
 \epsilon&=\min\{1/2,B^{-(1-p_0)/p_0}\},\qquad m=\epsilon\exp(-L).
\end{aligned}
$$
Indeed the comparison for $V=N-b\epsilon$ there gives $V\ge1+2\delta-(\Sigma+1)\exp(-At)$. For $t\ge L$ one even has $V>1+\delta$ because $b(1-\epsilon)/a>2\delta$ on the remaining range. Also $0<p_0<1$ and for $0\le p\le p_0$,
$$
 (1-p\Sigma T)R^{1-p}\ge R[1-p(\Sigma T+\log R)]\ge 1+\delta/4 .
$$
Thus the three boxes of [COMPACT](COMPACT.md) apply for $\gamma\le\gamma_1$. On them $m\le y,z,X,Y,D\le B$ with $X,Y$ the frozen equilibria. The same upper and lower bounds hold for $D(q,z)$ along each segment from $Y$ to $y$. For $x$ we use $0<x\le B$ and the separate lower bound $x\ge A/(1+B/m)$. Define
$$
 m_1=\min\{m,A/(1+B/m)\},\qquad u=m_1/B,\qquad
 c=A/B^2,\qquad c_0=c b_0^2/6 .
$$
Let $\xi=x-X$, $\zeta=y-Y$, $n=\xi+b\zeta$, $\rho^2=\xi^2+\zeta^2$. For the frozen energy $E$ of [COMPACT](COMPACT.md) take $\widetilde E=E+c n^2/2$. Its derivative at fixed $z$ is at most $-c(\xi^2+n^2)/2\le-c_0\rho^2$, since $n'=-n+(1-a)\xi$ and $b_0^2\rho^2\le3(\xi^2+n^2)$.

For use in the moving-coordinate calculation take
$$
 C=\frac1{u m_1}+\frac{2B/(b_0 u^2 m_1)+1/u^2}{m_1}
       +\frac{2c}{u},\qquad C_1=1+\frac1{b_0 u}.
 \tag{1}
$$
Indeed $0\le D_z(q,z)\le1/u$ on the relevant segments. Implicit differentiation gives $0\le X_z=bD_z(Y,z)/(aD_y(Y,z)+b)\le1/u$, $Y_z=-aX_z/b$, and $|(Y/X)_z|\le2/(b_0 u^2 m_1)$. Hence $|Y-z|\le C_1|z-1|$, using the segment to one in the applicable box. Direct differentiation gives
$$
 E_z=-X_z\log(x/X)-b\int_Y^y
 \left[(Y/X)_z D(q,z)+(Y/X)D_z(q,z)\right]\frac{dq}{q}.
$$
The lower endpoint contributes zero. The logarithm is bounded in absolute value by $|\xi|/m_1$. For the quadratic correction use $|n|\le2\rho$, $|n_z|=(1-a)X_z$. This proves $|\widetilde E_z|\le C\rho$.

The kernel $k_\gamma$ of [COMPACT](COMPACT.md) lies between $u$ and $1/u$ since $0\le\gamma\le1$ and $u\le y/z\le1/u$. In that derivative estimate absorb the mixed product with $\gamma u(z-1)^2/2$. It follows that
$$
 C_2=C/u+\frac{(C C_1+1)^2}{2u^3},\qquad
 g=\min\{1/2,\gamma_1,c_0/(2C_2)\} \tag{2}
$$
suffices. In fact the derivative of $\widetilde E+(z-1)^2/2$ is at most $-c_0\rho^2/2-\gamma u(z-1)^2/2$ when $0<\gamma\le g$.

## 2. A quantitative perturbation at the saturation endpoint

Now let $\gamma\ge g$, $d=1-p\ge\gamma$, $s=d/\gamma$. By [COMPACT, Section 3](COMPACT.md#3-small-saturation-and-the-remaining-state-bounds), set
$$
 T_1=\frac{\log(2B)}{1-2^{-g}},\qquad
 m'=\frac{\exp(-T_1-L)}4,\qquad
 m_2=\min\{m',A/(1+B/m')\},\qquad v=m_2/B .
$$
Thus $m_2\le x,y,z,D\le B$ on the relevant sets. Write $q=\log x$, $P=x/D$, $h=P-1$, $w=(y/z)^\gamma$, $j=w-1$, $l=h-j$, $\alpha=1-\beta$, $\sigma=\beta y^p z^d/D$. In particular
$$
 (\log P)'=q'-\sigma(p h+d j),\qquad
 (\log w)'=\gamma l,\qquad
 Q=(a+b)/x-a-b w^s,\quad
 \Delta=q'-Q=-\frac{\alpha b w^s}{\beta x}(x-1-h).
$$

Use the boundary energy in [COMPACT, Section 4](COMPACT.md#4-an-energy-at-the-auxiliary-boundary) with $Q$ substituted for $q'$ inside its formula. Call this $\mathcal E_0$. Use the same $w_\ast(x)$ and $\Phi(x,w)$ as there. Since $x<(a+b)/a$ on the limit set, define the positive divided difference
$$
 K=\frac{\Phi(x,w)-\Phi(x,w_\ast(x))}{b(w^s-w_\ast(x)^s)}
$$
by continuity at equality. Differentiating $Q$ gives $Q'=-(a+b)q'/x-b(w^s)'$. Thus
$$
 \mathcal E_0'=-p h^2-d j^2-K Q^2
 +(l-KQ)\Delta+(1-\sigma)h(p l+j). \tag{3}
$$
In particular the final term is required because $D$ now has a constant part. For $\theta>0$ add $-\theta h\log w$ to the energy. Its derivative contributes
$$
 -\theta\gamma l(l+j)-\theta P\log w[Q+\Delta-\sigma(p l+j)] .
$$

For uniform estimates put
$$
\begin{aligned}
 K_-&=vg,& K_+&=\frac{1+2/(g m_2 v)}{b_0 v},&
 T_2&=v^{-2},\\
 C_\Delta&=\frac{2+(B/A)(1+1/(g v))}{m_2 v},&
 N^2&=l^2+j^2+Q^2 .
\end{aligned}
$$
We have $v\le w^s\le1/v$. At each extremum of $x$, $w_\ast(x)^s=y/D$ by $x'=0$. Monotonicity of $w_\ast$ gives $v\le w_\ast(x)^s\le1/v$ throughout. Hence $v\le t^{s-1}\le1/v$ and $v\le t\le1/v$ between $w$ and $w_\ast$ or one. The mean value theorem gives $K_-\le K\le K_+$ and $P|\log w|\le T_2|j|$. Also $|w^s-1|\le |j|/(gv)$. From $x-1=-x[Q+b(w^s-1)]/(a+b)$ we get $|\Delta|\le(\alpha/\beta) C_\Delta N$. Finally $1-\sigma=\alpha/D\le\alpha/m_2$ and $|h(p l+j)|\le2N^2$.

Put
$$
 C_3=\frac{(1+T_2)^2}{2g}+\frac32 T_2,\qquad
 \theta=\frac{vg}{2C_3},\qquad c_\ast=\theta g/2 . \tag{4}
$$
The adverse correction terms independent of $\Delta$ are bounded by
$$
 \theta[(1+T_2)|lj|+T_2|Qj|+T_2j^2]
 \le\theta[g l^2/2+C_3(j^2+Q^2)] .
$$
As $d\ge g$, $K\ge vg$ and $\theta g\le vg$, (3) yields
$$
 (\mathcal E_0-\theta h\log w)'
 \le [-c_\ast+(\alpha/\beta)C_4]N^2,\qquad
 C_4=C_\Delta(1+K_++\theta T_2)+2/m_2 .
$$
It therefore suffices to use
$$
 e=\min\{b_0g/2,\ c_\ast/(2C_4+c_\ast)\}. \tag{5}
$$
For $\beta\ge1-e$ the square bracket is at most $-c_\ast/2$. At $N=0$ we have $Q=h=j=0$, and hence $x=1$, $D=1$ and $y=z=1$. For $\beta\le e$ use the [small-saturation comparison](COMPACT.md#3-small-saturation-and-the-remaining-state-bounds). For all these arguments a minimum on the compact limit set and local stability imply convergence, as in [COMPACT](COMPACT.md).

These are analytical estimates. The [rational substitutions](effective.py) and [output](effective.txt) check the perturbed identity and scalar comparisons. The full theorem has no Lean verification.
