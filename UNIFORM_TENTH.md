# Global stability for $\delta/\mu\ge 1/10$ at every positive coupling

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematics with OpenAI Codex (GPT-6)

**Theorem.** Consider the [autonomous limiting equations](NOTE.md#1-statement-and-normalization) of [Pierre Gabriel (2015), equations (13)–(18)](https://arxiv.org/pdf/1406.1807#page=7) with $R_0>1$. Put $a=\delta/\mu$ and $b=Q_\ast/V_\ast$. If

$$
 \boxed{a\ge\frac{1}{10}},
$$

the endemic equilibrium is Lyapunov stable and attracts every positive solution. This holds for every $p\ge0$, $\gamma>0$, $b>0$ and admissible saturation, including equality in the rate bound. In particular there is no nonconstant positive periodic orbit in this range.

The [ratio-20 theorem](RATIO_TWENTY.md) required $b\ge a/20$. We remove that condition. For example, at $a=1/10$ this covers the entire interval $0<b<1/200$. The result gives no common convergence rate. This is a computer-assisted written proof without Lean verification. The unrestricted [Left to Solve problem](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability) remains open for part of $0<a<1/11$ after the [one-eleventh extension](ELEVENTH.md).

**Proof strategy.** The coefficient in the energy has to serve two purposes. When $D>x$, it must grow slowly enough to control the positive derivative term even at arbitrarily large $a/b$. When $D\le x$, the same derivative helps. We retain two contributions to that gain and use the past of the trajectory to bound the admissible values of $1-x$. In the first sector we check a compact interval including the limiting weight as $a/b$ tends to infinity. The proof never sets $b=0$.

## 1. The remaining parameters

The [earlier cases](NOTE.md#1-statement-and-normalization) include zero saturation and $p+\gamma\ge1$. The [one-eighth theorem](EIGHTH.md) handles $a\ge1/8$, [TENTH](TENTH.md) handles $a,\gamma\ge1/10$ and [RATIO_TWENTY](RATIO_TWENTY.md) handles $a\ge1/10$ with $a/b\le20$. Allowing overlap at the endpoints, it suffices to prove the result for

$$
 1/10\le a\le1/8,\qquad \lambda=a/b\ge20,\qquad
 0<\gamma\le1/10,\qquad \gamma<d=1-p\le1,\qquad 0<\beta<1 .
$$

Here $\lambda$ denotes the ratio, distinct from the input rate in Gabriel's equations. Set $x=V/V_\ast$, $z=Q/Q_\ast$, $y=zW^{1/\gamma}$ and $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. With time scaled by $\mu$, the equations are

$$
 \begin{aligned}
 D&=1-\beta+\beta y^p z^d,\qquad D_1=1-\beta+\beta z^d,\qquad P=x/D,\\
 x'&=b[1+\lambda(1-x)-yP],\qquad
 (\log y)'=P-1,\qquad (z^\gamma)'=\gamma(y^\gamma-z^\gamma).
 \end{aligned}
$$

Fix a positive solution. We use [positive orbit bounds](FILTERS.md#positive-orbit-bounds) and [local exponential stability](FILTERS.md#local-stability-and-checks). The omega-limit set is compact in the positive octant. Each of its points lies on a bounded complete trajectory in that set. Work on these trajectories.

## 2. Restrictions from the past

Write $X=1-x$, $t=y^{1/10}$, $N=1+\lambda$ and $k=1+\lambda X=N-\lambda x$. Since $k'=a(yP-k)$, the bounded function $f=(k-ay)/(1-a)$ solves $f'=a(y-f)$. Therefore at any time $\tau$,

$$
 k=ay+(1-a)f,\qquad
 f(\tau)=\int_0^\infty a e^{-as}y(\tau-s)\,ds .
$$

At a maximum of $f$ on the limit set, $f'=0$ and $f=y=k<N$, so $f\le N$ throughout. For $y<1$, let $L=\log(N/y)$. Up to lag $L$ use $y(\tau-s)\le ye^s$ from $(\log y)'\ge-1$. The remaining integral is $e^{-aL}f(\tau-L)$. This gives

$$
 k\le ay+ay(e^{(1-a)L}-1)+(1-a)Ne^{-aL}
    =y^aN^{1-a}\le t N^{9/10}.
$$

For $0<X<1$ and $0<t<1$ it follows that

$$
 X\le\frac{39}{50}t,\qquad
 \frac1\lambda\le r_0(t):=\min\left(\frac1{20},\frac{t}{1-t}\right),\qquad
 10^{10}(1-X)X^9\le9^9 t^{10}. \tag{1}
$$

Indeed $(1+\lambda)^{9/10}/\lambda$ decreases and $21^9<(20\cdot39/50)^{10}$. Also $1\le k\le tN$. For the last inequality minimize $(1+\lambda X)^{10}/(1+\lambda)^9$ over $\lambda\ge0$. Since $X\le39/50<9/10$ the minimum occurs at $\lambda=(9-10X)/X$. Substitution gives (1). Its left side increases with $X$ in this range.

## 3. Energy and derivative

Set

$$
 m(y)=\frac{y^\gamma-1}{y-1},\quad m(1)=\gamma,\quad
 \ell=-ym'(y)/m(y),\quad M(t)=\sum_{i=0}^9t^i,\quad n(t)=\frac{tM'(t)}{M(t)}.
$$

By [RATIO_TWENTY (2)](RATIO_TWENTY.md#2-a-single-energy),

$$
 n(t)\le10\ell\le P_0(t)=
 \min\left(10,n(t)+\max\left(\frac12,\frac{\sqrt t}{1+\sqrt t}\right)\right).
 \tag{2}
$$

This uses monotonicity of $\ell$ in $\gamma$, with the endpoint $1/10$ for the lower bound and the limit at zero for the upper bound. Both $n,P_0$ are nondecreasing since the derivative of $n$ with respect to $\log t$ is the variance of the indices with probabilities $t^i/M$.

The new coefficient is $F(t)=t c(t)$ with

$$
 c(t)=\begin{cases}
 46/25 &0\le t\le3/20,\\
 121/100+(24/5)t-4t^2 &3/20\le t\le2/5,\\
 37/20+(8/5)t &2/5\le t\le1/2,\\
 27/10-(3/2)t+(14/5)t^2 &1/2\le t\le1,\\
 6-2/t &1\le t\le5/4,\\
 22/5 &t\ge5/4.
 \end{cases}
$$

Each piece is positive and nondecreasing. They agree at the endpoints, with successive join values $46/25,249/100,53/20,4,22/5$. Put

$$
 \eta=1+\frac{tc'(t)}{c(t)},\qquad g(y)=\frac{F(t)m(y)}{10\gamma}.
$$

Use $\eta$ separately on the smooth pieces, including their one-sided values. With $L(v)=v-1-\log v$, set

$$
 \begin{aligned}
 V_0&=\frac{L(y^\gamma)}{\gamma}+\frac{\beta}{\gamma}
  \int_1^{z^\gamma}\frac{v^{d/\gamma}-1}{1-\beta+\beta v^{d/\gamma}}\,dv,\\
 U(X,y)&=\int_0^X\frac{s\,m(y)}{(1-s)(1+\lambda s g(y))}\,ds,\\
 \mathcal V&=V_0+\frac1b\begin{cases}
 U(X,y)&x<1,\\ \gamma L(x)&x\ge1 .
 \end{cases}
 \end{aligned}
$$

This is a single locally Lipschitz function. The added terms vanish to second order at $x=1$. On the level sets at joins of $c$, $y'=0$ almost everywhere. Thus the smooth-piece estimates apply almost everywhere along solutions. The verification includes both sides at each join.

Write $q=D/D_1$, $Q=X^2/x$ and

$$
 R=(1-q)(1-y^\gamma)+q(1-D_1)(1-z^\gamma)\ge0.
$$

Direct differentiation gives $DV_0'=X(1-y^\gamma)-R$. For $x\ge1$ the sign calculation in [DIVIDED, Section 4](DIVIDED.md) gives $\mathcal V'\le0$, strictly for $x>1$.

For $x<1$ put $h=\lambda Xg$, $J=1+h$, $w=h/J$ and $H_\ast=m/J$. Differentiating under the integral with $s=Xv$ gives

$$
 I_j=J\int_0^1\frac{xv}{(1-Xv)(1+hv)^j}\,dv\quad(j=1,2),\qquad
 10T=\frac{-10yU_y}{QH_\ast}=\eta(I_1-I_2)+10\ell I_2.
$$

We have $I_1\ge I_2>0$, so $T\ge0$. Substituting $U_X=XH_\ast/x$ and $U_y$ in the derivative gives the identity

$$
 \frac{D\mathcal V'}m
 =\left(1-\frac{\lambda XT}{aJ}\right)\frac{X(x-D)}x
   -\frac{\lambda(1-g)}J DQ-\frac{\lambda X^2gy}J-\frac Rm . \tag{3}
$$

## 4. Keeping both favorable terms when $D\le x<1$

For $y\ge1$ drop the nonpositive derivative contribution from $U_y$. Regrouping the other terms of (3) gives

$$
 \frac{D\mathcal V'}{H_\ast}\le
 X(1-D)-(1+\lambda)DQ+Xh(1-y)-R/H_\ast<0 .
$$

Indeed $H_\ast\le\gamma$, $X\le1-D$ and $R\ge\gamma(1-D)^2$ by [SECANT (4)](SECANT.md#2-bounds-for-the-two-unchanged-terms).

For $y<1$ put $s=t^{1/4}$ and

$$
 M_0=\frac{1-y}{-\log t},\qquad
 L_0=\frac{s(1+s^2)M(t)}2,\qquad
 g_l=\frac F M,\qquad g_u=\frac F{L_0}.
$$

We have $M_0\ge L_0$ by $-\log(s^2)\le(1-s^2)/s$. Monotonicity of $(y^\gamma-1)/\gamma$ in $\gamma$ gives $g_l\le g\le F/M_0\le g_u$ by evaluating at $1/10$ and at zero by a limit. We verify $g_u<1$ below. For $z\ge1$ or $z\le y$, [SECANT (4)](SECANT.md#2-bounds-for-the-two-unchanged-terms) gives $R/m\ge(1-D)^2$. Since $X(x-D)/x\le X(1-D)\le(1-D)^2$, (3) is strictly negative.

For $y<z<1$ the same reference gives

$$
 \frac Rm\ge(1-D)(-\log D)\frac{1-y}{-\log y}
 \ge \frac25 L_0(1-\sqrt D)^2, \tag{4}
$$

using $-\log D\ge4(1-\sqrt D)/(1+\sqrt D)$. We need a sharper comparison for the first two terms of (3). With $u_+=\max(u,0)$, (2) gives

$$
 10T\ge\min(n,\eta) I_1+(\eta-n)_+(I_1-I_2).
$$

The second summand helps when the logarithmic derivative of the coefficient exceeds $n$. Apply Jensen's inequality with densities $2v$ and $3v^2$ on $[0,1]$, whose means are $2/3$ and $3/4$. After extracting the respective powers of $v$, the remaining factors are log-convex. Thus

$$
 \begin{aligned}
 I_1&\ge\frac{xJ}{2(1-2X/3)(1+2h/3)},\\
 I_1-I_2&=xJh\int_0^1\frac{v^2}{(1-Xv)(1+hv)^2}\,dv
 \ge\frac{xJh}{3(1-3X/4)(1+3h/4)^2}.
 \end{aligned}
$$

Put $u=20X\le\lambda X$ and define

$$
\begin{aligned}
 \psi(v)&=\frac{v}{(1+3uv/4)^2},\\
 K_1&=\frac25\min(n,\eta)\frac{x}{1-2X/3}\frac{u}{1+2ug_u/3},\\
 K_2&=\frac4{15}(\eta-n)_+\frac{x}{1-3X/4}u^2
 \min\{\psi(g_l),\psi(g_u)\}.
\end{aligned}
$$

Then $\lambda XT/(aJ)\ge K_1+K_2$. Indeed $1/(10a)\ge4/5$, the factors $u/(1+cu)$ increase in $u$ for $c\ge0$, and $\psi'(v)$ has the sign of $1-3uv/4$, so its minimum is at an endpoint. Set

$$
 B_0=(1-K_1-K_2)_+,\qquad C_0=\frac{1-g_u}{r_0+Xg_u},\qquad
 H=B_0 X+\frac{B_0^2 x}{B_0+C_0}.
$$

By (1), $\lambda(1-g)/J\ge C_0$ when $g_u<1$. In that case

$$
 B_0\frac{X(x-D)}x-C_0 DQ\le H(1-\sqrt D)^2,
$$

because the right side minus the left side is $(B_0 x-(B_0+C_0X)\sqrt D)^2/[x(B_0+C_0)]$. Therefore (3) and (4) yield strict decrease provided

$$
 \boxed{g_u<1,\qquad 5H<2L_0.} \tag{5}
$$

For $0<s\le1/4$, $t\le1/256$ and $g_u\le(92/25)s^3<3/50$. Using $X\le t$ and $r_0\le(256/255)t$ gives $1/C_0<2t$. Hence $5H\le5(X+1/C_0)<15s^4<s\le2L_0$. Section 6 verifies (5) for the remaining $s$ subject to (1).

## 5. Controlling the derivative when $x<1$ and $D>x$

In this sector the term from $U_y$ can be positive. We allow the whole range $0<w<1$ without any upper bound on $\lambda$. Put $\rho=1-x/D\in(0,1)$. Equation (3) becomes

$$
 \frac{\mathcal V'}{\lambda H_\ast Q}
 =(1-\rho)g(1-y)+\rho\left(T/a-\frac1{\lambda X}\right)-1
 -\frac RD\frac{F}{10\gamma}\frac{x}{wX}. \tag{6}
$$

Use the following bounds $g_-\le g$ and $g(1-y)\le G$ with $v=(t-1)/(t+1)$.

$$
 \begin{array}{c|cc}
 &g_-&G\\ \hline
 t\le1& F/M&2c(t)t^{3/4}(1-\sqrt t)\\
 t\ge1&2F/[(1+t)M]&-2F(v+v^3/3)
 \end{array}
$$

For $t<1$ use $-\log t\le2(1-\sqrt t)/t^{1/4}$ and the comparisons in Section 4. For $t>1$ use $(y^\gamma-1)/\gamma\ge\log y$ and $\log t\ge2(v+v^3/3)$ by integrating $2/(1-v^2)\ge2(1+v^2)$. Values at one follow by continuity.

Since $10a\ge1$, (2) and the identity $1/(\lambda X)=g(1-w)/w$ give

$$
 T/a-1/(\lambda X)\le A=
 \eta I_1+(P_0-\eta)I_2-g_-\frac{1-w}{w}.
$$

For $t\le3/20$ on the first piece, $\eta=1$ and $P_0\le1/2+t/(1-t)<1$ by the geometric series. Thus $A\le I_1\le1$. Also $g(1-y)\le c(t)\sqrt t(1-t)<1$ by $-\log t\le(1-t)/\sqrt t$. This proves strict decrease directly.

Elsewhere substitute upper bounds $\bar A,\bar G$ for $A,G$ in (6) **before** regrouping, since both coefficients are positive. Require $\bar G<1$. If $\bar A\le1$, (6) is strictly negative. Otherwise set

$$
 L_1=\bar A-\bar G,\qquad E=\frac{F}{10wX},\qquad
 C=\begin{cases}
 L_1&t\le1,\\
 L_1-(L_1-B)_+(1-t^{-10}),\quad B=-\bar G/(wX)&t\ge1 .
 \end{cases}
$$

On bands above one use $\bar G\le0$. We recall the minimization from [RATIO_TWENTY, Section 4](RATIO_TWENTY.md). The right side of (6) is bounded by

$$
 \bar A-1-x\left[\frac{L_1}{D}+\frac E\gamma\frac RD\right],\qquad
 \frac RD=(r-1/D)(y^\gamma-1)+(1-r)(z^\gamma-1),\quad r=1/D_1 .
$$

For $y\le1$ we have $L_1/D\ge L_1 r$ and both products in $R/D$ are nonnegative. For $y\ge1$ use $D_1\le D\le yD_1$ and $F(y^\gamma-1)/(10\gamma)\ge-\bar G$. Then $L_1/D$ and the first product together give at least $L_1/D+B(r-1/D)\ge Cr$. For $r\ge1$ the bracket is at least $C$. For $r<1$ use $z\ge D_1$ and $(z^\gamma-1)/\gamma\ge\log z\ge-\log r$ to obtain the lower bound

$$
 Cr+E(1-r)(-\log r).
$$

First lower $C,E$ to positive numbers $c_0,e_0$ in these nonnegative terms. Using $-\log r\ge2(1-r)/(1+r)$ gives the bound

$$
 \Phi(c_0,e_0)=\min_{0\le r\le1}\left(c_0r+\frac{2e_0(1-r)^2}{1+r}\right)
 =\begin{cases}
 2e_0&c_0\ge6e_0,\\
 \sqrt{32e_0(c_0+2e_0)}-c_0-8e_0&c_0<6e_0.
 \end{cases}
$$

The formula follows by minimizing in $1+r$. The cubic term in the logarithm contributes another $e_0(2/3)(1-r)^4/(1+r)^3$, at least $e_0(6-10r)/81$ since

$$
 54(1-r)^4-(6-10r)(1+r)^3=16(2r-1)^2((r-1)^2+2).
$$

Thus for $81c_0>10e_0$ a second lower bound is $\Psi(c_0,e_0)=[\Phi(81c_0-10e_0,81e_0)+6e_0]/81$. Evaluating the respective minimands at $r=1$ shows both bounds are at most $c_0$, so both apply also to $r\ge1$. It suffices to verify one of

$$
 \bar A-1<x\Phi(c_0,e_0),\qquad
 \bar A-1<x\Psi(c_0,e_0)\quad(81c_0>10e_0). \tag{7}
$$

**Large $t$.** For $t\ge32$ we have $\eta=1$ and $A\le10I_1\le10\sqrt x$. The integral bound follows from $Jv/(1+hv)\le1$ and $x(-\log x)/(1-x)\le\sqrt x$. Use $\bar A=10\sqrt x$ and $\bar G=G$. When $\bar A>1$, both $L_1$ and $B$ are at least $-G\ge6F/10$. Hence $C\ge6F/10$ and $E\ge F/10$. We may take $c_0=6F/10$, $e_0=F/10$. Then $\Phi=2F/10\ge(22/25)\cdot32>25$, whereas $10\sqrt x-1\le25x$ by completing the square. This proves (7) for the whole unbounded tail.

## 6. Finite verification

The programs below use only the Python standard library. Run with assertions enabled from the repository root.

```sh
python3 -I -B uniform_tenth.py
python3 -I -B uniform_tenth_lower_replay.py
python3 -I -B uniform_tenth_upper_replay.py
```

All three programs bisect closed boxes with shared faces, check total area or volume and fail if any unresolved box reaches a subdivision limit. Only strict violation of a necessary condition permits exclusion. Two independent implementations cover each comparison with different arithmetic and partitions.

### Lower comparison

The [primary program](uniform_tenth.py) uses exact fractions on $1/4\le s\le1$, $0\le X\le1$. The [lower replay](uniform_tenth_lower_replay.py) uses $1/256\le t\le1$, $0\le X\le39/50$, splitting at the joins and rounding fourth roots down on a grid of step $2^{-48}$ to bound $L_0$ below. The smaller domain in $X$ follows from (1).

* Clip the upper $X$ by $39t_{\max}/50$. Exclude a box if the lower $X$ already exceeds this cap or violates the last inequality of (1) at $t_{\max}$. Bound $L_0,n$ at the lower endpoint and $r_0$ at the upper one. Bound $g_l$ below using lower $F$ and upper $M$. For $g_u$ use upper $F$ and lower $L_0$, or use $2c(t)s^3/[(1+s^2)M]$ with numerator and denominator bounded separately. Subdivide if the upper $g_u$ reaches one.
* In $K_1,K_2$ take lower $t,c'$ and upper $c$ to bound $\eta$ below. The derivative $c'$ is affine on each of the four low pieces. At a join or on a box spanning a join take the smallest applicable value. Use lower $n$ in $K_1$ and upper $n$ in $K_2$. Use upper $X$ in $x/(1-\alpha X)$, decreasing for $\alpha=2/3,3/4$, and lower $X$ in $u=20X$. For $\psi$ take the minimum over the two endpoints of the enclosing interval for $g$.
* This gives upper $B_0$. Use upper $g_u,r_0,X$ for lower $C_0$. Finally $H=B_0(B_0+C_0X)/(B_0+C_0)$ increases with $B_0,X$ and decreases with $C_0$. Compare with the lower $L_0$ in (5).

### Upper comparison

Both implementations use $0\le X,w\le1$ and the nine bands of $3/20\le t\le32$ in the table below. The possible states satisfy $0<X,w<1$. Closed endpoints are used for estimates.

* Bound $g_-$ below using lower $F$ and upper $M,t$ as appropriate. Below one bound $G$ above using upper $c(t)t^{3/4}$ and lower $\sqrt t$. Above one take lower $F,v$. Use upper $P_0$ and upper $\eta$ first since $I_1-I_2,I_2\ge0$. On each low piece use upper $t,c'$ and lower $c$ in $\eta$. The replay can use the right endpoint for $\eta$ on the affine piece and on $[1/2,1]$, where the numerator of $(tc'/c)'$ is $-4.05+30.24t-4.2t^2>0$. On $[1,5/4]$ the function $6t/(6t-2)$ decreases. Above $5/4$ use $\eta=1$.
* Both integrals decrease in $X$. At fixed $X$, $I_1$ increases with $w$ and $I_2$ decreases, as seen below. After substituting the upper bounds for $P_0,\eta$, use an upper bound for $I_1$. Use an upper bound for $I_2$ if its new coefficient is nonnegative, and a lower bound otherwise. Use upper $w$ in the subtracted term of $A$.
* Check $\bar G<1$. If $\bar A>1$, use lower $F$ and upper $w,X$ for $e_0$. For $c_0$ use $L_1=\bar A-\bar G$ and, above one, take upper $w,X$ in $B$ and upper $t$ in $1-t^{-10}$. Test (7) at $x=1-X_{\max}$. The primary program rounds the square root in $\Phi$ down. The replay squares the interior inequality after moving the other terms to the left.

**Primary integral enclosures.** Use directed integer rounding at scale $10\cdot2^{52}$. As in [RATIO_TWENTY, Section 5](RATIO_TWENTY.md#5-reproducible-interval-checks), the factor multiplying $v$ in $I_j$ is the convex function

$$
 f_j(v)=\frac{x(1-w)^{j-1}}{(1-Xv)(1-w+wv)^j}.
$$

Integrate its chords against $v\,dv$ on 16 or 64 equal panels for upper bounds. For the lower bound on $I_2$ use Jensen's inequality with measure $v\,dv$ on 8 or 32 panels. The caps $I_1,I_2\le\sqrt x$ and $I_2\le\sqrt{1-w}$ also apply. For the last cap use the substitution below, which bounds $I_2$ by $\int_0^1 (1-w)/(1-wq)\,dq\le\sqrt{1-w}$. At $w=1$ use $I_2=0$ and integrate chords of $x/(1-Xv)$ directly for $I_1$.

**Independent integral enclosures.** The [upper replay](uniform_tenth_upper_replay.py) evaluates the integrals by closed formulas. Put $u=1-w$, $k=1-xu$ and $L_\ast(r)=-\log r/(1-r)$, with $L_\ast(1)=1$. Then

$$
 I_1=\frac{x}{k}\left[L_\ast(x)-uL_\ast(u)\right],\qquad
 I_2=\frac{xu}{k}\left[L_\ast(xu)-1\right].
$$

For the first, use partial fractions. For the second, $q=v/(u+wv)$ gives $I_2=\int_0^1 xuq/(1-kq)\,dq$, increasing in $xu$. This proves the needed monotonicity together with the original integrand for $I_1$. At $k=0$ both values are $1/2$. When $u=0$ take $uL_\ast(u)=0$, and when $xu=0$ take $I_2=0$. At $x=0$, $I_1=0$ by the bound $I_1\le\sqrt x$. Neither program needs to evaluate the logarithmic formula for $I_1$ at $x=0$.

For $0<r\le1$ choose $j\ge0$ so $m=2^jr\in[1/2,1]$. Then $-\log r=j\log2+2\operatorname{atanh}((1-m)/(1+m))$. At argument $q\in[0,1/3]$, the first 40 terms of $2\operatorname{atanh}(q)$ leave a tail at most $2q^{81}/[81(1-q^2)]$. This includes $\log2$ at $q=1/3$. The replay floors each term at scale $10^{36}$ and adds 40 units and the rounded-up tail for an upper bound. It uses exact fractions or outward rounding at scale $10^{16}$ for the remaining calculations.

### Coverage

| Comparison | [Primary](uniform_tenth.txt) | [Lower replay](uniform_tenth_lower_replay.txt) or [upper replay](uniform_tenth_upper_replay.txt) |
| --- | ---: | ---: |
| Lower, including history exclusions | 3,377 | 4,112 |
| Upper, $[3/20,2/5]$ | 872 | 872 |
| $[2/5,1/2]$ | 1,558 | 1,513 |
| $[1/2,1]$ | 30,085 | 24,260 |
| $[1,5/4]$ | 44,578 | 37,073 |
| $[5/4,2]$ | 64,665 | 73,696 |
| $[2,4]$ | 1,141 | 1,854 |
| $[4,8]$ | 333 | 622 |
| $[8,16]$ | 301 | 588 |
| $[16,32]$ | 301 | 588 |
| Upper total | 143,834 | 141,066 |

## 7. Conclusion

The energy is absolutely continuous on compact solution intervals in the limit set. The derivative estimates give nonincrease, with strict decrease on any interval containing a point where $x\ne1$. At a minimum of $\mathcal V$ on the compact limit set, the entire forward trajectory must therefore have $x=1$. The first equation then gives $y=D$, hence $y'=1-y$. Thus $y\to1$, and the linear equation for $z^\gamma$ gives $z\to1$. The equilibrium belongs to the original omega-limit set. By local asymptotic stability the original solution converges to it, with Lyapunov stability. The normalization is invertible in the positive octant. Together with the earlier cases this proves the theorem for every $a\ge1/10$.
