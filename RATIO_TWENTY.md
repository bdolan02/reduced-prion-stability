# Global stability for $a\ge1/10$ and $a/b\le20$

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematics with OpenAI Codex (GPT-6)

**Theorem.** Consider the autonomous limiting moment equations of [Pierre Gabriel (2015), equations (13)–(18)](https://arxiv.org/pdf/1406.1807#page=7) with the [parameters and definitions in the main note](NOTE.md#1-statement-and-normalization). Assume $R_0>1$. The endemic equilibrium is Lyapunov stable and attracts every positive solution if

$$
 a=\delta/\mu\ge1/10,\qquad b=Q_\ast/V_\ast\ge a/20 .
$$

This includes equality in both bounds, every $p\ge0$, every $\gamma>0$ and all admissible saturation strengths. In particular, at $a=1/10$ the lower bound on $b$ drops from $1/100$ in the [ratio-ten theorem](TEN_RATIO.md) to $1/200$. No nonconstant positive periodic orbit is possible in the stated region.

This is a computer-assisted written proof. It has no Lean verification. The unrestricted [Left to Solve problem](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability) remains open.

**Idea.** The coefficient $4t^2$ below $t=1$ makes the energy easier to control when $D>x$. The price is a weaker estimate when $D\le x$. In that sector, differentiating the coefficient along the solution contributes a favorable term. Keeping it leads to a two-variable inequality. A cubic lower bound for the logarithm handles the other sector. The same continuous energy works across the boundary $D=x$.

## 1. Reduction and a bound on the past

By the [earlier cases](NOTE.md#1-statement-and-normalization), the [one-eighth theorem](EIGHTH.md), the [one-tenth theorem](TENTH.md) and the [ratio-ten theorem](TEN_RATIO.md), it suffices to work in the following range, including some overlap at endpoints.

$$
 \frac1{10}\le a\le\frac18,\qquad 10\le\lambda=a/b\le20,\qquad
 0<\beta<1,\qquad 0<\gamma\le\frac1{10},\qquad \gamma<d=1-p\le1 .
$$

Throughout this proof $\lambda$ denotes the ratio, distinct from the input rate in the original system. Put $x=V/V_\ast$, $z=Q/Q_\ast$, $y=zW^{1/\gamma}$ and $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. In time scaled by $\mu$, let

$$
 D=1-\beta+\beta y^p z^d,\qquad D_1=1-\beta+\beta z^d,\qquad P=x/D.
$$

Then

$$
 x'=b[1+\lambda(1-x)-yP],\qquad
 (\log y)'=P-1,\qquad (z^\gamma)'=\gamma(y^\gamma-z^\gamma).
$$

Use the [positive orbit bounds and local asymptotic stability](FILTERS.md). Fix a positive forward solution and its compact omega-limit set in the positive octant. Work on complete trajectories in that set. Write $X=1-x$, $N=1+\lambda$ and $k=1+\lambda X=N-\lambda x$. For $y_s=y(\tau-s)$ we have

$$
 k=ay+(1-a)f,\qquad f(\tau)=\int_0^\infty a e^{-as}y_s\,ds,\qquad f'=a(y-f).
$$

Indeed $k'=a(yP-k)$, so $(k-ay)/(1-a)$ is the bounded complete solution of the filter equation. This also makes $f$ a continuous function of the current state. At its maximum on the limit set $f'=0$, whence $f=y=k<N$. Thus $f\le N$ and $y\le N/a\le210$. Put $t=y^{1/10}$, so $0<t<2$.

For $y<1$, split the integral at $L=\log(N/y)$. Before $L$ use $y_s\le ye^s$, and in the tail use $f(\tau-L)\le N$. It follows that

$$
 k\le ay+a y(e^{(1-a)L}-1)+(1-a)N e^{-aL}
    = y^a N^{1-a}\le t N^{9/10}.
$$

Since $(1+\lambda)^{9/10}/\lambda$ decreases, $11^9<(87/10)^{10}$ and $1/\lambda\ge1/20$, we obtain

$$
 X\le\frac{87}{100}t-\frac1{20}\qquad(y<1). \tag{1}
$$

## 2. A single energy

Define $m(y)=(y^\gamma-1)/(y-1)$ with $m(1)=\gamma$, $M(t)=\sum_{i=0}^9 t^i$, $n(t)=tM'(t)/M(t)$ and $\ell=-ym'(y)/m(y)$. We will use

$$
 n(t)\le10\ell\le P_0(t)=
 \min\left(10,n(t)+\max\left(\frac12,\frac{\sqrt t}{1+\sqrt t}\right)\right). \tag{2}
$$

The upper bound is [EIGHTH, Section 1](EIGHTH.md#1-a-weight-uniform-in-the-exponent). For the lower bound, $\ell$ decreases with $\gamma$ by differentiating $y/(y-1)-\gamma/(1-y^{-\gamma})$ and using $e^u\ge1+u$. At $\gamma=1/10$, $m=1/M$, so $10\ell=n$. Use continuity at $y=1$. Both $n$ and $P_0$ are nondecreasing since the derivative of $n$ in $\log t$ is the variance of the indices with probabilities $t^i/M$.

Set

$$
 F(t)=\begin{cases}
 4t^2&0\le t\le1,\\
 6t-2&1\le t\le5/4,\\
 22t/5&t\ge5/4,
 \end{cases}
 \qquad g(y)=\frac{F(t)m(y)}{10\gamma},\qquad \eta=\frac{tF'(t)}{F(t)}.
$$

The pieces agree at the joins. Their values of $\eta$ are respectively $2$, $6t/(6t-2)$ and $1$. Write $L(v)=v-1-\log v$. Use the energy

$$
\begin{aligned}
 V_0&=\frac{L(y^\gamma)}{\gamma}+
  \frac{\beta}{\gamma}\int_1^{z^\gamma}
   \frac{v^{d/\gamma}-1}{1-\beta+\beta v^{d/\gamma}}\,dv,\\
 U(X,y)&=\int_0^X\frac{s\,m(y)}{(1-s)(1+\lambda s g(y))}\,ds,\\
 \mathcal V&=V_0+\frac1b
  \begin{cases}U(X,y)&x<1,\\ \gamma L(x)&x\ge1.\end{cases}
\end{aligned}
$$

This function is locally Lipschitz. The added terms vanish to second order at $x=1$. On the joins of $F$, $y'=0$ almost everywhere on the corresponding level sets. We may therefore differentiate on smooth pieces and use the inequalities almost everywhere along solutions. The checks below cover both one-sided expressions.

Let $q=D/D_1$, $Q=X^2/x$ and $R=(1-q)(1-y^\gamma)+q(1-D_1)(1-z^\gamma)\ge0$. Then

$$
 DV_0'=X(1-y^\gamma)-R .
$$

For $x\ge1$ the [unchanged calculation in DIVIDED, Section 4](DIVIDED.md) gives $\mathcal V'\le0$, strictly if $x>1$. We use only its sign calculation on this side.

For $x<1$ put $h=\lambda Xg$, $J=1+h$, $w=h/J$, $H_\ast=m/J$. Differentiate under the integral and substitute $s=Xv$ to obtain

$$
 \begin{aligned}
 I_j&=J\int_0^1\frac{xv}{(1-Xv)(1+hv)^j}\,dv,\quad j=1,2,\\
 10T&=\frac{-10yU_y}{QH_\ast}
     =\eta(I_1-I_2)+10\ell I_2\ge0 .
 \end{aligned}
$$

In particular $I_1\ge I_2>0$. The exact derivative on this side is

$$
 \frac{D\mathcal V'}{m}
 =\left(1-\frac{\lambda XT}{aJ}\right)\frac{X(x-D)}{x}
  -\frac{\lambda(1-g)}{J}DQ-\frac{\lambda X^2gy}{J}-\frac Rm . \tag{3}
$$

Indeed $U_X=XH_\ast/x$ and the contribution of $U_y$ to the left side is $-TQ(x-D)/(bJ)$.

## 3. The sector $D\le x<1$

For $y\ge1$, dropping the nonpositive contribution of $U_y$ and regrouping gives

$$
 \frac{D\mathcal V'}{H_\ast}
 \le X(1-D)-(1+\lambda)DQ+Xh(1-y)-R/H_\ast<0.
$$

Here $H_\ast\le\gamma$, $X\le1-D$ and $R\ge\gamma(1-D)^2$ by [SECANT, equation (4)](SECANT.md#2-bounds-for-the-two-unchanged-terms).

Suppose $0<y<1$. Put $s=t^{1/4}$ and

$$
 M_0=\frac{1-y}{-\log t},\qquad L_0=\frac{s(1+s^2)M(t)}2,\qquad
 G_0=\frac{8s^7}{(1+s^2)M(t)} .
$$

Since $-\log(s^2)\le(1-s^2)/s$ we have $M_0\ge L_0$. Also $1-y^\gamma\le-\gamma\log y$, so $g\le F/M_0\le G_0<1$. Indeed the denominator of $G_0$ is $\sum_{i=0}^{19}s^{2i}$, whose first eight terms sum to at least $8s^7$ by AM–GM.

If $z\ge1$ or $z\le y$, [SECANT (4)](SECANT.md#2-bounds-for-the-two-unchanged-terms) gives $R/m\ge(1-D)^2$. In (3) use $X(x-D)/x\le X(1-D)\le(1-D)^2$ and $g<1$ for strict decrease. For the remaining case $y<z<1$ the same reference gives

$$
 \frac Rm\ge (1-D)(-\log D)\frac{1-y}{-\log y}
 \ge\frac25 M_0(1-\sqrt D)^2, \tag{4}
$$

using $-\log D\ge4(1-\sqrt D)/(1+\sqrt D)$.

**Keeping the derivative of the weight.** Since $\eta=2$, (2) gives $10T\ge\min(2,n) I_1$. The reciprocal of $(1-Xv)(1+hv)$ is log-convex. Jensen's inequality with density $2v$ on $[0,1]$ and mean $2/3$ yields

$$
 I_1\ge\frac{xJ}{2(1-2X/3)(1+2h/3)}.
$$

Use $a\le1/8$, $\lambda\ge10$ and $g\le G_0$ to define bounds

$$
\begin{aligned}
 1-\frac{\lambda XT}{aJ}
 &\le B_0=\max\left(0,1-\frac25\min(2,n)
     \frac{x}{1-2X/3}\frac{10X}{1+(20/3)XG_0}\right),\\
 \frac{\lambda(1-g)}J
 &\ge C_0=\frac{10(1-G_0)}{1+10XG_0}>0 .
\end{aligned}
$$

Both uses of $\lambda\ge10$ follow from monotonicity of $\lambda/(1+c\lambda)$ for $c\ge0$. With $H=B_0 X+B_0^2 x/(B_0+C_0)$,

$$
 B_0\frac{X(x-D)}x-C_0 DQ\le H(1-\sqrt D)^2.
$$

The right side minus the left side equals
$(B_0 x-(B_0+C_0 X)\sqrt D)^2/[x(B_0+C_0)]$. Section 5 verifies

$$
 5H<2L_0\quad\text{whenever}\quad
 0\le s\le1,\quad 0\le X\le(87s^4-5)/100 . \tag{5}
$$

Thus (1), (3), (4) and (5) imply strict decrease. The bound from the past is used only here.

## 4. The sector $x<1$ and $D>x$

Now the contribution of $U_y$ has the opposite sign. With $\rho=1-x/D\in(0,1)$, equation (3) becomes

$$
 \frac{\mathcal V'}{\lambda H_\ast Q}
 =(1-\rho)g(1-y)+\rho\left(T/a-1/(\lambda X)\right)-1
 -\frac RD\frac{F}{10\gamma}\frac{x}{wX}. \tag{6}
$$

Write $F=F(t)$ and $v=(t-1)/(t+1)$. The following table gives $g_-\le g\le g_+$ and $g(1-y)\le G$.

$$
\begin{array}{c|ccc}
 &g_-&g_+&G\\ \hline
 t\le1 & F/M & F/(\sqrt t M)& F(1-t)/\sqrt t\\
 t\ge1 & 2F/[(1+t)M]&F/M&-2F(v+v^3/3)
\end{array}
$$

Use monotonicity of $(y^\gamma-1)/\gamma$ in $\gamma$ with the limit at zero and the value at $1/10$. Below one use $-\log t\le(1-t)/\sqrt t$. Above one integrate $2/(1-v^2)\ge2(1+v^2)$ from zero to $v$ to get $\log t\ge2(v+v^3/3)$. In particular $G<1$, since below one the maximum of $4t^{3/2}(1-t)$ occurs at $t=3/5$ and is less than one.

Use $10a\ge1$, $T\ge0$ and $\lambda\le20$ to get

$$
 w\le\frac{20Xg_+}{1+20Xg_+},\qquad
 T/a-\frac1{\lambda X}\le A=
 \eta I_1+(P_0-\eta) I_2-\max\left(\frac{g_-(1-w)}w,\frac1{20X}\right).
$$

If an upper bound on $A$ is at most one, (6) is strictly negative. Otherwise **first substitute** upper bounds $\bar A>1$ and $\bar G<1$ in (6), where both coefficients are positive. Set

$$
 L_1=\bar A-\bar G,\qquad E=\frac F{10wX},\qquad
 C=\begin{cases}
 L_1&t\le1,\\
 L_1-(L_1-B)_+(1-t^{-10}),\quad B=-\bar G/(wX)&t\ge1 .
 \end{cases}
$$

On upper bands use $\bar G\le0$. At $t=1$ both formulas for $C$ agree. With $r=1/D_1$ we have

$$
 R/D=(r-1/D)(y^\gamma-1)+(1-r)(z^\gamma-1).
$$

After substitution, (6) gives

$$
 \frac{\mathcal V'}{\lambda H_\ast Q}
 \le \bar A-1-x\left[\frac{L_1}{D}+\frac{E}{\gamma}\frac RD\right].
$$

For $y\le1$, $D\le D_1$ gives $L_1/D\ge L_1 r$, and the first product in $R/D$ is nonnegative. For $y\ge1$ we have $D_1\le D\le yD_1$ and $(y^\gamma-1)F/(10\gamma)\ge-\bar G$. Thus the first product together with $L_1/D$ supplies at least $L_1/D+B(r-1/D)\ge Cr$. If $r\ge1$, dropping the second product leaves at least $C$. If $0<r<1$, then $z\ge D_1$ and $(z^\gamma-1)/\gamma\ge\log z\ge-\log r$. In that case the bracket is at least

$$
 Cr+E(1-r)(-\log r).
$$

**Two lower bounds for the bracket.** First replace $C,E$ here by positive lower bounds $c,e$ on the box. This order matters, since the tangent used below can be negative. The inequality $-\log r\ge2(1-r)/(1+r)$ gives the bound

$$
 \Phi(c,e)=\min_{0\le r\le1}\left(cr+\frac{2e(1-r)^2}{1+r}\right)
 =\begin{cases}
 2e&c\ge6e,\\
 \sqrt{32e(c+2e)}-c-8e&c<6e .
 \end{cases}
$$

This follows by minimizing in $1+r$. Retaining the cubic term as above with $v=(1-r)/(1+r)$ supplies the additional term

$$
 \frac23\frac{(1-r)^4}{(1+r)^3}\ge\frac{6-10r}{81}
$$

multiplied by $e$. Indeed

$$
 54(1-r)^4-(6-10r)(1+r)^3
 =16(2r-1)^2\big((r-1)^2+2\big).
$$

Consequently for $81c>10e$ another valid lower bound is

$$
 \Psi(c,e)=\frac{\Phi(81c-10e,81e)+6e}{81}.
$$

Both bounds are at most $c$ by evaluating the respective minimands at $r=1$, so they apply also to $r\ge1$. The checks below verify, on each feasible box left after the direct test, at least one of

$$
 \bar A-1<x\Phi(c,e),\qquad
 \bar A-1<x\Psi(c,e)\quad(81c>10e). \tag{7}
$$

## 5. Reproducible interval checks

From the repository root, with Python 3.9 or later and assertions enabled, run

```sh
python3 -I -B ratio_twenty.py
python3 -I -B ratio_twenty_replay.py
```

Both programs use only the standard library. They bisect closed boxes, keep the shared faces, check total area or volume and fail on an unresolved box at the subdivision limit. An excluded box must violate a necessary condition strictly. The endpoints $X=0,1$, $w=0,1$ and $t=0$ can enter the enclosures, although the state under consideration has $0<X,w<1$ and $t>0$.

**Lower comparison (5).** Start with $(s,X)\in[0,1]^2$. Clip the upper $X$ by (1) at the upper $s$. Use the lower $s$ for $L_0,n$ and for the denominator of $G_0$, and the upper $s$ for its numerator. Subdivide if the resulting upper bound on $G_0$ is too large. In the subtracted part of $B_0$, the factor $x/(1-2X/3)$ decreases in $X$ and $X/(1+(20/3)XG_0)$ increases in $X$. Use their separate minima and the upper $G_0$. This bounds $B_0$ above. Use upper $X,G_0$ to bound $C_0$ below. Finally $H=B_0(B_0+C_0X)/(B_0+C_0)$ increases in $X,B_0$ and decreases in $C_0$.

**Upper comparison (7).** Use $(X,t,w)\in[0,1]\times[0,2]\times[0,1]$ with separate bands at $1$ and $5/4$. Bound the increasing functions $F,F/\sqrt t,M,1+t$ by their endpoints in the table. Above $5/4$ one can use $F/M$ at the lower endpoint since $n(t)>1$ there. For $G$ below one use upper $F/\sqrt t$ and upper $1-t$. Above one use lower $F$ and lower $v$. Clip the upper $w$ with the bound in Section 4 at upper $X,g_+$. Use lower $g_-$ and upper $X,w$ to bound the subtracted maximum in $A$ from below.

Use upper $\eta$ and $P_0$ first, since $I_1-I_2$ and $I_2$ are nonnegative. After expansion, if the resulting coefficient of $I_2$ is negative, use a **lower** bound for $I_2$. Here are the integral enclosures from [CURVED, Section 4](CURVED.md#4-the-remaining-scalar-inequality) and [TEN_RATIO, Section 5](TEN_RATIO.md#5-verification-and-conclusion).

* Both $I_j$ decrease with $X$. At fixed $X$, $I_1$ increases with $w$ and $I_2$ decreases. For the last assertion use $u=Jv/(1+hv)$, so $I_2$ integrates $xv/(1-Xv)$ in $u$ with $v=(1-w)u/(1-wu)$. The caps $I_2\le I_1\le\sqrt{x}$ and $I_2\le\sqrt{1-w}$ follow by integrating $x/(1-Xv)$ and $1/(1+h(1-u))$, respectively, and using $\log b\le(b-1)/\sqrt b$ for $b\ge1$.
* At the prescribed endpoints write $I_j=\int_0^1 v f_j(v)\,dv$, where $f_j=x(1-w)^{j-1}/[(1-Xv)(1-w+wv)^j]$ is log-convex. For $N$ equal panels, integrating the chords against $v\,dv$ gives the upper bound
$$
 \frac{f_j(0)+\sum_{i=1}^{N-1}6i f_j(i/N)+(3N-1)f_j(1)}{6N^2}.
$$
* For the lower bound on $I_2$, Jensen's inequality on panel $i=0,\ldots,N-1$ gives $(2i+1)/(2N^2)$ times $f_2$ at $2(3i^2+3i+1)/(3N(2i+1))$. Use zero when the upper $X$ is one.

After obtaining $\bar A,\bar G$, test $\bar A\le1$ first. For the other tests require $\bar G<1$. Bound $E$ below using lower $F$ and upper $w,X$. For $C$ use $L_1=\bar A-\bar G$ and, above one, use upper $w,X$ in $B$ and upper $t$ in $1-t^{-10}$. Use $x=1-X_{\max}$ in (7). A box is accepted only on a strict comparison in (7) or a successful direct test.

| Comparison | [Primary output](ratio_twenty.txt) | [Independent replay](ratio_twenty_replay.txt) |
| --- | ---: | ---: |
| Lower, area 1 | 252 | 162 |
| Upper, $0\le t\le1$ | 4,840 | 5,262 |
| Upper, $1\le t\le5/4$ | 33,737 | 41,340 |
| Upper, $5/4\le t\le2$ | 73,787 | 50,576 |
| Upper total | 112,364 | 97,178 |

Counts include boxes excluded by (1) or the bound on $w$. The [primary program](ratio_twenty.py) uses fractions for (5), then directed integer rounding at scale $10\cdot2^{52}$ with 16 or 64 chord panels and 8 or 32 Jensen panels. The interior minimum uses a downward integer square root. The [separate implementation](ratio_twenty_replay.py) uses different subdivisions, rational endpoints, outward rounding at scale $10^{14}$ for roots and integral samples, 24 or 80 panels and a squared interior comparison. The two programs check the same estimates on different partitions.

## 6. Convergence

On each complete trajectory in the limit set, $\mathcal V$ is nonincreasing, with strict decrease on any interval containing a point where $x\ne1$. This follows by absolute continuity and the almost-everywhere estimates above. Choose a point minimizing $\mathcal V$ on that compact set. Its forward trajectory stays in the set and must have $x\equiv1$. The first equation gives $y=D$, so $y'=1-y$. Therefore $y\to1$ and the filter for $z^\gamma$ gives $z\to1$. The equilibrium belongs to the original omega-limit set. Local asymptotic stability now gives convergence of the original solution and Lyapunov stability. The normalization is invertible on the positive octant, completing the proof for the autonomous equations.
