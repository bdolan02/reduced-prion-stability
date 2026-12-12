# All positive exponents at half the rate and above

**Theorem.** For the [positive autonomous equations](NOTE.md) with $R_0>1$,
write $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and
$\beta=\omega M_pQ_\ast/(1+\omega M_pQ_\ast)$. The endemic equilibrium
is Lyapunov stable and attracts every positive forward solution if
$$
 a\ge\tfrac12,\qquad b\ge\beta/100,\qquad p\ge0,\qquad \gamma>0 .
$$
For instance $a=1/2$, $b=9/1000$ and $\beta=9/10$ satisfy the
conditions, including both rate and coupling equalities.

This written proof uses the [area argument](COMPOUND.md) and changes
its weights. In one region we allow a nonzero off-diagonal term.
The gain in diagonal dissipation pays for that term. An
[arithmetic companion](area_checks.py) verifies the constants and
tests the rate identities at rational inputs.

## Reduction

The [existing theorem](FilterGlobal.lean) handles $a\ge1$, $\beta=0$
or $p+\gamma\ge1$. Otherwise set
$$
 d=1-p,\quad s=d/\gamma,\quad L=1+p-\gamma,\quad
 v=s-1-p/\gamma=2s-1-1/\gamma.
$$
If $v\le8/5$, the [weighted estimate](HOLDER.md) applies. Indeed
$d-\gamma\le2a+b$. When $1<v\le8/5$, both $v(v+1)/2$ and $2v-1/v$
are at most $v+1\le s$ since $v^2-v-1\le0$. For $v\le1$ there is
no shape restriction.

We can therefore assume $v>8/5$, $s>13/5$, $\gamma<5/13$ and
$8/13<L<2$. Use the notation of the [area proof](COMPOUND.md),
including
$$
 \begin{gathered}
 r=y^p z^d,\quad D=\alpha+\beta r,\quad \alpha=1-\beta,\quad
 P=x/D,\quad w=(y/z)^\gamma,\quad h=P-1,\quad j=w-1,\\
 \sigma=\beta r/D,\qquad c=by/D=(b/\beta)\sigma w^s,\quad
 X=(\log x)',\quad U=(\log D)'=\sigma(ph+dj),\\
 X_*=1+b/a,\quad R_*=X_*/\alpha,\quad A_0=d+\gamma-2\gamma d .
 \end{gathered}
$$
In the convex log-coordinate domain $x+by<X_*$, hence
$$
 (a+b)/x>a+ac/P. \tag{1}
$$

Keep the tangent scaling $Q$ there for now, and use common weight
$G=D^{3-2\gamma}/(x y^{p-\gamma}z^{d-\gamma})$.
Subtracting $2\gamma U$ from the three rates in that proof gives
$$
 \begin{aligned}
 E_{13}&=-2(a+\gamma)-h-2\gamma U,\\
 E_{23}&=-2\gamma-2c-p\sigma[(1-2\gamma)+(1+2\gamma)P]
            +\sigma d(1-2\gamma)j,\\
 E_{12}&=-a-c-(a+b)/x+L(1-P)-2p(1-\gamma)\sigma-2\gamma p\sigma P\\
 &\hspace{12mm}+[\sigma A_0-(1-\sigma)(d-\gamma)]j .
 \end{aligned} \tag{2}
$$
Here $L-2p(1-\gamma)=A_0$ and $1-A_0=\gamma+p(1-2\gamma)>0$.

## Two scalar estimates

For $w\ge1$ we need
$$
 (A_0-\gamma)w-1<w^s/100 . \tag{3}
$$
Define $(\nu,K)=(\gamma/2,2/5)$ for $s\le4$ and $(0,3/5)$ otherwise.
The second estimate is
$$
 (A_0-\nu)w-1< w^s/100+\sqrt{2K/100}\,w^{s/2}. \tag{4}
$$

**Proof of (3).** The maximum of $(Bw-1)/w^s$ over $w>0$ is
$M_s B^s$ for $B>0$, where $M_s=(s-1)^{s-1}/s^s$.
Maximizing $d-2d^2/s$ gives $B=s/8$ when $s\le4$ and $B=1-2/s$
thereafter. For $13/5\le s\le4$ the logarithm of
$(s-1)^{s-1}/8^s$ is convex. At the two endpoints the values before
taking logarithms are $(8/5)^{8/5}/8^{13/5}$ and $27/4096$,
both below $1/100$. For $s\ge4$, $M_s$ decreases and $(1-2/s)^s$
increases to $\exp(-2)<1/7$. For $[4,5]$, $[5,6]$ and $[6,\infty)$,
respectively, the following upper bounds are each below $1/100$.
$$
 \frac{27}{256}(3/5)^5,\qquad
 \frac{256}{3125}(2/3)^6,\qquad \frac{3125}{46656}\frac17 .
$$

**Proof of (4).** Put $u=w^{s/2}\ge1$. For $13/5\le s\le4$,
$$
 A_0-\nu=d+(d/2-2d^2)/s\le B(s)=\frac{(s+1/2)^2}{8s}.
$$
For fixed $u$, the logarithmic derivative of $B(s)u^{2/s}$ multiplied
by $s^2$ is $s(s-1/2)/(s+1/2)-2\log u$, increasing in $s$.
Thus the maximum is at an endpoint. It suffices to bound
$(961/2080)u^{10/13}$ and $(81/128)\sqrt u$ by
$1+0.089u+u^2/100$.

For $s\ge4$ with $\nu=0$, one has $A_0\le1-1/s$ by maximizing over
$d\le1$. For $1\le u\le2$,
$$
 (1-1/s)u^{2/s}\le\exp((2\log 2-1)/4)<10/9,
$$
using $2/3<\log 2<7/10$ and $\exp(1/10)<10/9$.
For $u\ge2$ the logarithmic derivative multiplied by $s^2$ is
$s/(s-1)-2\log u<0$. Thus it suffices to bound $(3/4)\sqrt u$
by $1+0.109u+u^2/100$. The same quadratic exceeds $10/9$ on $u\ge1$.

For completeness, apply the concave tangent bound
$$
 B u^t\le B H(1-t+tu/r),\qquad H\ge r^t .
$$
Each row gives a negative discriminant for the difference
$1+hu+u^2/100-BH(1-t+tu/r)$.

| $B$ | $t$ | $r$ | $H$ | $h$ | Discriminant below |
| --- | --- | --- | --- | --- | --- |
| $961/2080$ | $10/13$ | 7 | 4.468 | 0.089 | −0.0019 |
| $81/128$ | $1/2$ | 5 | 2.237 | 0.089 | −0.0089 |
| $3/4$ | $1/2$ | 5 | 2.237 | 0.109 | −0.0029 |

The bounds on $H$ follow by integer powers. The two choices of $h$
are smaller than the corresponding $\sqrt{2K/100}$. This proves (4).

## The two common diagonal bounds

By $U>-1$, $E_{13}<-P$. Also $E_{23}<-c$. For $j\le0$ the latter
follows by inspection, and for $j>0$ use (3) in
$$
 E_{23}+c=-c+\sigma[(A_0-\gamma)w-1]
             -2\gamma(1-\sigma)-p\sigma(1+2\gamma)P.
$$

## Case 1. $R_*\ge9/8$

Use $G$ and multiply the first entry of the tangent scaling $Q$ by
$k=\max(1,w)^{1/4}$ if $s\le4$. When $s>4$ keep $k=1$.
For $w\le1$ use the unmodified diagonal expressions. Since
$P=(1-\sigma)x/\alpha$,
$$
 (a+b)/x+LP>\sigma a+(1-\sigma)2\sqrt{(a+b)L/\alpha}.
$$
Also $a+2\sqrt{(a+b)L/\alpha}\ge
(1-\gamma)[a+2\sqrt{a R_*}]\ge2(1-\gamma)$.
Consequently
$$
 E_{12}<-c+\sigma[A_0 j-(2a-A_0)]-(1-\sigma)(d-\gamma)(1+j)<0 .
$$

For $w>1$ the modification adds $2k'/k=\nu(P-w)$ to both $E_{12}$
and $E_{13}$. Put $L'=L-\nu$ and $A'=A_0-\nu$. We have
$11/26\le L'\le2$ for $s\le4$ and $3/4\le L'\le2$ otherwise.
In either interval
$2(L'-K)\ge(L'-1/2)^2$ by checking both endpoints of the concave
difference. Use (1) and the arithmetic-geometric mean inequality to get
$$
 \begin{aligned}
 (a+b)/x+L'P
 &= (1-\sigma)[(a+b)/x+(L'-K)x/\alpha]+\sigma(a+b)/x+KP\\
 &>(1-\sigma)(L'-a)+\sigma a+2\sqrt{K\sigma c/2}.
 \end{aligned}
$$
The first bracket is at least $\sqrt{2(L'-K)}$.
The last two terms on the first line together exceed
$\sigma a+2\sqrt{K\sigma c/2}$. Substitute into (2), dropping the
nonpositive terms $-2\gamma p\sigma P$ and
$-(1-\sigma)(d-\gamma+\nu)j$. By (4),
$$
 E_{12}+\nu(P-w)<\sigma(A'w-1)-c-2\sqrt{K\sigma c/2}<0 .
$$

The changed scaling makes the first off-diagonal pair in the tangent
matrix $k\sqrt{FA}$ and $-\sqrt{FA}/k$, in the notation of the
[area proof](COMPOUND.md). The second pair remains skew. The only
cross term in the squared area derivative after removing the common
factor $G$ is $2M q_{13}q_{23}$ with $M=\sqrt{FA}(k-1/k)$, where
the minors now use the changed scaling. When $k>1$,
$$
 M^2=(1-a)c(\sqrt w+1/\sqrt w-2)\le(2/27)cw
$$
since $(t-1)^2/t^3\le4/27$ for $t=\sqrt w\ge1$.
Here $s\le4$ and $v>8/5$ give $\gamma>5/27$, so $\nu>2/27$.
As $E_{13}+\nu(P-w)<-(1-\nu)P-\nu w$ and $E_{23}<-c$,
the two-by-two block is strictly negative definite.

The scaling is locally Lipschitz. On bounded time intervals the
weighted squared area is absolutely continuous. The derivative of
$\log\max(1,w)$ is zero almost everywhere on the level set $w=1$.
Both one-sided formulas give strict negative definiteness up to this
interface, so the largest eigenvalue has a strictly negative common
upper bound on each compact subset. Integration of the almost-everywhere
inequality suffices.

## Case 2. $R_*<9/8$

Keep the original $Q$ and use $G/x$, subtracting $X$ from (2).
Intersect the convex log-coordinate domain with $w\le9/8$, a closed
half-space in these coordinates. This smaller set contains the limit
set by taking a maximum of $w$ there. It is forward invariant since
$w'=\gamma w(P-w)$ and $P<R_*$. The cone argument still applies.

By (1), $X>-c$, so $E_{23}-X<0$. Also
$X>(X_*/x-1)(a-P)$ by $x+by<X_*$. For $P\le a$ the last expression
is nonnegative. Otherwise $X_*/x\le R_*/P<9/4$ and
$1-a/P<5/9$. Thus $X>-(5/4)(5/9)P>-P$ and $E_{13}-X<0$.

It remains to bound
$$
 E_{12}-X=-2(a+b)/x+L(1-P)-2p(1-\gamma)\sigma-2\gamma p\sigma P
           +[\sigma A_0-(1-\sigma)(d-\gamma)]j .
$$
When $j\le0$, split the $1/x$ term as before to get
$$
 2(a+b)/x+LP>2a\sigma+2(1-\sigma)\sqrt{2(a+b)L/\alpha}
 \ge2a\sigma+2(1-\sigma)(1-\gamma).
$$
This yields the same negative upper bound as in Case 1 with the
$-c$ term removed. For $j>0$ retain half the $LP$ term to get
$$
 \begin{aligned}
 2(a+b)/x+LP
 &=(1-\sigma)[2(a+b)/x+Lx/(2\alpha)]+2\sigma(a+b)/x+LP/2\\
 &>(1-\sigma)L+2a\sigma+2\sqrt{aL\sigma c}.
 \end{aligned}
$$
Here $2\sqrt{(a+b)L/\alpha}\ge L$ since $L\le2$. Moreover
$$
 \frac{j^2}{w^s}\le\frac{j^2}{1+13j/5}\le\frac5{424}
 <\frac{4}{325}\le\frac{2L}{100}
$$
by $0<j\le1/8$. Hence $2\sqrt{aL\sigma c}>\sigma j$.
Substitution gives
$E_{12}-X<\sigma[A_0 j-(2a-A_0)]-2\sqrt{aL\sigma c}<0$.

Both cases give strict contraction of weighted area, uniformly on the
compact sets used in the [cone and Stokes argument](COMPOUND.md#from-area-to-convergence).
That argument proves convergence. Local exponential stability supplies
Lyapunov stability. The conclusion concerns the autonomous ODE only.
This proof was developed and checked by OpenAI Codex agents. No Lean
verification, independent human review or priority is claimed.
