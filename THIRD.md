# Stability at one third of the rate with coupling at least β/4

**Theorem.** Under the autonomous hypotheses of [the main note](NOTE.md), set
$a=\delta/\mu$, $b=Q_*/V_*$ and $\beta=\omega M_pQ_*/(1+\omega M_pQ_*)$.
The endemic equilibrium is Lyapunov stable and attracts every positive forward solution whenever
$$
 a\ge1/3,\qquad b\ge\beta/4,\qquad p\ge0,\qquad \gamma>0 .
$$
For example $a=1/3$ and $b=1/4$ permit every $0\le\beta<1$.

This written proof uses the [differential area argument](COMPOUND.md), which credits
[Sy-Zhang’s earlier study of the second additive compound](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/221).
We retain the original area weights. New invariant lower bounds on two ratios
permit the estimate to work below [half the rate](HALF.md).

## Preliminary reduction

The [earlier theorem](FilterGlobal.lean) handles $a\ge1$, $\beta=0$ or $p+\gamma\ge1$.
Otherwise use the normalized coordinates of the area argument and write
$$
 \begin{gathered}
 d=1-p,\qquad s=d/\gamma>1,\qquad t=1-\gamma,\qquad L=t+p,\\
 r=y^p z^d,\qquad \alpha=1-\beta,\qquad D=\alpha+\beta r,\qquad
 P=x/D,\qquad w=(y/z)^\gamma,\\
 h=P-1,\qquad j=w-1,\qquad \sigma=\beta r/D,\qquad c=by/D .
 \end{gathered}
$$

Two cases follow from the [weighted estimate](HOLDER.md).
If $s\le13/5$, then $d-\gamma=d(1-1/s)\le8/13<2a+b$.
Also $v=s-1-p/\gamma\le8/5$. For $1<v\le8/5$ both $v(v+1)/2$
and $2v-1/v$ are at most $v+1\le s$ since $v^2-v-1\le0$.
For $v\le1$ there is no shape restriction.
Independently, if $p\ge t/2$ then $v=(t-2p)/\gamma\le0$
and $d-\gamma=t-p\le t/2<2a+b$ for every $s$.
We can therefore assume
$$
 s\ge13/5,\qquad 0\le p\le t/2,\qquad t\le L\le3t/2 .
$$

## Two consequences of the same scalar estimate

For $s>1$ the maximum of $(w-1)/w^s$ on $w>0$ is
$M_s=(s-1)^{s-1}/s^s$, attained at $w=s/(s-1)$.
Both $M_s$ and $sM_s$ decrease in $s$. Their logarithmic derivatives are
$\log(1-1/s)$ and $\log(1-1/s)+1/s$, respectively.
Since $r=y/w^s$, we have
$$
 drj\le\gamma s M_s y<\gamma y/2,\qquad
 (d+\gamma)\sigma j<c. \tag{1}
$$
Indeed $sM_s\le(8/13)^{8/5}<1/2$ and
$(d+\gamma)M_s\le(18/13)M_{13/5}<1/4\le b/\beta$,
while $c=(b/\beta)\sigma w^s$. The strict numerical comparisons
follow by raising to the fifth power, giving
$$
 32(8/13)^8<1,\qquad (72/13)^5(8/5)^8/(13/5)^{13}<1 .
$$

## A convex invariant restriction

Put $X_*=1+b/a$, $R_*=X_*/\alpha$, $\ell=b(1-a)/a$ and
$f=(X_*-x-by)/\ell$. The equations give
$$
 x'=a(X_*-x)-byP,\qquad f'=a(y-f),\qquad
 (\log y)'=h,\qquad w'=\gamma w(P-w).
$$
Use the compact positive omega-limit set and the convex domain
$\Omega=\{\ell f+by<X_*\}$ in coordinates $(\log f,\log y,\log z)$
from [the area proof](COMPOUND.md). On every bounded complete trajectory
in the limit set, $f$ is the positive exponential average of $y$.
In particular $X_*-x=by+\ell f>by>0$ throughout $\Omega$.

Set
$$
 m_0=\frac1{3(1+2\gamma)},\qquad
 m=\begin{cases}
 m_0,&R_*\ge4/3,\\
 2m_0,&R_*<4/3 .
 \end{cases}
$$
We claim that $P,w\ge m$ holds on the limit set and is forward invariant
with the auxiliary restriction below when $R_*<4/3$.

Write $C=1+(1-a)f/(ay)$, so $X_*-x=byC$. Always $aC>a\ge1/3$.
When $R_*<4/3$, impose in addition
$$
 \frac fy\ge\frac a{a+R_*-1}.
$$
Since $P<R_*$, the inequality follows at a minimum on the limit set
from $(f/y)'=a-(a+h)f/y$, and the same equation gives forward invariance.
Thus in this case
$$
 aC\ge\frac{aR_*}{a+R_*-1}>2/3 .
$$
The quotient increases in $a$ and decreases in $R_*$ for $0<a<1<R_*$,
with value $2/3$ at $a=1/3$, $R_*=4/3$.

In both cases $aC>(1+2\gamma)m$. Suppose $P\le m<1$.
By (1), $D'=\beta r(ph+dj)\le\beta\gamma y/2$. Hence
$$
 DP'=a(X_*-x)-byP-PD'
 \ge by\left[aC-(1+\beta\gamma/(2b))P\right]>0 ,\tag{2}
$$
since $b\ge\beta/4$. This excludes $P\le m$ at a minimum
on the limit set and gives strict inward pointing at $P=m$.
No lower bound on $X_*-x$ beyond $X_*-x>by>0$ is needed.
The equation for $w$ gives the bound $w\ge m$ on the limit set
and preserves it whenever $P\ge m$.

These restrictions are convex in log coordinates. The inequality $P\ge m$ is
$$
 \ell f+by+m\alpha+m\beta y^p z^d\le X_*,
$$
a sublevel of a sum of exponentials of affine functions. The conditions on
$w$ and $f/y$ are half-spaces. Thus the convex hull of the limit set
and all its forward images satisfy the restrictions.

## The area rates

Apply the original weights and equations (3) of [the area proof](COMPOUND.md).
The first two rates satisfy
$$
 \begin{aligned}
 E_{13}&=1-2(a+\gamma)-P\le1/3-2\gamma-m_0<0,\\
 E_{23}&=-2\gamma-2c-p\sigma(1+P)+d\sigma j<0 .
 \end{aligned}
$$
Here $m_0\ge1/3-2\gamma/3$. For $j>0$ use (1) in $E_{23}$,
while the sign for $j\le0$ is immediate.

For the last rate,
$$
 E_{12}=-a-c-(a+b)/x+L(1-P)-2p\sigma+(2d\sigma-d+\gamma)j,
$$
the final term is strictly less than $c$ for $j>0$ since
$2d\sigma-d+\gamma\le(d+\gamma)\sigma$. For $j\le0$, use $w\ge m$.
Thus it suffices to prove
$$
 a+(a+b)/x+LP\ge
 L-2p\sigma+(d-\gamma-2d\sigma)_+(1-m), \tag{3}
$$
where $u_+=\max(u,0)$. The strict sign then follows from (1) for
$j>0$ and $c>0$ for $j\le0$.

**When $\sigma\ge1/2$**, the right side of (3) is at most $t$.
Using $x<X_*$, $P\ge m_0$ and $L\ge t$ gives
$$
 a+(a+b)/x+LP>2/3+t m_0
 =t+\frac{2\gamma^2}{1+2\gamma}.
$$

**When $0\le\sigma\le1/2$**, the arithmetic-geometric mean inequality gives
$$
 a+(a+b)/x+LP\ge
 a+2\sqrt{(a+b)L/D}=a+2\sqrt{aR_*L(1-\sigma)} .
$$
The lower bound is concave in $\sigma$ and the right side of (3) is convex.
At $\sigma=1/2$ this lower bound is at least $1/3+2\sqrt{L/6}\ge t$.
At $\sigma=0$ it suffices to check
$$
 1/3+2\sqrt{aR_*L}\ge L+(2t-L)(1-m), \tag{4}
$$
since $d-\gamma=2t-L$. The difference is concave in $L$.

If $R_*\ge4/3$, use $aR_*\ge4/9$ and $m=m_0$.
Check the endpoints of the larger interval $[t,2t]$.
At $L=2t$ the conclusion follows from $1+4\sqrt2>6$ and $\sqrt t\ge t$.
At $L=t$, divide by $t$ and use the tangent bounds
$1/t\ge1+\gamma$ and $1/\sqrt t\ge1+\gamma/2$ to get
$$
 \frac1{3t}+\frac4{3\sqrt t}\ge\frac53+\gamma\ge2-m_0 .
$$

If $R_*<4/3$, use $aR_*\ge1/3$, $m=2m_0$ and the endpoints $t,3t/2$.
At $L=t$, after division by $t$, the required inequality follows from
$$
 \frac1{3t}+\frac2{\sqrt{3t}}>
 \frac{1+\gamma}3+\frac87(1+\gamma/2)>2-2m_0 .
$$
For the first step use the same tangent bounds and $2/\sqrt3>8/7$.
For the second multiply the difference by $21(1+2\gamma)$ to obtain
$3-3\gamma+38\gamma^2>0$. At $L=3t/2$, divide by $t$ to obtain the comparison
$$
 \frac1{3t}+\frac{\sqrt2}{\sqrt t}>
 \frac{1+\gamma}3+\frac75(1+\gamma/2)>
 \frac53+\gamma\ge 2-m_0 .
$$
This proves (4) and hence (3) in both parameter ranges.

The three rates are strictly negative on the convex invariant restriction.
Compactness gives uniform area contraction along the evolving cone as in
[the cone and Stokes argument](COMPOUND.md#from-area-to-convergence).
That argument proves convergence. Local exponential stability supplies
Lyapunov stability, and inverse normalization transfers both conclusions
to the original variables. This written result does not assert a common
decay rate or Lean verification.
