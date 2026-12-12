# Global stability for all exponents under a rate and saturation bound

Use the positive rates and autonomous system of [the main note](NOTE.md)
with $R_0>1$. Set $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and
$\beta=hQ_\ast/(1+hQ_\ast)$ with $h=\omega M_p$. The positive
equilibrium is Lyapunov stable and attracts every positive forward
solution throughout

$$
 b\ge1/10,\qquad a\ge\frac b{b+9/10},\qquad
 0\le\beta\le1/2,\qquad p\ge0,\qquad\gamma>0 .
$$

This extends [the previous region](REGION.md) beyond $a\le3b/2$.
The proof uses the [root energies](ROOTS.md) with a change of slope at
$t=0.54$ and a lower cutoff in the delayed-coordinate weight.
The [new checks](clip.py) use exact rational arithmetic.
This is a written proof for the autonomous equations.

## Earlier comparisons that still apply

By [the earlier theorem](FilterGlobal.lean) we may assume $a<1$,
$0<\beta\le1/2$ and $0\le p<1$. Use a complete trajectory on a compact
positive omega-limit set, as in [the orbit bounds](FILTERS.md). Put

$$
 Y=y-1,\quad S=1-x-bY,\quad \ell=b(1-a)/a,\quad
 D=1-\beta+\beta y^p z^{1-p},\quad e=1-\beta+\beta z^{1-p}.
$$

Thus $a\ge0.1$, $0<\ell\le0.9$, $S'=a(\ell Y-S)$,
$(\log y)'=x/D-1$ and $z'=z[(y/z)^\gamma-1]$.

The [fourth-root theorem](QUARTER.md) covers $\gamma\ge1/4$.
The fifth-root test in [the root argument](ROOTS.md) covers
$1/5\le\gamma\le2/5$ at the present rates as well.
Indeed it requires no low-excursion bounds. Keeping the actual $a,\ell,S$
in the energy, we have $S^2/\ell\ge S^2/0.9$ and
$1-0.1Y-S-x=(b-0.1)Y$, with the same weak sign as the first derivative
weight $g$. At $Y\ge0$, $S\le1-0.1Y$ follows from $x\ge0$.
These are all rate-dependent comparisons for that test.

It remains to treat $0<\gamma\le1/5$. Put

$$
 t=y^{1/10},\quad v=z^{1/10},\quad k=10\gamma,\quad c=27/50,
 \qquad w=(2e-1)^{1/10},\quad W=\max(w,c),\quad T=\max(t,c).
$$

The letters $T,W$ here denote auxiliary cutoff values.
The reference $w$ lies between $v$ and 1, and $w=1$ forces $z=1$.
We use only the first-coordinate comparison (1) from
[the previous region](REGION.md),

$$
 y\le0.2\quad\Longrightarrow\quad
 x\ge\min(1,2-1.83t). \tag{1}
$$

Its proof by variation of constants assumes only $a,b\ge0.1$ and
$D\ge1/2$. In particular $t\le c$ gives $x\ge1$ since
$5c^{10}<1$ and $1.83c<1$. We need no lower bound on $y$ or $z$
uniform in the rates.

## Energy with a slope change

For $T\ge c$ write $g_0(T)=h(T^{10}-1)+(1-h)(T-1)$, with
$h=h_-$ below 1 and $h=h_+$ above 1. All decimals are exact.

| Range | $h_-$ | $h_+$ | $K_-(W)$ | $K_+$ | $f(t)$ |
| --- | --- | --- | --- | --- | --- |
| $1\le k\le2$ | .8 | .46 | $1.1+1.8W^4$ | 3.6 | $t$ |
| $0<k\le1$ | 1.1 | .45 | $2+0.85W^8$ | 5.4 | $t^k/k$ |

Set $g(t)=g_0(T)+3(f(t)-f(T))$.
This has the sign of $Y$, since
$g_0(T)=(T-1)(1+h\sum_{j=1}^9 T^j)$.
Define the weight $A(z)$ by

| Range | $v\le1$ | $v>1$ |
| --- | --- | --- |
| $1\le k\le2$ | $K_-(W)/k$ | $K_+$ |
| $0<k\le1$ | $K_-(W)W^{1-k}v^{k-1}/k$ | $K_+/k$ |

Use $m=0.8$, $e(s)=1-\beta+\beta s^{1-p}$ and

$$
 U=\int_1^y g(s^{1/10})\frac{ds}s+\frac{mS^2}{2a\ell}
 +\int_1^z(1-1/e(s))A(s)s^{-9/10}\,ds .
$$

The first integrand is continuous at $c^{10}$ and at 1.
The second is continuous at 1 because its factor $1-1/e(s)$
vanishes there and both weight limits are finite. The maximum defining
$W$ is continuous. Thus $U$ is continuously differentiable.

Writing $B(t)=A(z)v[(t/v)^k-1]$ for fixed $z$, differentiation gives

$$
 -U'=g(t)(1-x/D)+m(S^2/\ell-SY)-(1-1/e)B(t).
$$

Replacing $D$ by $e$ lowers or preserves the loss, since
$xg(t)(1/e-1/D)\ge0$ by the sign of $D-e=\beta z^{1-p}(y^p-1)$.

## Comparing both derivative terms at once

Use $K=K_-(W)$ when $w\le1$ and $K=K_+$ otherwise. We claim

$$
 g(t)(1-x/e)-(1-1/e)B(t)
 \ge g_0(T)(1-x/e)-(1-1/e)KJ(T,W). \tag{2}
$$

For $1\le k\le2$, take $J(T,W)=T-W$ except for $T\ge W\ge1$,
where $J=T^2/W-W$.
When $v<1$, convexity gives $B(t)\ge K(t-v)\ge K(t-W)$.
When $v>1$ and $t\le v$, we have $B(t)\le K(t-v)\le K(t-W)$.
For $t\ge v>1$, $B(t)\le K(t^2/v-v)\le K(t^2/W-W)$.
These give (2) directly if $t\ge c$.
If $t<c$ first replace $B(t)$ by $K(t-W)$ in a lower bound,
using the signs of $1-1/e$. The resulting drift has slope $K$ in $t$.
Here $T=c$ and $J(T,W)=T-W$.

For $0<k\le1$, use instead

$$
 J(T,W)=
 \begin{cases}
 T-W,&w>1,\\
 2W(T-W)/(T+W),&w\le1,\ T\ge W,\\
 2W(T-W)/(T+W)+(T-W)^3/[6T(T+W)],&w\le1,\ T<W .
 \end{cases}
$$

Here the actual drift $B(t)$ has slope $K W^{1-k}$ in $f(t)$ when
$v\le1$, and slope $K v^{1-k}$ when $v>1$.
At $T$ and $v<1$ we have

$$
 B(T)=K W^{1-k}(T^k-v^k)/k
 \ge K W[(T/W)^k-1]/k
 \ge K W\log(T/W)\ge KJ(T,W).
$$

The last bound follows from the odd series for $2\operatorname{arctanh}$
as in [the root comparison](ROOTS.md). For $v>1$, concavity gives
$B(T)\le K(T-v)\le K(T-W)$.

To verify the change of argument in both cases, take $t<c$ and put
$\Delta=f(T)-f(t)>0$. The drift used in that change has slope $s$
in $f(t)$, where $s\le3$ for $w<1$ and $s\ge3$ for $w>1$.
In the first range this is the linear comparison already made, and in
the second it is the actual drift before the comparison at $T$.
The difference of the left expression at $t$ and its value at $T$
using this drift is

$$
 \Delta\,[3(x-1)/e+(s-3)(1-1/e)]\ge0
$$

by (1). At $w=1$ the drift coefficient vanishes and the same sign
holds. This proves (2).

## The filter coordinate

Let $S_0=S$ for $y>0.2$. For $y\le0.2$ set
$$
 S_0=\min\{S,\max(0.1,-0.9+1.83t)\}.
$$
This cap is positive, so if it changes $S$ it decreases
$S^2/0.9-SY$ since $Y<0$. Write $x_0=1-0.1Y-S_0$.
When $S_0=S$, $g_0(T)(x_0-x)=(b-0.1)g_0(T)Y\ge0$.
If the cap is active,
$x_0=\min(1,2-1.83t)-0.1y\le x$ by (1), giving the same product sign.
Since $\ell\le0.9$,

$$
 -U'\ge Q=g_0(T)(1-x_0/e)+m(S_0^2/0.9-S_0Y)
 -(1-1/e)KJ(T,W). \tag{3}
$$

In particular $S_0\le0.1$ when $t\le c$.
Here $Y=t^{10}-1$ still uses the actual $t$.

## Exact sign tests

The [checker](clip.py) proves positivity of (3) except at
$t=w=1$, $S_0=0$. Run `python3 -IB clip.py` for the
[recorded output](clip.txt). It uses the same quadratic and
Bernstein method as [the earlier certificate](ROOTS.md).
Write $F=S_0/0.9$, $H=2e-2$, $G=100g_0(T)$, $J=J_0/d$.
Then
$$
 2000eQ=A_0F^2+B_0F+C_0/d,\qquad A_0=720(H+2),\qquad
 B_0=18G-A_0Y,\qquad C_0=2dG(Y+5H)-10(100K)H J_0.
$$

The first test is $4A_0 C_0-dB_0^2>0$.
The alternative test for $F\le M/q$ verifies
$-(2A_0M+qB_0)>0$ and $d(A_0M^2+qB_0M)+q^2C_0>0$.
This bounds the minimum by checking the decreasing quadratic at
the right endpoint. For the extra boundaries we interpolate the
quadratic $2000eQ$ at fixed $F$. It is separately affine in $H$ and
$Y$ while $T,W$ are fixed. The checker covers these domains.

1. For $t,w\ge c$ take the six charts of [the earlier certificate](ROOTS.md)
   with bounded radius now ending at $1-c$. When $t\ge1$ use
   $(M,q)=(10-Y,9)$ from $x\ge0$. In the low-low charts, if the first
   test fails the checker verifies $1-5t^{10}>0$ and both endpoint
   tests $(-90+183t,90)$ and $(1,9)$. These establish the test at
   $F\le\max(1/9,(183t-90)/90)$.
   For the omitted line $t=1$, $w\ge1$, the first two factors $G,Y$
   vanish. The square term and the drift are nonnegative and vanish
   together only at $S_0=0$, $w=1$.
2. For $w<c$, $W=c$ is fixed. At fixed $t,F,Y$ the cleared loss
   is affine in $H$, so the boundary $w=c$ and the extra endpoint
   $e=1/2$ suffice. The two extra charts at $e=1/2$ take $t\in[c,1]$
   and $t\in[1,\infty)$, with the same caps.
3. For $t<c$ fix $T=c$. The loss is affine in $Y$ at fixed $S_0,W,e$,
   with $F\le1/9$. Test both endpoints $Y=-1$ and $Y=c^{10}-1$.
   At each take $w\in[c,1]$, $w\in[1,\infty)$ and the extra
   $W=c,e=1/2$. These endpoint tests use $G=100g_0(c)$ throughout.

All additional finite intervals are parametrized affinely and include
both endpoints. The extra half-lines include their finite beginnings.
The two ranges each require 92 terminal rectangles. The maximum
depths are 14 and 13, respectively.

The strict loss gives convergence as in [the root theorem](ROOTS.md).
A point minimizing $U$ on the compact omega-limit set must have
$t=w=1$ and $S_0=0$, hence $x=y=z=1$. Local asymptotic stability
then yields convergence of the original trajectory and Lyapunov stability.

## Scope and reproduction

This extends the comparison for the autonomous equations in
[Gabriel (2015)](https://doi.org/10.3934/mbe.2015.12.789).
For example, $b=1/10$ permits every $a\ge1/10$, while $b=1/2$
permits every $a\ge5/14$. Both examples require $\beta\le1/2$.
No conclusion about the full growth-fragmentation equation or a measured
biological response follows.

The proof uses the fifth-root test from [ROOTS.md](ROOTS.md) and the
first-coordinate integral estimate from [REGION.md](REGION.md).
To reproduce all finite checks, run the following from this checkout.

```sh
python3 -I -B quarter.py
python3 -I -B roots.py
python3 -I -B region.py
python3 -I -B clip.py
```

Separate Codex agents developed and checked this argument. An independent
calculation used normalized Bernstein coefficients, a different transformation
of the half-lines and angular subdivision first. This is a computer-assisted
written result. The all-exponent proof has no Lean verification here.
The unrestricted problem remains open and no priority claim is made.
