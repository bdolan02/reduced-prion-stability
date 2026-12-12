# A transport obstruction for arbitrary joint positive filter weights

Use the notation of [the uniform threshold](UNIFORM.md) for the autonomous system and set $p=0$.
Fix $0<a<1$, $0<\gamma<1$, $\kappa=a/(1-a)$, $\ell=b/\kappa$.
For each $0<\alpha<1$ put $\beta=1-\alpha$, $D=\alpha+\beta z$.
For $F=-(x-1+b(y-1))/\ell>0$, take

$$
 U=\frac{L(y^\gamma)}\gamma+
 \beta\int_1^z\frac{v-1}{\alpha+\beta v}v^{\gamma-1}\,dv+
 \frac{\ell}a W(F,z).
$$

Here $W$ denotes a weight function, distinct from the original state variable of the same name. Allow $W$ to depend on $a,\gamma,\alpha$ arbitrarily, but independently
of $b$. Assume $W$ is continuously differentiable at positive arguments,
nonnegative and continuous down to $F=0$ with $W(0,z)=0$.
This includes any positive multiplier $d(F,D)$ in
$W=d(F,D)H(1+F)/(\gamma D)$ under the same regularity conditions.

**Necessary condition.** If for every $0<\alpha<1$ there is such a
$W$ giving $U'\le0$ everywhere with $F>0$, $x,y,z>0$ for all $b>0$, then

$$
 a\ge a_{\rm tr}(\gamma):=
 \frac{1-\gamma}{1+\gamma}.
$$

For example $a_{\rm tr}(1/4)=3/5>1/2$. The obstruction tends to one
as $\gamma\downarrow0$. This concerns a pointwise test only. Dependence on
$b$, changing the first two terms, or a restriction to a smaller invariant
set can all escape it. No conclusion about instability follows.

## Boundary inequalities

Put $f=1+F$, $k=1+\kappa$, $q=y^\gamma$, $u=z^\gamma$ and
$M=D+(1-D)u$. Then $q-M=q-1+(D-1)(u-1)$. Since $x=1-\ell(F+\kappa(y-1))$, at $x=0$ we have
$1/\ell=F+\kappa(y-1)$. Whenever this quantity is positive we may
choose this $b$ and take a limit $x\downarrow0$ at fixed $y,z,b$.
Differentiating with $F'=a(y-f)$ and $z'=z(q/u-1)$ gives

$$
 0\le -DU'/\ell =
 (F+\kappa(y-1))(q-M)+D[(f-y)W_F+(1-q/u)zW_z/a]. \tag{1}
$$

The first two terms of the energy have contributed
$(F+\kappa(y-1))(q-1)+(D-1)(u-1)/\ell$ before using the boundary identity.
The hypothesis that $W$ is independent of $b$ allows the same $W$
in (1) for every admissible $y$ at a fixed $F,z$.

## The lower bound along curves of constant $f/z^a$

For $f>k$, take $y\downarrow0$ in (1) to obtain

$$
 fW_F+zW_z/a\ge(f-k) M/D.
$$

For a large $r$ set $t=(2k/r)^{1/a}$ and take $\alpha=t<1/2$.
Follow the curve $f=r z^a$ starting at $z=t$, where $f=2k$.
The logarithmic derivative along this curve satisfies

$$
 \frac{d W(rz^a-1,z)}{d\log z}\ge a(f-k)M/D.
$$

For $t\le z\le1$ we have $D\le2z$, $M\ge z^\gamma$ and $f-k\ge f/2$.
The derivative is at least $ar z^{a+\gamma-1}/4$.
Integrating just over $[t,2t]$ and using nonnegativity of $W$ at the
start gives $W(r-1,1)\ge c r^{(1-\gamma)/a}$ for a constant
$c>0$ depending only on $a,\gamma$, since
$r t^{a+\gamma-1}=(2k)^{(a+\gamma-1)/a}r^{(1-\gamma)/a}$.
For $z\ge1$, $M/D=1+(1/D-1)u\ge-u$. A second integration gives

$$
 W(rz^a-1,z)\ge c r^{(1-\gamma)/a}
 -\frac a{a+\gamma}r z^{a+\gamma}. \tag{2}
$$

## Upper bound at large $z$

Fix $z^\gamma=u\ge2$. In (1) use $y=1$, which is admissible for every
$F>0$. Since $1-M=(D-1)(u-1)$,

$$
 zW_z/a\ge-\frac{F}{1-1/u}W_F-Fu.
$$

Use the same (1) at
$y=\max\{8z,(8f/u)^{1/(1-\gamma)}\}$, so $y>z$ and $f q/u\le y/8$.
In particular $f\le y/8$. Eliminating $W_z$ gives

$$
 \left[y-f-F\frac{q-u}{u-1}\right]W_F
 \le (F+\kappa(y-1))\frac{q-M}{D}+F(q-u).
$$

The bracket is at least $y/2$ since
$F(q-u)/(u-1)\le2f q/u\le y/4$.
Also $D\ge z/2$ because $\alpha=t<1/2$, $(q-M)/D\le 2q/z+u$ and $Fq/y\le u/8$.
Hence, with constants depending only on $a,\gamma$,

$$
 W_F\le C(u+q/z)
 \le C'\left(z^\gamma+f^{\gamma/(1-\gamma)}z^{\gamma-1/(1-\gamma)}\right).
$$

Integrating first from a positive lower endpoint and taking it to zero by continuity gives

$$
 W(f-1,z)\le C''\left(f z^\gamma+z^\gamma(f/z)^{1/(1-\gamma)}\right). \tag{3}
$$

## Matching the powers

Set $z=r^s$, $f=r z^a$ with
$s=\gamma/(1-a\gamma)>0$.
For large $r$ both (2) and (3) apply to the same weight at $\alpha=t$.
The two upper powers have equal exponent in $r$,

$$
 1+s(a+\gamma)=s\gamma+\frac{1-s(1-a)}{1-\gamma}
 =\frac{1+\gamma^2}{1-a\gamma}.
$$

All constants are independent of $r$ and of the particular $W$.
Consequently $(1-\gamma)/a$ cannot exceed this last exponent.
Clearing the positive denominators yields the claimed condition.

## A sharper obstruction as the exponent tends to zero

For this weight class, a sequence of uniform pointwise tests at
$\gamma\downarrow0$ must satisfy

$$
 \liminf_{\gamma\downarrow0}\gamma\kappa\ge1.
$$

In fact $\gamma\kappa\ge1-O(\sqrt{\gamma\log(1/\gamma)})$.
Together with the [sufficient estimate](GAIN.md), this pins the leading behavior of the lowest possible rate ratio within this class to $a=1-\gamma+o(\gamma)$. This excludes any fixed fractional reduction of the sufficient
$\gamma\kappa\ge1$ criterion for all sufficiently small $\gamma$.

Here is an explicit finite inequality. Assume $a\le1-\gamma$ and take
$f>k$ and $L>1$. Then necessarily

$$
 \log(f/k)-1+k/f
 \le\frac{\kappa}{1-1/L}
 \left[(Lf)^{\gamma/(1-\gamma)}-1\right]. \tag{4}
$$

To prove this, work first at $z=1$. The remainder
$(D-1)(u-1)/\ell$ vanishes at this point for *all* $b$.
Consequently (1) holds here even for $F+\kappa(y-1)\le0$, by taking
$b$ sufficiently small to ensure $x>0$ and differentiating there.
The terms involving $x$ disappear since $p=0$.
At $y\downarrow0$ we get $f W_F+W_z/a\ge f-k$.
At $y>1$ substitute this lower bound for $W_z/a$ into

$$
 (y-f)W_F+(q-1)W_z/a\le (F+\kappa(y-1))(q-1)
$$

to obtain $(y-fq) W_F\le\kappa y(q-1)$.
Choose $y=(Lf)^{1/(1-\gamma)}$. This gives
$W_F\le\kappa[(Lf)^{\gamma/(1-\gamma)}-1]/(1-1/L)$.
The right side increases with $f$, so integration from $F=0$
bounds $W(f-1,1)$ by $f$ times this expression, uniformly in $\alpha$.

For the opposite estimate integrate the earlier characteristic
$1+F=f z^a$ from $z_0=(k/f)^{1/a}$ to 1.
For each $\alpha$, using $W(k-1,z_0)\ge0$ gives

$$
 W(f-1,1)\ge a\int_{z_0}^1 (f z^a-k)M(z)/D(z)\,d\log z .
$$

The upper bound on the left is independent of $\alpha$.
Take $\alpha\downarrow0$ only on the right, where the convergence of the
integrand is uniform on $[z_0,1]$. The limiting ratio is
$1+(1/z-1)z^\gamma\ge z^{\gamma-1}\ge z^{-a}$.
The integral is therefore at least
$a\int_{z_0}^1(f-k z^{-a})\,d\log z=f\log(f/k)-f+k$.
Combining the two bounds proves (4).

For the asymptotic statement we need only consider $a\le1-\gamma$,
since otherwise $\gamma\kappa>1-\gamma$. Thus $k=1/(1-a)\le1/\gamma$.
Choose $T=\sqrt{\log(1/\gamma)/\gamma}$, $f=e^T$ and $L=T$.
These choices are admissible for small $\gamma$.
After division by $T$, the left side of (4) is bounded below by
$1-O(\sqrt{\gamma\log(1/\gamma)})$. On the right,
$\gamma(T+\log T)/(1-\gamma)=O(\sqrt{\gamma\log(1/\gamma)})$,
so expanding the exponential gives
$\gamma\kappa(1+O(\sqrt{\gamma\log(1/\gamma)}))$ as claimed.
