# A forward proof using two linear comparisons

This is a second proof of the [small-coupling criterion](ASYMMETRIC.md).
It uses scalar differential inequalities on the given solution. The
proof needs neither a positive lower bound on $y$ in advance nor a
complete trajectory through a limit point. A quadratic correction in
the lower estimate for a linear filter makes one inequality strict.
The other inequality may be weak, even if $\liminf y=0$.

## Statement

Use the [normalized autonomous equations](NOTE.md) for $R_0>1$.
Fix $0<a<1$, $b>0$, $0\le\beta<1$, $\gamma>0$ and $0\le p\le1$.
Write
$$
 d=b/a,\qquad q=\beta/d,\qquad L=(1-a)(d+\beta)/a,\qquad
 R=d+L,\qquad c=L+q,\qquad e=qR .
$$
Assume $c\le1$ and $L+e\le1$.

**Claim.** The equilibrium is Lyapunov stable and attracts every
positive forward solution. For $p>1$ the [earlier proof](FilterGlobal.lean)
already applies. This document gives a written argument.

In fact the proof only uses
$\min(y,z)\le r\le\max(y,z)$ for $r=y^p z^{1-p}$.
The normalized state obeys
$$
 x'=a(1-x)+b(1-yx/D),\qquad h=(\log y)'=x/D-1,\qquad
 (z^\gamma)'=\gamma(y^\gamma-z^\gamma),\qquad D=1+\beta(r-1).
$$
Define $f$ by $x=1-b(y-1)-(1-a)d(f-1)$. Direct differentiation gives
$$
 f'=a(y-f),\qquad Dh=-d S,\qquad
 S=a(y-1)+(1-a)(f-1)+q(r-1). \tag{1}
$$
The auxiliary coordinate $f$ can initially have either sign.

## Algebra shared by stability and attraction

For $U>0$ and $0<V\le1$ define
$$
 E=U(1+dV)-V(c+eV),\qquad T=V(1-dU)-U(c-eU).
$$
If $E\le0$ and either $V<1$ or $E<0$, then $RU<1$ by
$$
 (1+dV)(1-RU)=(1-V)(1+ReV)+V(1+R)(1-L-e)-RE.
$$
Under this premise **$E\le0$ and $T\le0$ cannot hold with one strict**.
Indeed their sum is $(U+V)(1-c-e(V-U))$. Strict negativity would give
$1<c+e(V-U)$ and hence $V>U$ and $q>0$. But
$$
 T=(1-RU)(V-cU)+LU(V-RU)
$$
then forces $V<RU$. This contradicts
$c+e(V-U)<(1-V)c+V(L+e)\le1$.
The [six identities](asymmetric.py) used in the first proof suffice here.

The two relevant slope bounds are
$$
 H=\frac{(d+\beta)V}{1-\beta V},\qquad
 J=\frac{(d+\beta)U}{1+\beta U}.
$$
Whenever $y,f,z\ge1-V$ we have $h\le H$ by (1).
If $RU<1$ and $y,f,z\le1+U$, we have $J<a$ and $h\ge-J$.
Indeed $dU<1$, so $(dU+s)/(1+s)$ increases for $s>-1$.
Use $s=\beta(r-1)\le\beta U$ to bound $-h$.

Set $C=a/(a+H)$ and $B=a/(a-J)$, using $B$ only when $RU<1$.
For each constant $A$,
$$
 (f-Ay)'+a(f-Ay)=y[a-A(a+h)]. \tag{2}
$$
Thus $h\le H$ preserves $f>Cy$ and $h\ge-J$ preserves $f<By$
from strict initial inequalities. At the two faces the exact expressions
are
$$
 aU+(1-a)[C(1+U)-1]-qV=\frac E{1+RV},
$$
$$
 aV+(1-a)[1-B(1-V)]-qU=\frac T{1-RU}. \tag{3}
$$

## Stability by first exit

For any $0<V<1$ choose $U=V(c+eV)/(1+dV)$. Then $E=0$,
$RU<1$ and $T\ge0$. Start sufficiently near equilibrium that
$$
 1-V<y,f,z<1+U,\qquad Cy<f<By .
$$
These strict conditions hold in a neighborhood since $C<1<B$.
Up to and including any first exit of $y$ from this open interval,
the two linear equations for $f$ and $z^\gamma$ keep $f,z$ strictly
inside, by the positive weight on their initial values. Equation (2)
keeps the other inequalities strict, too.

At the upper face (3) now gives $S>E/(1+RV)=0$, so $y'<0$.
At the lower face $-S>T/(1-RU)\ge0$, so $y'>0$. Both contradict
a first exit. As $V\downarrow0$ we have $U\to0$. The affine formula
for $x$ and the inverse relations $W=(y/z)^\gamma$, $Q=Q_\ast z$,
$V_{\rm original}=V_\ast x$ give Lyapunov stability in the original
variables.

## Attraction by tail bounds

Write $m=\liminf y$ and $M=\limsup y$ as time tends to infinity.
These are finite since $(x+by)'=a+b-ax-by\le a+b-a(x+by)$.
The linear equations for $f,z^\gamma$ imply
$\liminf f,\liminf z\ge m$ and $\limsup f,\limsup z\le M$.
The same bounds pass to $r$. In particular $D$ is bounded above
on a tail and is always at least $1-\beta$.

We use an elementary observation. If $h$ is bounded below by a positive
constant at every sufficiently late time with $y\le m+\varepsilon$,
the solution must leave this range in finite time by integrating
$(\log y)'$, and cannot reenter. This contradicts the definition of
$m$, including when $m=0$. Likewise a strictly negative upper bound
on $h$ near a positive $M$ contradicts the definition of $M$.
Consequently $m\ge1$ and $M>1$ are impossible by (1) near the
upper end. Similarly $m<1$ and $M\le1$ are impossible near the lower end.
It remains to rule out $m<1<M$. Put $U=M-1$, $V=1-m$.

### A strict upper comparison

For $\varepsilon>0$ let $m_0=\max(0,m-\varepsilon)$, $V_0=1-m_0$.
On a sufficiently late tail $y,z\ge m_0$ and $f\ge m_0-\varepsilon$.
The extra slack in $f$ allows $m=0$. Since $x>0$ and
$D\ge1-\beta V_0$,
$$
 h\le H_0-\frac{b(y-m_0)}{1-\beta V_0},\qquad
 H_0=\frac{(d+\beta)V_0+(1-a)d\varepsilon}{1-\beta V_0}.
$$
Put $C_0=a/(a+H_0)$ and
$\eta_0=C_0 b/[(1-\beta V_0)(a+2H_0)]$.
For $w=f-C_0y-\eta_0(y-m_0)^2$, equation (2) gives
$$
 \begin{aligned}
 w'+aw
 &=C_0 y(H_0-h)-\eta_0[2(y-m_0)yh+a(y-m_0)^2]\\
 &\ge y(y-m_0)\left[\frac{C_0 b}{1-\beta V_0}
                  -\eta_0(a+2H_0)\right]=0 .
 \end{aligned}
$$
Here $0\le y-m_0\le y$. Thus $\liminf w\ge0$ by an integrating
factor. Along any sequence of times tending to infinity with $y\to M$,
let $\varepsilon\downarrow0$ after taking the lower limit to obtain
$$
 \liminf f\ \ge C M+\frac{Cb}{(1-\beta V)(a+2H)}(M-m)^2
 \ > C M
$$
along that sequence. If $E\ge0$, (1) and (3) give a strictly
positive lower bound for $S$ along every such sequence, with the same
positive margin from the square. Hence $h$ has a strictly negative
upper bound for all sufficiently late times sufficiently near $M$.
The observation above rules this out, so $E<0$ and $RU<1$.

### The weak lower comparison suffices

Choose $U_0>U$ close enough that $RU_0<1$. Eventually $y,f,z\le1+U_0$.
Let $J_0,B_0$ be $J,B$ evaluated at $U_0$. Then $h\ge-J_0$ and
(2) gives $(f-B_0 y)'+a(f-B_0 y)\le0$. Thus $\limsup(f-B_0 y)\le0$.
Along any sequence tending to the lower end, letting $U_0\downarrow U$
gives $\limsup f\le Bm$. If $T>0$, equations (1) and (3) give a
strictly positive lower bound on $h$ near $m$ on a tail. This is
impossible by the same observation. Thus $T\le0$, contradicting $E<0$.

Therefore $y\to1$. The linear filters give $f,z\to1$ and the affine
identity gives $x\to1$. This proves the assertion for the autonomous
model of [Gabriel (2015)](https://doi.org/10.3934/mbe.2015.12.789).
The argument was developed with OpenAI Codex and separately checked
by a Codex agent. No external review or Lean verification of this
argument is claimed.
