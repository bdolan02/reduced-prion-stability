# Global attraction through 13/16000

[bdolan02](https://github.com/bdolan02) · 14 December 2026 · AI-assisted mathematical research with OpenAI Codex (GPT-6)

**Theorem.** In the autonomous limiting equations of [Gabriel (2015)](https://doi.org/10.3934/mbe.2015.12.789), fix
$$
 \lambda=\mu=M_p=1,\qquad\delta=1/16384,\qquad\tau=1/8192,\qquad
 \omega=512,\qquad p=0.
$$
For every $0<\gamma\le13/16000$ the equilibrium $(4202496/257,1,1/514)$ is Lyapunov stable. Every solution from a strictly positive initial state is global forward and converges to this equilibrium.

This proof adds the **closed interval** $1/1250\le\gamma\le13/16000$ to the [previous result](../lower-gap/EXTENSION.md). The upper endpoint equals $0.0008125$. The proof uses neither the existence nor the location of a fold. We work on the line through the periodic example of [Taprooted](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453), using those scaled coordinates. All conclusions concern the reduced ODE.

## 1. What an obstruction would have to contain

The equations are
$$
 \dot V=1-\delta V-\tau V W^{1/\gamma}Q/(1+512Q),\quad
 \dot W=\gamma W\big(\tau V/(1+512Q)-W\big),\quad
 \dot Q=Q(W-1).
$$
Here $R_0=2$. Positivity, existence, compact forward closure in the open octant, uniqueness and local asymptotic stability follow for each fixed $\gamma>0$ from the comparisons and Hurwitz test in [the earlier proof, §1](../ten-thousand/EXTENSION.md). Consequently a solution which fails to converge would have a nonempty compact invariant omega-limit set disjoint from the equilibrium. Indeed an orbit accumulating at the locally attracting equilibrium converges to it. By invariant we mean that the flow takes the set onto itself for every time. Each of its points has an entire orbit in that set.

In §§1–3 we derive necessary conditions on **any** such compact invariant set $\mathcal K$ for $1/1250\le\gamma\le.000829$. This slightly larger upper limit is useful for [the threshold argument](../fold-threshold/THEOREM.md). The two-surface exclusion in §4 will only be used here through $13/16000$.

Put $m=1/128$, $l=1-m^2$ and write
$$
 x=\log(2W^{1/\gamma}Q),\quad y=\log(2Q),\quad
 X=(\tau V-1)/m,\quad E=e^x,\quad K=32768e^y,\quad H=X+mE,
$$
$$
 D=1+mK,\qquad G=128(e^{\gamma(x-y)}-1).
$$
This is a smooth change of variables on positive states. In **reverse** scaled time $s=-mt$,
$$
 x'=(K-X)/D,\quad H'=mH-1+lE,\quad
 y'=-G,\quad X'=mX-1+E(1+mX)/D. \tag{1}
$$
Use the [energy argument](../lower-gap/EXTENSION.md) with $M=\max_{\mathcal K}x$. Positivity gives $X>-128$ and the equation at a maximum of $H$ gives $X<H<128$. At a maximum of $x$ we necessarily have
$$
 X=K,\quad y<-\log 256<-5.5,\quad K+128E\ge128,\quad
 K(m+G)+E\ge1. \tag{2}
$$
The third condition follows by comparing $H$ to its minimum, which is at least $128(1-le^M)$. The last uses $x''\le0$. The third line of the [attracting neighborhood theorem](../first-loss/TRAP.md) applies since $3/4000<1/1250$. Its normalized coordinate $W^{1/\gamma}Q/Q_*$ is $257e^x$. Thus $257e^M>140$ and $M>-.61$.

Let
$$
 f(x)=e^x-x-1,\qquad\Phi(X)=X/m-\log(1+mX)/m^2,\qquad
 U=f(x)+\Phi(X),\qquad
 Z_e=U+X\max(-1,\min(1,x))/500 .
$$
We give details about compactness so that later use at equality does not require recurrence of every point.

* Where $X<0$ and $x\ge0$, both $x$ and $U$ increase in reverse time, using $U'=2mX^2/(1+mX)+K(E-1-mX)/D$. The first $X=0$ is reached in finite time because $x'\ge\min_{\mathcal K}(K/D)>0$ until then. At that time $U=f(x)\le f(M)$. At a negative minimum of $X$, (1) forces $x>0$. Monotonicity of $\Phi$ on the negative half of its domain therefore yields $\Phi(X)\le f(M)$ at **every** point with $X<0$.
* For $M>0$, follow (1) from a maximum down to $x=0$. While $x\ge0$ and $X\ge K$, $K'<0$ because $K<128$ there, and $X'\ge mX>0$. Hence this segment ends in finite time. The identity $U'+2mXx'/(1+mX)=K(E-1+mX)/D>0$ gives $f(M)<\Phi(128)<5028$. Also $f(8.525)>5029$. For $M\le0$, $f(M)\le f(-.625)<4$. In particular
$$
 -.625<M<8.525,\qquad f(M)<5028,\qquad X>-76 . \tag{3}
$$
The last bound follows from $\Phi(-76)>5028$.
* Where $y\le-18$ and $Z_e\ge2$, the [clamped energy estimate, §2](../ten-thousand/EXTENSION.md) gives strict decrease in forward time, including at corners. It uses $K<.0005$ and the bounds on $X,H$. Every nonempty compact invariant subset of $\mathcal K$ contains a point with $y>-18$. Otherwise at a maximum of $y$ one has $x=y\le-18$, so $Z_e>16$ somewhere. At a maximum of $Z_e$ strict forward decrease along the entire orbit contradicts maximality by considering slightly earlier times. The same reasoning applies to the backward limit set of each point, which is nonempty, compact and invariant.

Thus every $y<-18$ has a preceding contact $y=-18$ in forward time. At the last such contact the derivative gives $A=x\le-18$. Write
$$
 B=H,\quad u_0=B-me^A,\quad Z_0=f(A)+\Phi(u_0)-u_0/500.
$$
Call a contact **admissible** when $A\le-18$ and $f(M)\le Z_0$. For $M\le3$ every such preceding contact is admissible by convexity, since $\max(f(-.625),f(3))<17-128/500<Z_0$. For $M>3$, a maximum with $y<-18$ has $X=K>0$ and $Z_e\ge f(M)>2$. Strict forward decrease above 2 makes its preceding contact admissible too. In particular, after excluding admissible contacts, every maximum has $y\ge-18$, and if $M\le3$ then $y\ge-18$ throughout $\mathcal K$.

## 2. Height, energy and range of contacts

Set $a=.000829$ and $c=-79/16$. The height comparison in [the preceding proof, §2](../lower-gap/EXTENSION.md) applies with $u=x+\log257,\ v=y+\log257,\ \nu=\log(257/256)$. In fact at a maximum $v_0>\nu$ one has $u=v_0$. In reverse time while $v>\nu$, one has $u'\ge128\tanh((v-\nu)/2)$ from $X<128$, $u\ge v_0\ge v$, and $0\le-v'\le128\cdot1.02\,\gamma u$ from $u<14.1$. With $J(t)=\int_0^t\tanh(s/2)\,ds$, the function $J(v-\nu)+1.02\,\gamma u^2/2$ is nondecreasing. At the end $v=\nu$ or $v$ tends to $\nu$ by boundedness of $u$. It follows that $J(v_0-\nu)\le1.02a(14.1)^2/2$.

For $s\ge0$ the inequalities $\tanh s\le s$ and $(\tanh s)'\ge1-s^2$ give
$$
 J(.6)\ge .6^2/4-.6^4/96>1.02a(14.1)^2/2.
$$
Consequently $y<.6-\log256<c$ throughout the set, also if $v_0\le\nu$. In particular $K<236<284$ and $126m-1+e^c<0$.

If $B\le-52$ at an admissible contact, $X\le-52$ up to $x=0$ in reverse time, by $X'\le2mX$ for $x\le0$. There $52\le x'\le128$. The rise in $U$ is at least
$$
 \frac{18}{128}\left(\frac{2m\,52^2}{1-52m}
          -\frac{284(1-52m)}{1+284m}\right)>128/500 .
$$
At $x=0$ this gives $U>Z_0\ge f(M)$, contradicting §1.

For the other edge we need the following integrated comparison. Suppose $\Phi(-L)>f(M)$, $0<L<128$, and write $z=L/128$. Then $H>X>-L$. For $x\le x_U<y_L\le y$ and $y_L<Y\le c$, set $d_0=y_L-x_U$, $0<g\le\gamma$. A sufficient condition for reaching $y\ge Y$ with $x<y$ in finite reverse time is
$$
 g d_0^2(1/2+gd_0/6)>z(Y-y_L)+(1-z)\log(1+256e^Y). \tag{4}
$$
The initial point is allowed. For $d=y-x>0$ let $\Psi(d)=(e^{\gamma d}-1-\gamma d)/\gamma$. Then $y'>0$ and $d(y+\Psi)/dy=e^{\gamma d}(1+mX)/D\ge (1-z)/D$. Integrate using the primitive $y-\log(1+256e^y)$ of $1/D$. The right side of (4) bounds the possible loss of $\Psi$ up to $Y$ and the left side bounds the initial $\Psi$ from below. The strict margin prevents $d$ or $y'$ from approaching zero. Any starting bound $H\le h\le126$ persists along this segment, since at $H=h$ the derivative is at most $126m-1+e^c<0$.

At a contact with $A\le-160$ take $g=1/1250$, $L=76$, $Y=c$. The left side for $d_0=142$ is $9809786/1171875$ and the right side is at most
$$
 (76/128)(c+18)+(52/128)(17/16)=131/16
$$
since $\log(1+256e^c)<17/16$. This would reach the impossible height $c$.

## 3. The speed comparison

For any upper bound $M_0$ with $2\le M_0\le8.53125$ and $M\le M_0$, consider $H\le h$, $y\ge Y$, $-20\le b<Y<c$. Set $k=32768 e^b$, $D_b=1+mk$, $P=M_0-b$, $V_b=\sqrt{2le^{M_0}/D_b}$, and let $\gamma\le a_+\le a$. A point satisfying these conditions is impossible when
$$
 k>h,\qquad (k-h)^2>2D_b le^{M_0},\qquad
 (Y-b)V_b>132a_+\big(P^2/2+1.39P\big). \tag{5}
$$
Indeed while $y\ge b$ and $H<k$, (1) gives $x'\ge(k-H)/D_b$ and $H'\le le^x$. Hence $d((k-H)^2/(2D_b))/dx\ge-le^x$. This gives a strictly positive speed lower bound and, for $x<M_0$, the bound $V_b\sqrt{1-e^{x-M_0}}$. Only the part $x>y$ can lose height. Here $0<x-y\le x-b<30$ and $G\le132a_+(x-b)$ since $128e^{30a}<132$. Integrating from $b$ to $M_0$ bounds the loss by the right side of the last inequality divided by $V_b$, using
$$
 \int_0^\infty\big((1-e^{-s})^{-1/2}-1\big)\,ds=2\log 2<1.39 .
$$
Thus exit through $b$ is impossible and the orbit would pass $M_0$ in finite time. One may apply (5) directly or after (4) with the persistent upper bound on $H$.

## 4. Finite proof on the requested strip

The two closed starting surfaces, each times $32\le q=40000\gamma\le32.5$, are

1. contacts $(A,B)\in[-160,-18]\times[-52,128]$ with $(x,H,y)=(A,B,-18)$,
2. maxima $(M,y)\in[-.625,9]\times[-18,-5.5]$ with $H=K+me^M$.

The [primary program](cover.cpp) follows (1) with [validated Taylor steps](VALIDATION.md). Here and in the [second implementation](rescaled/README.md), a terminal box requires a strict contradiction or a transfer to an already excluded case.

| Code | Certified reason |
|---|---|
| 1 | The proposed maximum violates (2) or (3), or has $H>128$. |
| 2 | From a maximum, $x$ has exceeded its initial value. From a contact, $H<0$ and $\Phi(H)>Z_0$, contradicting $\Phi(H)\le\Phi(X)\le f(M)\le Z_0$. |
| 3 | $H>128$ or $H\le-L$. |
| 4 | $y\ge c$. |
| 5 | (5) applies at the current point. |
| 6 | (4) leads to a point where (5) applies. |
| 8 | (4) forces $y\ge c$. |
| 9 | From a contact, $x>0$ and $f(x)>Z_0\ge f(M)$, contradicting $x\le M$. |
| 10 | From a maximum with $M\le3$, $y<-18$ forces an independently excluded admissible contact. |

The [contact comparisons in §5 of the previous argument](../lower-gap/EXTENSION.md) use $u_0>-64$ and the exact identity $\Phi(u)=u^2\int_0^1 t/(1+mut)\,dt$. They require no parameter-dependent smallness. Code 7 is unused. The three contact roots are excluded without transfers. The seven maximum roots are then excluded, including 281 transfers. The [replay](verify.py) checks all 20,036 terminal boxes and the exact subdivisions. A [different clock and arithmetic](rescaled/README.md) give 19,252 terminal boxes. Thus no such $\mathcal K$ exists. The compactness argument and the earlier joined interval prove the theorem.

