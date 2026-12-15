# Analytical bounds for the right-hand strip

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

Assume the hypotheses of the [maximum lemma](TRAP.md). All statements here hold on the closed interval $g=.00213\le\gamma\le h=.00214$. They also hold with $h=.0025$ using the indicated replacement constants and the extended row of that lemma. These are necessary conditions and conditional tests for an entire compact invariant set. No integration or exclusion of all recurrent sets is asserted.

The method follows [upper-strip, §§1–3](../upper-strip/EXTENSION.md), [lower-gap, §§3–5](../lower-gap/EXTENSION.md), and [ten-thousand, §2](../ten-thousand/EXTENSION.md). The ODE is Gabriel's and the chart and fixed parameters follow Taprooted. Numerical bounds below are for the present interval.

## 1. Bounds on the maximum and the energy

Use the chart
$$
 m=1/128,\quad l=1-m^2,\quad x=\log(2W^{1/\gamma}Q),\quad y=\log(2Q),\quad
 X=(\tau V-1)/m,\quad H=X+mE,
$$
$$
 E=e^x,\quad K=32768e^y,\quad D=1+mK,\quad G=128(e^{\gamma(x-y)}-1).
$$
Here $D$ is the chart denominator, rescaled from the normalized denominator in the maximum lemma. In reverse scaled time $s=-mt$, substitution gives
$$
 x'=(K-X)/D,\quad y'=-G,\quad H'=mH-1+lE,\quad
 X'=mX-1+E(1+mX)/D.                                           \tag{1}
$$
All points of the nonempty compact invariant set $\mathcal K$, disjoint from equilibrium, lie on complete trajectories in this set. Positivity gives $X>-128$. At a maximum of $H$ its derivative vanishes, so $X<H<128$ throughout. By [TRAP.md](TRAP.md), $M=\max x>-.61$. At any maximum of $x$,
$$
 X=K,\quad y<-\log256<-5.5,\quad K+128E\ge128,\quad K(m+G)+E\ge1.    \tag{2}
$$
The first two follow from $x'=0$ and $X<128$, the third by comparison with $\min H\ge128(1-le^M)$, and the fourth by $x''\le0$.

Put
$$
 f(x)=e^x-1-x,\qquad \Phi(X)=X/m-\log(1+mX)/m^2,\qquad U=f(x)+\Phi(X).
$$
Differentiation gives
$$
 U'=\frac{2mX^2}{1+mX}+\frac{K(E-1-mX)}D,\qquad
 U'+\frac{2mX}{1+mX}x'=\frac{K(E-1+mX)}D.                   \tag{3}
$$
For $X<0,\ x\ge0$, $U'>0$, $x'\ge\min_{\mathcal K}K/D>0$ until $X=0$, which is reached in finite time by boundedness of $x$. Thus $U\le f(M)$ if $X\le0,\ x\ge0$. If $X$ attains a negative minimum then (1) forces $x>0$ there. Since $\Phi$ decreases on $(-128,0]$, this proves $\Phi(X)\le f(M)$ at every negative $X$.

If $M>0$, follow (1) from a maximum until $x=0$. While $x\ge0,\ X\ge K$, $K<128$ gives $K'=-GK<0$, and $X'\ge mX>0$. Thus $X\ge K$ persists until $x=0$, reached in finite time as $X<128$. Here $x'\le0$ so the second identity in (3) gives $U'>0$. Hence $f(M)<\Phi(128)<5028$. If $M\le0$ then $f(M)\le f(-.625)<1$. Using $f(8.525)>5029,\ \Phi(-76)>5028$ gives
$$
               -.625<M<8.525,\quad f(M)<5028,\quad -76<X<H<128.      \tag{4}
$$

More precisely, if $M\le M_0$ one can round $M_0$ upward in this table for $L$ with $\Phi(-L)>f(M)$, hence $H>X>-L$. This uses convexity on $[-.625,M_0]$, $f(2)>1$, and the bound 5028 for the last columns. The [script](trap19.py) rechecks the full table using a lower bound for the logarithm from the first 16 positive terms of $2\operatorname{atanh}((a-1)/(a+1))=\log a$ for $a>1$.

| $M_0$ | 2 | 2.5 | 3 | 3.5 | 4 | 4.5 | 5 | 5.5 | 6 | 6.5 | 7 | 7.5 | 8 | 8.5 | 9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $L$ | 3 | 5 | 6 | 8 | 10 | 13 | 17 | 21 | 27 | 33 | 42 | 52 | 63 | 76 | 76 |

## 2. Contacts at $y=-28$

Let $\chi(x)=\max(-1,\min(x,1))$, $Z=U+X\chi(x)/500$. For $y\le-28,\ Z\ge2$, $Z$ strictly decreases **forward**. Write dots here for derivatives in forward scaled time $-s$, and note $K<.0005$ even for $y\le-18$. For $x\ge0$, $\dot X\le2$, and for $x\le0$, $\dot X\ge-2mX$, so $\chi\dot X\le2$.

* If $|X|\ge1$, the first term in $\dot U$ is at most $-X^2/128$. All other terms in $\dot Z$ sum to at most $.001+2/500+1.0005X^2/500<X^2/128$, since $|\dot x|\le |X|+K$ and $0\le\chi'\le1$.
* If $|X|\le1,\ |x|\le1$, then $\Phi(X)\le X^2/[2(1-m)]$ and $Z<2$. With $|X|\le1$ and $x>1$, both $1+mX-E$ and $\dot X$ are negative. For $x<-1$, $\dot X>.6$ and $.6/500>.0005(1+m)$. This proves the claim also in the remaining cases.

The clamp is Lipschitz, with both one-sided slopes allowed at corners. Integrating the almost everywhere estimates suffices.

Every nonempty compact invariant subset of $\mathcal K$ contains a point with $y>-28$. Otherwise a maximum of $y$ has $x=y\le-28$, whence $Z>26$. At a maximum of $Z$ consider slightly earlier times on the entire trajectory to contradict strict decrease. Apply this observation to the backward limit set of any point with $y<-28$. It is compact, invariant and nonempty, so there is a last preceding contact $y=-28$ in forward time. At that contact
$$
 A=x\le-28,\qquad B=H,\qquad u_0=B-me^A,\qquad
 Z_0=f(A)+\Phi(u_0)-u_0/500>27-128/500.
$$
The inequality on $A$ uses the sign of the forward derivative of $y$.

A contact with $A\le-28$ is **admissible** if $f(M)\le Z_0$. Along the excursion below $-28$ the energy cannot exceed $Z_0>2$. Thus, with $C=3.375$,

* if $M\le C$, then any such contact is admissible by $\max(f(-.625),f(C))<24.85<27-128/500$.
* if $M>C$, a maximum with $y<-28$ has $X=K>0,\ Z\ge f(M)>2$ and therefore an admissible preceding contact.
* for any $M$, a point with $y<-28,\ Z\ge f(M)$ gives an admissible preceding contact. A sufficient test is
$$
 f(x)+X^2[1/2-mX/3+(mX)^2/4-(mX)^3/5]-.26>f(M).                \tag{5}
$$
Indeed $|X|/500<.256$ and the bracket times $X^2$ is a lower bound on $\Phi(X)$ by geometric division in $\Phi(X)=X^2\int_0^1t/(1+mXt)\,dt$. The fourth-order remainder has nonnegative integrand.

Thus after excluding admissible contacts one may restrict **maxima** to $y\ge-28$. Only after $M\le C$ has also been established can one infer the same bound for all points solely from that exclusion.

## 3. Height and admissible contact rectangles

Write $u=x+\log257,\ v=y+\log257,\ \nu=\log(257/256)$. If $v_0=\max v>\nu$, then $u=v_0$ at a maximizer. Following (1) while $v>\nu$, $X<128$ yields
$$
 u'\ge128\tanh((v-\nu)/2),\quad u\ge v_0\ge v,\qquad
 0\le-v'\le128\cdot1.02\gamma u.
$$
The last inequality uses $u<8.525+5.57<14.1$ and the increasing secant $(e^{14.1h}-1)/(14.1h)<1.02$. Set $J(t)=\int_0^t\tanh(z/2)\,dz$. Then $J(v-\nu)+1.02\gamma u^2/2$ is nondecreasing. The segment reaches $v=\nu$ or $v\to\nu$, since any higher limit would imply unbounded $u$. Consequently $J(v_0-\nu)\le1.02h(14.1)^2/2$. As $\tanh t\le t$ for $t\ge0$, $(\tanh t)'\ge1-t^2$, and
$$
 J(t_0)\ge t_0^2/4-t_0^4/96>1.02h(14.1)^2/2,\quad
 t_0=1\ \text{for }h=.00214,\quad t_0=1.04\ \text{for }h=.0025.
$$
This gives $y<t_0-\log256<c=-4.5$ throughout, also if $v_0\le\nu$. In particular
$$
       K<365,\qquad 126m-1+e^c<0,\qquad\log(1+256e^c)<11/8.       \tag{6}
$$

An admissible contact with $B\le-52$ forces $X\le-52$ until $x=0$ in reverse time. Indeed $X'\le2mX$ for $x\le0$, and $52\le x'\le128$ while $X\le-52$. The rise in $U$ by (3) is at least
$$
 \frac{28}{128}\left(\frac{2m52^2}{1-52m}
       -\frac{365(1-52m)}{1+365m}\right)>3.257>128/500.
$$
At $x=0$ this gives $U>Z_0\ge f(M)$, contradicting §1.

To treat very negative $A$, the following comparison is useful throughout the flow. Suppose $H>X>-L$ on the whole set for some $0<L<128$ and put $z=L/128$. At a point with $x\le x_U<y_L\le y,\ y_L<Y\le c$, put $d_0=y_L-x_U$. For any $0<g_0\le\gamma$, a sufficient test for reaching $y\ge Y,\ x<y$ in finite reverse time, allowing time zero, is
$$
 g_0d_0^2(1/2+g_0d_0/6)>
 z(Y-y_L)+(1-z)\log(1+256e^Y).                                    \tag{7}
$$
In fact for $d=y-x>0,\ \Psi(d)=(e^{\gamma d}-1-\gamma d)/\gamma$, direct differentiation gives $y'=128(1-e^{-\gamma d})>0$ and
$$
                  \frac{d(y+\Psi)}{dy}=\frac{e^{\gamma d}(1+mX)}{D}\ge\frac{1-z}{D}.
$$
Integrate using the primitive $y-\log(1+256e^y)$ for $1/D$. The loss in $\Psi$ is at most the right side of (7), while the initial value is at least the left side by positive Taylor terms. Hence $d$ and $y'$ stay bounded away from zero until the goal is reached. Any initial upper bound $H\le h_0\le126$ persists on that segment since at $H=h_0$ we have $H'\le126m-1+e^c<0$.

At $A\le-143$ take $L=76,\ g_0=g,\ Y=c,\ y_L=-28,\ x_U=-143$. Then $d_0=115$ and the left side is exactly $15.23463463125$, whereas the right side is below
$$
              (76/128)\cdot23.5+(52/128)(11/8)=14.51171875.
$$
This would reach the impossible height $c$. No admissibility assumption is needed for this $A$ bound.

Consequently the two closed rectangles for testing are

1. $y=-28,\ (A,B)\in[-143,-28]\times[-52,128]$ for admissible contacts,
2. $H=K+me^M,\ (M,y)\in[-.625,9]\times[-28,-5.5]$ for maxima after the contact exclusion.

The first rectangle cannot rely on transfers to the second. In the first rectangle $u_0>-64$, so
$$
 Z_0\le f(A)-u_0/500+u_0^2[1/2-mu_0/3+(mu_0)^2/2]
$$
by the integral formula below (5) and $1+mu_0t>1/2$ for $0\le t\le1$. A certified upper bound $P_0$ for $Z_0$ implies $e^M\le P_0+1+M$, so $M\le z_0$ can be improved to any $z_1$ with $e^{z_1}>P_0+1+z_0$. Also wherever $H<0$ along this trajectory,
$\Phi(H)\le\Phi(X)\le f(M)\le Z_0$. Writing $r=(H-u_0)/(1+mu_0),\ z=-mr$ gives
$$
 \Phi(H)-\Phi(u_0)=r u_0+\Phi(r)\ge r u_0+r^2(1/2+z/3+z^2/4+z^3/5).
$$
Here $1+mr=(1+mH)/(1+mu_0)>0$ and the same geometric remainder is nonnegative. This gives a lower estimate to contradict $\Phi(H)\le Z_0$. For $x>0$, $f(x)>Z_0$ likewise contradicts $x\le M$.

## 4. Two speed tests

Suppose $M\le M_0$, $2\le M_0\le8.53125$. At a point with $H\le h_0,\ y\ge Y$, set
$$
 -28\le b<Y<c,\qquad k=32768e^b,\quad D_b=1+mk,\quad
 P=M_0-b<37,\quad V_b=\sqrt{2le^{M_0}/D_b},\quad
 R=(k-h_0)^2-2D_b le^{M_0}.
$$
Take $\gamma\le a_+\le h$. A contradiction follows from $k>h_0,\ R>0$ and **either** of
$$
  (Y-b)V_b>140a_+(P^2/2+1.39P),\qquad
  (Y-b)\sqrt R>140a_+D_bP^2/2.                                      \tag{8}
$$

Continue in reverse time while $y\ge b,\ H<k,\ x\le M_0$. Since $(K-X)/(1+mK)$ increases in $K$ for $X>-128$,
$$
 x'\ge(k-H)/D_b>0,\qquad H'\le le^x,\qquad
 \frac{d}{dx}\frac{(k-H)^2}{2D_b}\ge-le^x.
$$
Thus $(k-H)^2\ge R+2D_b l(e^{M_0}-e^x)$. In particular $H<k$ persists, $x'\ge\sqrt R/D_b$, and $x'\ge V_b\sqrt{1-e^{x-M_0}}$. Only where $x>y$ can $y$ fall. There $0<x-y\le x-b<37$, and
$$
            -y'\le140a_+(x-b)
$$
by $128e^{37h}<140$ for the main row. For the extended row the more precise secant $128(e^{37h}-1)/(37h)<135<140$ works, also valid for the main row.

The constant speed bound gives a total possible loss at most $140a_+D_bP^2/(2\sqrt R)$. Using instead the variable speed gives a loss at most
$$
 \frac{140a_+}{V_b}\int_b^{M_0}\frac{x-b}{\sqrt{1-e^{x-M_0}}}\,dx
 \le \frac{140a_+}{V_b}(P^2/2+2P\log2).
$$
For the last inequality subtract 1 from the reciprocal square root, bound its remaining coefficient by $P$, and substitute $w=\sqrt{1-e^{-s}}$ to get
$\int_0^\infty((1-e^{-s})^{-1/2}-1)\,ds=2\log2<1.39$.
Either strict inequality in (8) rules out exit through $b$. The positive speed floor then forces passage beyond $M_0$, a contradiction. These tests apply directly or after (7), using the persistent bound $h_0\le126$ in the latter case.

## 5. A peak test and a projection bound

Assume $M\le A_0\le3.375,\ x\ge2,\ y\le-10,\ v_*=x'>0$. Then
$$
                             x+v_*^2/88\le A_0.                     \tag{9}
$$
On the segment where $v_*>0$, $x$ increases and $y$ decreases. We have $X<K<128$, $0<1-mv_*=(1+mX)/D<1$ and
$$
 v_*'=[1-mX-(1-mv_*)(E+KG)]/D\ge -(E+KG).
$$
At fixed $x,\gamma$ the product $KG$ increases with $y$ here, since the sign of its derivative is that of $(1-\gamma)e^{\gamma(x-y)}-1$, positive by $x-y\ge12$, $(1-h)12>1$, and $e^s\ge1+s$. It increases with $x,\gamma$ as well. Thus
$$
 E+KG\le e^{3.375}+32768e^{-10}\cdot128(e^{13.375h}-1)<36<44 .
$$
From initial speed $v_0>0$ the segment therefore persists at least until $v_0/44$, with speed at least $v_0-44s$ for elapsed time $s$. Integration proves (9). In particular there is no lower restriction on $y$ for this test.

For a point with $d=|x+1|<.07,\ -8<H<-4,\ -12.89<y<-7.11$, there is a crossing $x=-1$ in one of the two time directions (time zero allowed), at time distance at most $d$, with both $H,y$ displaced by at most $d$. Indeed on
$$
 -1.07\le x\le-.93,\quad -8.07\le H\le-3.93,\quad -12.96\le y\le-7.04
$$
we have $X=H-me^x<-3.93,\ X>-128$, so $x'>3.93$. Moreover $-1<H'<0$ by $l e^{-1.07}>8.07m$, and $|y'|\le128(e^{12.03h}-1)<3.5$ in the main row, or $<3.92$ in the extended row. Until the crossing the elapsed time cannot exceed $d/3.93$. Neither $H$ nor $y$ can leave the enlarged box that quickly. This projection gives existence of a nearby crossing. Identifying a particular return or minimizing a functional there would require separate arguments.

## 6. Verification and scope

All strict numerical inequalities that need exponential or logarithmic evaluation use the rational estimates in [trap19.py](trap19.py) as described in [TRAP.md](TRAP.md). See [main.out](main.out) and [extended.out](extended.out). This proof justifies analytical bounds associated with energy, contact, speed, peak and short projection tests, including the constant speed variant in (8) and the transfer (5). It does not certify any parameter sweep, Taylor implementation, marked return dynamics, threshold location or global convergence theorem.
