# Closing the lower interval of global attraction

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

**Theorem.** In the positive autonomous limiting system of [Pierre Gabriel](https://doi.org/10.3934/mbe.2015.12.789) fix
$$
 \lambda=\mu=M_p=1,\qquad\delta=1/16384,\qquad
 \tau=1/8192,\qquad\omega=512,\qquad p=0.
$$
For every
$$
 \boxed{0<\gamma\le 1/1250}
$$
the equilibrium $e=(4202496/257,1,1/514)$ is Lyapunov stable and every positive solution exists globally forward and converges to it.

We prove the new closed segment $1\le131328\gamma\le53/4$ by a computer-assisted argument. It meets the [energy theorem](../periodic-fold/ENERGY.md) at $1/131328$ and overlaps the [previous joined interval](../ten-thousand/EXTENSION.md) since $53/525312>1/10000$. This closes the entire gap between them. The earlier theorems are inputs. The proof below concerns the fixed parameter line through [Taprooted's periodic example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). The example and the scaled coordinates are due to Taprooted.

**First failure.** By [existence of the least failure](../witness-line/TRANSITION.md) and the [periodic solution at the fold](../periodic-fold/PROOF.md), the least exponent $\gamma_*$ on this line where global attraction fails now satisfies
$$
 \boxed{1/1250<\gamma_*\le\gamma_f<0.000828765891437608503155.}
$$
This leaves a window of width less than $0.000028765891437608503155$. The right endpoint $\gamma_f$ is included as a possibility. We do not prove equality, monotonicity of global attraction, or that an earlier obstruction must be periodic.

## 1. The two surfaces to be excluded

On this line the equations are
$$
 \dot V=1-\delta V-\tau V W^{1/\gamma}Q/(1+512Q),\quad
 \dot W=\gamma W(\tau V/(1+512Q)-W),\quad
 \dot Q=Q(W-1).
$$
Here $R_0=2$. The positive equilibrium has $W=1$, $\tau V=1+512Q$ and $\delta V+Q=1$. The positive solutions have compact forward closure inside the open octant, and the equilibrium is locally asymptotically stable. These results for each fixed positive $\gamma$ are proved in [Section 1 of the previous theorem](../ten-thousand/EXTENSION.md) by direct comparisons and the strict cubic Hurwitz inequalities. Smoothness gives uniqueness. A nonconvergent orbit could not accumulate at the locally attracting equilibrium. Its omega-limit set would contain a nonempty compact minimal invariant set $\mathcal K$ disjoint from that point. Every point of $\mathcal K$ lies on an entire orbit in $\mathcal K$ with both forward and backward limit sets equal to $\mathcal K$.

Use [the previous chart and energy estimates](../ten-thousand/EXTENSION.md) with
$$
 m=1/128,\quad l=1-m^2,\quad x=\log(2W^{1/\gamma}Q),\quad y=\log(2Q),
 \quad X=(\tau V-1)/m,
$$
$$
 E=e^x,\quad K=32768e^y,\quad D=1+mK,\quad H=X+mE,\quad
 G=128(e^{\gamma(x-y)}-1),\quad M=\max_{\mathcal K} x .
$$
Primes in this proof denote **reverse** scaled time $s=-mt$. Thus
$$
 x'=(K-X)/D,\qquad H'=mH-1+lE,\qquad
 y'=-G,\qquad X'=mX-1+E(1+mX)/D. \tag{1}
$$

Throughout $\mathcal K$, $-128<X<H<128$, using positivity of $V$ and $H'=0$ at a maximum of $H$. At a maximum of $x$,
$$
 X=K,\qquad y<-\log256<-5.5,\qquad
 K+128E\ge128,\qquad K(m+G)+E\ge1. \tag{2}
$$
For the third inequality compare $H$ there with its minimum, at least $128(1-le^M)$. For the fourth use $x''\le0$. The first row of the [earlier attracting neighborhood theorem](../first-loss/TRAP.md) applies throughout the new interval. It gives $257e^M>3.86$ because the normalized second coordinate there is $W^{1/\gamma}Q/Q_*=257e^x$. Thus $M>-4.2$.

Write
$$
 f(x)=e^x-x-1,\qquad \Phi(X)=X/m-\log(1+mX)/m^2,
 \quad U=f(x)+\Phi(X),\qquad
 Z=U+X\max(-1,\min(x,1))/500 .
$$
We recall the uses and scope of the energy estimates in [Section 2 of the previous proof](../ten-thousand/EXTENSION.md). Their identities are independent of the lower exponent cutoff.

* By (1), $U'=2mX^2/(1+mX)+K(E-1-mX)/D$. While $X<0$ and $x\ge0$, both $x$ and $U$ increase in reverse time until $X=0$, reached by recurrence near (2). Thus $U\le f(M)$ there. At a negative minimum of $X$, the equation $X'=0$ forces $x>0$. Since $\Phi$ decreases on $(-128,0]$, it follows that $\Phi(X)\le f(M)$ everywhere that $X<0$.
* If $M>0$, start at a maximum and follow (1) until $x=0$. While $x\ge0$ and $X\ge K$, we have $K'<0$, $X'\ge mX>0$. This segment reaches $x=0$ in finite time since $X<128$. Here $U'+2mXx'/(1+mX)=K(E-1+mX)/D>0$. Thus $f(M)<\Phi(128)<5028$. Since $f(8.525)>5029$, we have $M<8.525$. For $M\le0$ we have $f(M)\le f(-4.25)<4$. In all cases
$$
 -4.25<M<8.525,\qquad f(M)<5028 . \tag{3}
$$
* Where $y\le-18$ and $Z\ge2$, $Z$ strictly decreases **forward**. The proof uses $K<.0005$, the two slopes at the corners of the clamp and the displayed energy identity. It only requires the bounds on $X,H$ above. Some point has $y>-18$. Otherwise a maximum of $y$ would have $x=y\le-18$ and $Z>16$, contradicting the strict decrease at a maximum of $Z$.

For a point with $y<-18$ take the nearest preceding contact with $y=-18$ in forward time. Such a contact exists by recurrence. At it $x=A\le-18$ by the sign of the forward derivative of $y$. Put
$$
 B=H,\qquad u_0=B-me^A,\qquad Z_0=f(A)+\Phi(u_0)-u_0/500 .
$$
Call a contact with $A\le-18$ **admissible** when $f(M)\le Z_0$. Always $Z_0>17-128/500$.

If $M\le3$, convexity gives $f(M)\le\max(f(-4.25),f(3))<17-128/500$. Thus any point below $-18$ in $y$ forces an admissible contact. If $M>3$ and a maximum has $y<-18$, there $X=K>0$ and $Z\ge f(M)$. The forward decrease above level 2 implies $Z\le Z_0$ from contact to that maximum. This too forces an admissible contact. Both statements include the possible equality $f(M)=Z_0$.

## 2. Height and crossing bounds

Suppose $M\le M_0$ where $2\le M_0\le8.53125$. Let $a_+$ be a certified upper bound on $\gamma$, below $.000102$ as in the [validation](VALIDATION.md). Write $u=x+\log257$, $v=y+\log257$ and $\nu=\log(257/256)$ in the height comparison. At a maximum $v_0>\nu$, $u=v_0$. Going backwards in physical time while $v>\nu$, (1) gives
$$
 u'\ge128\tanh((v-\nu)/2),\qquad
 0\le-v'\le128\cdot1.02\,\gamma u
$$
since $u\ge v_0\ge v$ and $u\le M_0+\log257<14.1$. The limiting level is $\nu$ if the segment is infinite, by boundedness of $u$. Hence for $J(t)=\int_0^t\tanh(s/2)\,ds$,
$$
 J(v_0-\nu)\le1.02\,a_+(M_0+\log257)^2/2 .
$$
Indeed $J(v-\nu)+1.02\,\gamma u^2/2$ is nondecreasing on this segment. Since $J(t)\ge t^2/4-t^4/96\ge.249 t^2$ for $0\le t\le.24$, taking $t=.21$ gives $y<.21-\log256<-5.3125$. This also holds if $v_0\le\nu$. A sharper ceiling $c$ is valid whenever
$$
 -5.545<c<-5.3125,\qquad
 0<t\le c+\log256,\quad t<.24,\quad
 t^2>2.06\,a_+(M_0+\log257)^2. \tag{4}
$$
Then $y<c$ everywhere, since $.249\cdot 2.06>1.02/2$.

Now $K<162<284$. At an admissible contact, $B\le-52$ would force $X\le-52$ until the first $x=0$ in reverse time. Indeed $X'\le2mX$ while $x\le0$. Also $52\le x'\le128$, so the time to reach zero is at least $18/128$ and finite. The increase in $U$ is at least
$$
 \frac{18}{128}\left(\frac{2m\,52^2}{1-52m}
       -\frac{284}{1+284m}(1-52m)\right)>128/500 .
$$
At $x=0$ this gives $U>Z_0$, contrary to $U\le f(M)\le Z_0$.

For $d=y-x$ use the exact coordinate identity from [the previous proof](../ten-thousand/EXTENSION.md),
$$
 T=y+\Psi_\gamma(d),\qquad
 \Psi_\gamma(d)=\frac{e^{\gamma d}-1-\gamma d}{\gamma},
 \qquad T'=(e^{\gamma d}-1)\frac{128+X}{D}.
$$
The extrema of $T$ and $y$ on $\mathcal K$ agree, since an extremum of either requires $d=0$. At a contact with $d\ge1830$ we would have
$$
 \Psi_\gamma(d)\ge\gamma d^2(1/2+\gamma d/6)>12.8,\qquad T>-5.2,
$$
which is impossible. Consequently **two closed rectangles suffice**, each times the full scaled exponent interval $[1,53/4]$.

1. Admissible contacts have $(A,B)\in[-1848,-18]\times[-52,128]$, $y=-18$.
2. After excluding these contacts, maxima have $(M,y)\in[-4.25,9]\times[-18,-5.5]$, $H=K+me^M$.

The first exclusion must stand on its own. Only the second can make use of the implication to an admissible contact.

## 3. A comparison that retains growth of the coordinate $T$

Let $0<L<128$ satisfy $\Phi(-L)>f(M)$. The negative-$X$ estimate gives $H>X>-L$ throughout $\mathcal K$. We always have the choice $L=76$ by (3). The [rational checks](bounds.py) verify smaller choices using upper bounds $M_0$ on $M$.

| Upper bound on $M$ | 2 | 2.5 | 3 | 3.5 | 4 | 4.5 | 5 | 5.5 | 6 | 6.5 | 7 | 7.5 | 8 | All |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $L$ | 3 | 5 | 6 | 8 | 10 | 13 | 17 | 21 | 27 | 33 | 42 | 52 | 63 | 76 |

Suppose a current enclosure has $x\le x_U<y_L\le y$ with $y_L<Y\le-5.3125$. Put $d_0=y_L-x_U$, $z=L/128$, and let $0<g\le\gamma$. A sufficient condition for reaching $y\ge Y$ with $x<y$ in finite reverse time is
$$
 g d_0^2(1/2+g d_0/6)>
 z(Y-y_L)+(1-z)\log(1+256e^Y). \tag{5}
$$
The starting point itself is allowed. Indeed if $y<Y$, while $d>0$ we have $y'>0$ and
$$
 \frac{dT}{dy}=\frac{e^{\gamma d}(1+mX)}D\ge\frac{1-z}{D}.
$$
A primitive of $1/D$ is $y-\log(1+256e^y)$. Starting at $y_i$ with $\Psi_i=\Psi_\gamma(d_i)$, integration gives
$$
 \Psi_\gamma(d)\ge\Psi_i-z(y-y_i)
    -(1-z)\big[\log(1+256e^y)-\log(1+256e^{y_i})\big].
$$
Since $\Psi_i$ dominates the left side of (5), the strict margin bounds $\Psi_\gamma(d)$ away from zero up to $Y$. Thus $d$ stays positive and bounded away from zero. The speed $y'=128(1-e^{-\gamma d})$ cannot approach zero. Along this segment an initial upper bound $H\le h\le126$ persists, since at $H=h$ we have $H'\le126m-1+e^{-5.3125}<0$. This last property is essential when applying the next test at $Y$.

## 4. Speed comparison with a variable floor

Suppose $M\le M_0$ as above, $H\le h$, $y\ge Y$, and $-20\le b<Y<-5.3125$. Here $b$ is a trial level. Define $k=32768 e^b$, $D_b=1+mk$, $V_b=\sqrt{2le^{M_0}/D_b}$ and $P=M_0-b$. A point satisfying these conditions is impossible if
$$
 k>h,\qquad (k-h)^2>2D_b l e^{M_0},\qquad
 (Y-b)V_b>129a_+\big(P^2/2+1.39P\big). \tag{6}
$$

This is the [earlier speed comparison](../ten-thousand/EXTENSION.md) with a bound adapted to the exponent box. To see it directly, continue while $y\ge b$, $H<k$ and $x\le M_0$. As $(K-X)/(1+mK)$ increases in $K$ at fixed $X>-128$, we have $x'\ge(k-H)/D_b>0$. Also $H'\le le^x$. Therefore
$$
 \frac{d}{dx}\frac{(k-H)^2}{2D_b}\ge-le^x .
$$
The integrated lower bound on $(k-H)^2/(2D_b)$ exceeds $l(e^{M_0}-e^x)$ by a fixed positive margin. This keeps $H<k$, gives a strictly positive lower speed even at $M_0$, and implies $x'>V_b\sqrt{1-e^{x-M_0}}$.

Where $x\ge y$, $x-y\le P<30$ and $128 e^{30a_+}<129$. Otherwise $y$ increases. Thus $-y'\le129a_+\max(0,x-b)$. Up to $M_0$ the total possible drop is bounded by
$$
 \frac{129a_+}{V_b}\int_b^{M_0}\frac{x-b}{\sqrt{1-e^{x-M_0}}}\,dx
 \le\frac{129a_+}{V_b}\left(P^2/2+2P\log2\right).
$$
Subtract 1 from the reciprocal square root, bound its remaining coefficient by $P$, and use $\int_0^\infty [(1-e^{-s})^{-1/2}-1]\,ds=2\log2<1.39$ by the substitution $\sqrt{1-e^{-s}}$. Now (6) prevents exit through $y=b$. Passing $M_0$ in finite time contradicts $x\le M\le M_0$. There is no initial restriction on the sign of $x-y$ in this comparison.

## 5. The finite exclusion

The [program](cover.cpp) follows entire trajectories from the two candidate surfaces in (1), validating each step and subdividing inconclusive closed boxes. The [arithmetic proof](VALIDATION.md), [scalar checks](bounds.py) and [full transcript](cover.txt) are part of this proof. Here are the possible reasons for excluding a box.

| Code | Reason |
|---|---|
| 1 | A necessary condition (2) or (3) fails at the proposed maximum. |
| 2 | At a maximum start, the new $x$ exceeds the starting $M$. At a contact start, $H<0$ and $\Phi(H)>Z_0$, contrary to $\Phi(H)\le\Phi(X)\le f(M)\le Z_0$. |
| 3 | $H$ exceeds 128 or is at most $-L$. |
| 4 | The upper bound on $y$ fails. |
| 5 | (6) applies immediately. |
| 6 | (5) ensures that (6) will apply on this same trajectory with the same upper bound on $H$. |
| 8 | (5) forces the impossible upper level of $y$. |
| 9 | At a contact start, the new $x>0$ has $f(x)>Z_0\ge f(M)$. |
| 10 | A maximum start with $M\le3$ leads to $y<-18$, forcing an independently excluded admissible contact. |

Code 7 is unused. For the contact calculations the [previous energy comparisons](../ten-thousand/EXTENSION.md) apply unchanged. With $u_0=B-me^A>-64$ we have
$$
 Z_0\le f(A)-u_0/500+u_0^2\big[1/2-mu_0/3+(mu_0)^2/2\big].
$$
Use $\Phi(u)=u^2\int_0^1 t/(1+mut)\,dt$ and the denominator bound $1+mu_0t>1/2$ in the remainder after the linear term. For code 2 set $r=(H-u_0)/(1+mu_0)$, $z=-mr$. Then
$$
 \Phi(H)-\Phi(u_0)\ge r u_0+r^2(1/2+z/3+z^2/4+z^3/5)
$$
by the same integral identity with remainder integrand $z^4t^5/(1-zt)\ge0$. Positivity of $1-zt$ follows from $H,u_0>-128$ on a candidate trajectory.

The 27 contact roots exhaust all admissible contacts without using code 10. The 63 maximum roots then exhaust the remaining possibilities, including 517 uses of code 10. Across the 90 roots the [replay](verify.py) checks 1,178,234 terminal boxes. Consequently $\mathcal K$ cannot exist. This proves global convergence in the new segment, and the local stability and adjoining theorems give the assertion. The [second calculation](rescaled/README.md) uses another time variable and its own implementation of the comparisons. Neither calculation assumes a bound on the period of a recurrent orbit.
