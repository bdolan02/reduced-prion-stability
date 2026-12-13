# A quadratic energy for a small exponent at simultaneous small rates

**Theorem.** In the normalized autonomous equations of [Pierre Gabriel (2015)](https://arxiv.org/abs/1406.1807), with the [endemic normalization](https://github.com/bdolan02/reduced-prion-stability/blob/ab4bf3c7f1c0f1664cbab15b8bbef7f66694d20b/NOTE.md) for $R_0>1$, assume
$$
 p=0,\quad 0<\beta\le1/2,\quad 1/2\le\lambda=a/b\le1,
 \quad b>0,\quad 0<\gamma\le b/100 .
$$
The endemic equilibrium is Lyapunov stable and attracts every positive solution. In particular this proves the entire test line $a=b$, $\gamma=b/200$, $\beta=1/2$, $p=0$.

The argument below treats $b\le1/6$ directly. If $b>1/6$ then $a>1/12$ and the [earlier theorem](https://github.com/bdolan02/reduced-prion-stability/blob/ab4bf3c7f1c0f1664cbab15b8bbef7f66694d20b/TWELFTH.md) applies. We work on the compact positive omega-limit set of an arbitrary forward solution, using the [positive orbit bounds and local stability](https://github.com/bdolan02/reduced-prion-stability/blob/ab4bf3c7f1c0f1664cbab15b8bbef7f66694d20b/FILTERS.md). Every point there has a complete orbit in the same set. This use of compactness removes the need to prove that the new energy is coercive or positive definite.

## 1. Bounds independent of the size of the rates

Let
$$
 s=\log y,\quad w=\log z,\quad r=s-w,\quad
 d=\beta z,\quad D=1-\beta+d,\quad P=x/D,
 \quad h=e^{\gamma r}-1,\quad \sigma=\gamma/b .
$$
Here $d$ denotes only the variable part of $D$. The equations are
$$
 x'=b[1+\lambda(1-x)-yP],\qquad s'=P-1,\qquad w'=h .
$$

We will use
$$
 z\le1.51,\qquad w\le .42,\qquad
 1/2\le D\le1.26,\qquad d\le.76,\qquad
 b s_+\le.49,\qquad b s_-\le7/4. \tag{1}
$$
The subscripts denote nonnegative positive and negative parts. Put $S=x+by$, so $S'=b[1+\lambda-\lambda x-y]$. At a maximum of $S$, $S\le1+1/\lambda\le3$. Thus $b s_+\le b\log(3/b)\le (\log18)/6<.49$.

At a maximum of $z$ we have $s=w$. Use the past average $\langle q\rangle=\int_0^\infty\gamma e^{-\gamma v} q(t-v)\,dv$. The linear filter for $z^\gamma$ gives $z^\gamma=\langle y^\gamma\rangle$. Jensen gives $z\le\langle y\rangle$ and $w\ge\langle s\rangle$. Consequently
$$
 \langle x\rangle\ge(1-\beta)\langle P\rangle
 =(1-\beta)[1+\gamma(s-\langle s\rangle)]\ge1-\beta .
$$
Integration of $S'$ then gives
$$
 (1-\gamma)\langle y\rangle
 =1+\lambda-(\lambda-\sigma)\langle x\rangle-\sigma S
 \le1+\lambda\beta+\sigma(1-\beta)\le1.505 .
$$
As $\gamma\le1/600$, this proves the first four bounds of (1).

Throughout an excursion $y\le1/4$,
$$
 S'\ge b[3/4+\lambda(1-S)] .
$$
After $3/(2b)$ time units this gives
$$
 S\ge(1+3/(4\lambda))(1-e^{-3\lambda/2})>1.31.
$$
The last expression has its minimum at an endpoint. Its derivative has the sign of $3/2-(3/4)(e^{3\lambda/2}-1-3\lambda/2)/\lambda^2$, decreasing by the positive series. Hence $x\ge S-b/4>1.26\ge D$ for the rest of that excursion. An excursion extending to the infinite past is impossible, since comparison from arbitrarily early times would force $s'$ uniformly positive throughout, contradicting boundedness. From entry to the time just estimated use $s'\ge-1$, giving $b s_-\le3/2+b\log4<7/4$.

## 2. Cancellation in the derivative

Use the velocity variable $v=x-D$, with $j=P-1=v/D$, and put
$$
 H=(e^{\gamma r}-1)/\gamma-r,\qquad
 \kappa=1/8,\qquad c=\lambda-1+2\lambda(D-1)-\kappa .
$$
The factor $H$ is nonnegative with $H_r=h$. Define $C(0)=0$ and
$$
 C'(w)=\kappa b^2\lambda(D-1)/\gamma-bd c w .
$$
Both $D$ and $d$ depend on $w$ alone. Use
$$
 V=\frac{v^2}2+bD\{y-1-[1-\lambda(D-1)]s\}
     +DdH+C(w)+\kappa b s v .
$$
Indeed $v'=-b[y-1+\lambda(D-1)]-b(\lambda D+y)j-dh$. The $s$ derivative of the middle potentials cancels the two nondamping terms in $v v'$. For $A=s(y-1)$, $B=w(z-1)$ and $T=A+\beta B$ the result is
$$
\begin{aligned}
 V'={}&-bD(\lambda D+y-\kappa)j^2-\kappa b^2s(\lambda D+y)j
       -\kappa b^2 (A+\lambda\beta B)\\
     &+b^2(R_H+R_1+R_2)-Dd h^2,\\
 R_H={}&\kappa\lambda(D-1)H,\qquad R_1=d(h/b)(y-1),\\
 R_2={}&d(h/b)\{c r+(D+d)H/b\}.
\end{aligned} \tag{2}
$$
The first two terms divided by $b^2$ are bounded above by
$$
 \frac{\kappa^2 b s^2(\lambda D+y)^2}{4D(\lambda D+y-\kappa)}
 \le \frac{\kappa^2 b s^2(1+2y)}2
 \le \frac38\kappa A .
$$
Use $\lambda D+y\ge1/4=2\kappa$ and $|s|(1+2y)/|y-1|\le3(1+|s|)$, with the continuous convention at zero. The final comparison uses $(3/2)\kappa(1/6+7/4)<3/8$. Thus at least $T/16$ of the normalized dissipation remains.

## 3. Control of the lag terms

We show $R_H+R_1+R_2\le .06 T$ in both cases. When $c>0$ we have $w>0$ and
$$
 c\le1.02\beta-1/8\le.77\beta,\qquad
 D+d\ge1+\beta .
$$

**If $r<0$**, let $q=-r$. By (1), $\gamma q\le.01(7/4+.42/6)<.02$. Taylor bounds give
$$
 |h|/b\le\sigma q,\qquad .49\gamma q^2\le H\le\gamma q^2/2 .
$$
When $w>0$ the following two estimates will be useful. If $q\le4$, then $s\ge-4$, $s^2\le5 A$, $w^2\le B$ and $q^2\le10 A+2 B$. If $q>4$, then
$$
 A=(q-w)(1-e^{w-q})\ge(1-.42/4)(1-e^{.42-4})q>.85q .
$$
For $w\le0$, $R_H\le0$. Otherwise use $D-1\le.51\beta$. For $q\le4$ this gives $R_H\le\kappa .51\beta(10A+2B)/1200$. For $q>4$ use $R_H\le\kappa .255\cdot .02 q/2$. In either case $R_H\le .001 T$.

A positive $R_1$ requires $s<0$. Here
$$
 q(1-y)\le A+w_+(1-y)\le 1.5 A+.5 B
$$
by $(1-y)^2\le A$ and $w_+^2\le B$. Hence $R_1\le1.51\beta\sigma(1.5A+.5 B)\le .012 T$.

A positive $R_2$ requires $c>0$. Since $h<0$, its product with $H$ supplies a favorable term. In particular
$$
 R_2\le1.51\beta\sigma q^2[.77\beta-.49(1+\beta)\sigma q]_+ .
$$
For $q\le4$ this is at most $1.51\cdot .77\cdot .01\beta^2(10A+2B)\le .03 T$. Otherwise maximize the quadratic in $\sigma q$ to obtain
$$
 R_2\le\frac{1.51\cdot .77^2\beta^3}{4\cdot .49(1+\beta)}q
 \le .045 T .
$$
Use $\beta^3/(1+\beta)\le1/12$ and $A>.85q$. The sum is at most $.058 T$.

**If $r\ge0$**, let $u=w_-$. Then
$$
 0\le h/b\le\sigma r e^{\gamma r},\quad
 0\le H/b\le\tfrac12\sigma r^2 e^{\gamma r},\quad
 d e^{m\gamma r}\le1.53\beta e^{-u/2}\quad (m=1,2).
$$
The last inequality follows from $e^{2\gamma s_+}\le e^{.0098}<1.01$, $z\le1.51$, $2\gamma\le1/2$. If $w>0$ then $r\le s$ and $s^2\le A$, so $R_H\le\kappa .255\cdot1.01\,A/1200\le .001T$. If $w\le0$, $R_H\le0$.

A positive $R_1$ requires $s>0$. For $s\ge1$ use $e^{-u/2}(s+u)\le s+1\le2s$. For $0<s<1$ use $y-1\le2s$ to give
$$
 e^{-u/2}u(y-1)\le e^{-u/2} u^2+s^2\le B+A.
$$
Indeed $u^2e^{-u/2}\le u(1-e^{-u})$ by $2\sinh(u/2)\ge u$. Hence $R_1\le1.53\beta\sigma(2A+B)\le .016T$.

The $c r$ part of $R_2$ is at most $1.53\cdot .77\beta^2\sigma A\le .003T$, using $r^2\le A$ when $c>0$. For the other part use
$$
 e^{-u/2}r^3\le4(2A+3B).
$$
In fact $r\le s_++u$, $s_+^3\le2A$ and $u^3 e^{-u/2}\le3u(1-e^{-u})$ by $2\sinh(u/2)\ge u+u^3/24\ge u^2/3$. This yields
$$
 d(D+d) h H/b^2\le 2\cdot1.53\cdot2.02\,\beta\sigma^2(2A+3B)\le .002T .
$$
This completes both cases.

## 4. Conclusion

By (2), $V'\le-b^2 T/400$ on the compact limit set. At $T=0$ we have $y=z=1$ and $V'=-b(\lambda+1-\kappa)(x-1)^2$. A minimum of $V$ on the set therefore occurs at equilibrium. Since the equilibrium is locally asymptotically stable, the original forward solution converges there.

Run `python3 -I -B quadratic.py` from this directory. The [exact auxiliary check](quadratic.py) and [output](quadratic.txt) verify the polynomial identity and the numerical inequalities using rational arithmetic. The mathematical proof uses the autonomous ODE alone. It has no Lean certificate and gives no stability result for the full PDE. AI-assisted mathematics with OpenAI Codex.
