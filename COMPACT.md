# A compact remaining region at each positive rate floor

**Theorem.** In the [positive autonomous problem](NOTE.md) with $R_0>1$, fix any $A>0$. There exist constants $g>0$ and $0<e<1/2$ depending only on $A$ such that, for **all** $a=\delta/\mu\ge A$, $b=Q_\ast/V_\ast>0$, $p\ge0$, $\gamma>0$ and $0\le\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)<1$, the endemic equilibrium is Lyapunov stable and attracts every positive forward solution if
$$
 \gamma\le g \qquad\text{or}\qquad \beta\le e
 \qquad\text{or}\qquad \beta\ge1-e .
$$

More precisely, for $0<A<2/7$ any counterexample with $a\ge A$ must lie in the compact box
$$
 A\le a\le 2/7,\quad b_\ast\le b\le1,\quad
 e\le\beta\le1-e,\quad g\le\gamma\le1,\quad 0\le p\le1-g,
$$
and satisfy $p+\gamma<1$. Here $b_\ast=A/\Lambda(A)>0$ is explicit in [the uniform small-coupling result](SMALL_UNIFORM.md). The omega-limit sets in question lie in a common compact subset of the positive orthant. For $A\ge2/7$ the [two-sevenths theorem](SECANT.md) already covers everything.

This is a written existence argument. It does not compute $e$ or $g$, establish a positive floor for $a$ in a possible counterexample, or settle the compact box. The proof combines two uniform extensions of the earlier [slow-coordinate argument](SLOW.md) with an energy at the auxiliary boundary $\beta=1$. That boundary is outside the original parameter domain.

## 1. Common upper bounds and a lower-bound test

Use the [normalized equations](FILTERS.md) with $D=1-\beta+\beta y^p z^{1-p}$, $P=x/D$, $w=(y/z)^\gamma$. Write $d=1-p$, $h=P-1$ and $j=w-1$. Then
$$
 x'=a+b-ax-byP,\qquad (\log y)'=h,\qquad (\log z)'=j .
$$
By [SECANT](SECANT.md), [SMALL_UNIFORM](SMALL_UNIFORM.md), [LARGE](LARGE.md) and the [formal cases](FilterGlobal.lean), we need only
$$
 A\le a\le 2/7,\quad b_\ast\le b\le1,\quad
 0<\beta<1,\quad 0<\gamma\le1,\quad 0\le p<1,\quad p+\gamma<1 .
$$
Use complete trajectories on each compact positive omega-limit set $K$, as in [FILTERS](FILTERS.md). With $N=x+by$, $\Sigma=1+1/A$ and $B=\Sigma/b_\ast$,
$$
 N'=a+b-ax-by=a+b-aN-(1-a)by,\qquad
 N\le1+b/a\le\Sigma,\qquad y,z\le B .
$$
Use a maximum of $N$ and the identity $z=y$ at a maximum of $z$.

Let $\delta=b_\ast/4$. During an interval where $y\le\epsilon\le1/2$, the variable $V=N-b\epsilon$ satisfies $x\ge V$, $V\ge-1$, and
$$
 V'\ge a(1-V)+b(1-\epsilon).
$$
The comparison equilibrium is at least $1+2\delta$ and the rate is at least $A$. Thus after a common time $L$ in such an interval we have $x>1+\delta$. If $D\le1+\delta$ whenever $y\le\epsilon$ on $K$, this forces $y\ge\epsilon\exp(-L)$ on $K$. Indeed a smaller minimum could only occur after $L$ units below $\epsilon$, since $(\log y)'\ge-1$, yet $x=D$ there. The minimum of $z$ has $y=z$. Any common positive lower bound $m<1$ for $y,z$ gives $D\ge m$ and, at a minimum of $x$,
$$
 x=\frac{a+b}{a+by/D}\ge\frac{A}{1+B/m}>0 .
$$

## 2. A common slow-coordinate range

First we show $D\le1+\delta$ at small $y$ for all sufficiently small $\gamma$, uniformly in $\beta,p$. Choose $\beta_0=\delta/B$. When $\beta\le\beta_0$ the bound holds throughout $K$. For $\beta\ge\beta_0$, put $\nu=\beta_0\delta/4$ and choose $T$ with
$$
 (\Sigma/A-\nu T)/(1+\nu)<-\log B .
$$
Choose $\gamma_1>0$ with $\gamma_1 B T\le\delta/2$. By continuity choose $p_0\in(0,1)$ so that
$$
 (1-p\Sigma T)(1+\delta/2)^{1-p}\ge1+\delta/4
 \qquad(0\le p\le p_0).
$$

Suppose $\gamma\le\gamma_1$, $p\le p_0$ and $z(0)=\max_K z\ge1+\delta$. On $[-T,0]$ we have $z\ge1+\delta/2$ since $z'\le\gamma(y-z)\le\gamma B$. At times with $y\le1$, $D\ge y^p$ so $(y^p)'\le p\Sigma$. From any time with $y<1$, integrate to the first subsequent time with $y=1$, which exists because $y(0)=z(0)>1$. Thus $y^p\ge1-p\Sigma T$ everywhere on this interval, including $p=0$. This comparison avoids any division by $1-\beta$.

It follows that $D\ge1+\nu$ on the interval. Integrating $(z^\gamma)'=\gamma(y^\gamma-z^\gamma)$ and using endpoint maximality gives $\int y^\gamma\ge\int z^\gamma\ge T$. Jensen gives $\int y\ge T$. Integrating the sum equation now yields $\int x\le T+\Sigma/A$. Therefore
$$
 -\log B\le\log(y(0)/y(-T))\le(\Sigma/A-\nu T)/(1+\nu)<-\log B,
$$
a contradiction. Hence $z\le1+\delta$ in this case.

Take $0<\epsilon\le1/2$ with $\epsilon^{p_0}B^{1-p_0}\le1$. For $p\ge p_0$ we have $D\le1$ when $y\le\epsilon$. For $p\le p_0$ the preceding bounds give $D\le1+\delta$ when $y\le\epsilon$. Section 1 supplies common positive lower bounds. In the following estimates use three closed boxes for $(\beta,p,z)$, with $m=\epsilon\exp(-L)$,
$$
 [0,\beta_0]\times[0,1]\times[m,B],\quad
 [\beta_0,1]\times[0,p_0]\times[m,1+\delta],\quad
 [\beta_0,1]\times[p_0,1]\times[m,B].
$$

On each box the frozen equilibrium $aD(Y,z)+bY=a+b$, $X=D(Y,z)$ satisfies $Y>\epsilon$ because $aD(\epsilon,z)+b\epsilon\le a(1+\delta)+b/2<a+b$. The derivative in $Y$ is at least $b_\ast$, so the root is unique, smooth with uniformly bounded derivatives, and $Y_z\le0$. Also $Y\le1+a/b$, $X\ge m$, $Y(1)=1$ with the other parameters fixed.

For clarity the [frozen energy calculation](SLOW.md#2-uniform-frozen-coordinate-energy) uses $U=x/X$, $v=y/Y$, $D_f=D(y,z)/X$ and
$$
 E=X(U-1-\log U)+b\int_Y^y\left(q-\frac YX D(q,z)\right)\frac{dq}{q}.
$$
At fixed $z$, $E'=-(a+b)(U-1)^2/U-bY(D_f-1)(v/D_f-1)$. The second term is nonpositive since $q/D(q,z)$ is nondecreasing even at $\beta=1,p=1$. With $\xi=x-X$, $\zeta=y-Y$, $n=\xi+b\zeta$, the frozen derivative is $n'=-n+(1-a)\xi$. Thus adding a sufficiently small fixed positive multiple of $n^2$ yields $\widetilde E$ with frozen derivative at most $-c(\xi^2+\zeta^2)$, $c>0$ common to the boxes. Indeed $b\ge b_\ast$ and the first term of $E'$ controls $\xi^2$ uniformly. The quadratic correction still works at the corner where $q/D(q,z)$ is constant.

The partial derivative $\widetilde E_z$ vanishes on the frozen equilibrium graph. Bounded mixed derivatives on the boxes enlarged to include the segments to that graph give $|\widetilde E_z|\le C\rho$, $\rho=\sqrt{\xi^2+\zeta^2}$. Also
$$
 z'=\gamma k_\gamma(y,z)(y-z),\qquad
 k_\gamma=\int_0^1(1+t(y/z-1))^{\gamma-1}dt
$$
with $0<k_-\le k_\gamma\le k_+$ uniformly. Since $(z-1)(Y-z)\le-(z-1)^2$ and $|Y-z|\le C_1|z-1|$, the derivative of $\widetilde E+(z-1)^2/2$ is bounded above by
$$
 -c\rho^2+\gamma k_+\big[C\rho(\rho+C_1|z-1|)+|z-1|\rho\big]-\gamma k_-(z-1)^2.
$$
Absorb the mixed term by the square inequality. For some common $0<g\le\min(1/2,\gamma_1)$ this is strictly negative off equilibrium for $0<\gamma\le g$. A minimum on $K$ gives the equilibrium there. [Local stability](FILTERS.md#local-stability-and-checks) implies convergence.

## 3. Small saturation and the remaining state bounds

For $\gamma\ge g$ the [joint estimate](JOINT.md) with $k=1$ and lower endpoint zero has costs $1/\gamma-1$ and $(1+\gamma)/2$, both at most $1/g$. Hence $\beta\le b_\ast g/2$ suffices for all remaining parameters.

For the compactness argument near the other endpoint take $\gamma\ge g$. On any interval where $y\le1/4$, we have $(\log z)'\le 2^{-g}-1<0$ while $z\ge1/2$. From $z\le B$, a common time $T_1$ forces $z\le1/2$, which persists for the rest of the interval. There $D\le1$. By Section 1, after $T_1+L$ units we have $x>D$. The minimum argument gives $y\ge\exp(-T_1-L)/4$ and thus a common positive box for $x,y,z$. These bounds are independent of how close $\beta$ is to one.

## 4. An energy at the auxiliary boundary

Set $\beta=1$ in the normalized vector field only, with $0\le p<1$, $\gamma>0$, $a,b>0$. We show that every nonempty compact invariant set in the positive orthant with complete trajectories through its points contains the equilibrium. At a maximum of $x$ on such a set the first equation gives $x<1+b/a$. On $0<x<1+b/a$ write
$$
 q=\log x,\quad s=d/\gamma,\quad
 q'=(a+b)/x-a-bw^s,\quad
 w_\ast(x)=\left(\frac{(a+b)/x-a}{b}\right)^{1/s},\quad
 \Phi(x,w)=w-1+\frac{a+b}{\gamma x}\log w .
$$
The simplification uses $y/D=w^s$. With $L_0(u)=u-1-\log u$ put
$$
 \mathcal E=L_0(P)+\frac d\gamma L_0(w)
 -\frac{\log w\,q'+b(w^s\log w-w^s/s)}{\gamma}
 -\int_1^x\Phi(v,w_\ast(v))\frac{dv}{v}.
$$
Here $q'$ stands for the displayed function of the state. No positivity of $\mathcal E$ is required. Since $(\log P)'=q'-p h-d j$ and $(\log w)'=\gamma(h-j)$, the derivative of the first two terms is $h q'-p h^2-d j^2$. Also
$$
 q''=-(a+b)q'/x-b(w^s)',\qquad
 (w^s\log w-w^s/s)'=(w^s)'\log w .
$$
Consequently
$$
 \mathcal E'=[\Phi(x,w)-\Phi(x,w_\ast(x))]q'-p h^2-d j^2\le0 .
$$
For fixed $x$, $\Phi$ is strictly increasing in $w$ and $q'$ is strictly decreasing with zero at $w_\ast(x)$. A minimum orbit therefore has $w=1$ and $q'=0$ throughout. The equation for $w$ forces $h=0$ even when $p=0$, and $q'=0$ forces $x=1$. Then $y=z=1$.

## 5. Transfer to parameters below one

If the assertion near $\beta=1$ failed, take counterexamples with $\beta_n\to1$ in the remaining ranges and pass to convergent parameters. In particular $\gamma\ge g$ and $p\le1-g$ at the limit. The equilibrium has a common attracting neighborhood for all sufficiently large $n$. Indeed the [characteristic polynomial](FILTERS.md#local-stability-and-checks) remains strictly Hurwitz at $\beta=1$. Its coefficients satisfy
$$
 c_1=a+b+\gamma+p\beta,\quad
 c_2=(a+b)\gamma+ap\beta+b+\beta\gamma,\quad c_3=\gamma(a\beta+b),
 \qquad c_1 c_2>c_3 .
$$
For the limiting Jacobian $J$ take the positive definite matrix $\int_0^\infty\exp(J^\top t)\exp(Jt)\,dt$. Its quadratic form has strictly negative derivative off equilibrium in a small common ball, by continuity of the Jacobians and the Lyapunov identity with right side $-I$. A small open sublevel inside the ball is the desired neighborhood.

Each counterexample would have an omega-limit set disjoint from that neighborhood. Take complete trajectories in these sets. Section 3 gives a common compact positive box, on which the vector fields converge uniformly and are uniformly bounded. Arzelà–Ascoli and passage to the limit in the integral equations on bounded time intervals give a complete limiting trajectory remaining outside the neighborhood. Its omega-limit set contradicts Section 4. This proves the existence of a common upper saturation interval. Taking $e$ smaller than both interval widths and $1/2$ proves the theorem.

[Arithmetic checks](compact.py) and [their output](compact.txt) test the boundary cancellation and the cubic identity. The convergence and compactness arguments are written proofs without Lean verification. The constants used for the two endpoint intervals need not be effective, and the remaining compact box may still contain unresolved parameters.
