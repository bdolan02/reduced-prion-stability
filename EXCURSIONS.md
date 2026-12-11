# Conditional bounds on the two-filter energy

**Result.** For $1/10\le a\le1$, $b\ge a$, $0<\beta\le1/2$ and $0<\gamma\le10a^2/(35a+6)$, all $p\ge0$ are covered. Sections 1 and 2 treat $\gamma\le1/100$. Section 3 proves the full stated range by rescaling time.

This written proof develops the logarithmic estimate from [LOGBOUND.md](LOGBOUND.md) and the storage from [JOINT.md](JOINT.md). Bounds for $y$ conditional on the current value of $z$ allow a different coefficient in the primitive.

## Claim for a fixed upper bound on $\gamma$

Suppose

$$
1/10\le a\le1,\qquad b\ge a,\qquad 0<\beta\le1/2,\qquad
\alpha=1-\beta,\qquad 0<\gamma\le1/100.
$$

Then $(1,1,1)$ is globally asymptotically stable in the open positive orthant for

$$
 x'=a(1-x)+b(1-yP),\qquad (\log y)'=P-1,\qquad
 (\log z)'=(y/z)^\gamma-1,\qquad
 P=x/D,\quad D=\alpha+\beta r,\quad r=y^p z^{1-p}
$$

for $0\le p<1$ with $p+\gamma\le1$. Together with the [main note](NOTE.md) this covers all $p\ge0$ in this parameter box. In particular $a=b=1/10,\alpha=\beta=1/2,p=0,\gamma=1/100$ is included.

We use the [positive orbit bounds and local stability](FILTERS.md). Write $K$ for the compact omega-limit set of a positive solution. All estimates below are on bounded complete trajectories in $K$. Section 1 proves

$$
 z\le1\ \Longrightarrow\ y\ge e^{-2}/5,\qquad
 z\le e^{-1/5}\ \Longrightarrow\ y\ge e^{-7/5}/5. \tag{1}
$$

Section 2 uses these two bounds to close the energy estimate. All finite decimals in the argument denote exact rational numbers.

## 1. Two conditional lower bounds

**Upper bound for $z$.** For $N=x+by$ and $\langle g\rangle_\gamma=\int_0^\infty\gamma e^{-\gamma s}g(t-s)\,ds$, integration by parts as in LOGBOUND.md gives

$$
\gamma N(t)=a+b-(a-\gamma)\langle x\rangle_\gamma-b(1-\gamma)\langle y\rangle_\gamma.
$$

At a maximum of $z$ on $K$ we have $y=z$ and $z^\gamma=\langle y^\gamma\rangle_\gamma\le\langle y\rangle_\gamma^\gamma$. Thus $bz\le a+b$ there, using $\gamma\le a\le1$. Consequently $z\le2$ throughout $K$.

**Entrance bound.** At any time with $y=1/5$, we have $x\ge 9/20$. Indeed $y(t-s)\le e^s/5$ since $(\log y)'\ge-1$, and $D\ge1/2$. Variation of constants in the $x$ equation yields

$$
x(t)\ge (a+b)\int_0^\infty \exp\left(-as-\tfrac25 b(e^s-1)\right)ds.
$$

Put $\rho=5(a+b)\ge1$. Then $(a+0.4b)/\rho\le0.14$ since $b\ge a$, and $b/\rho^2\le0.1$ by $(a+b)^2\ge4ab$ and $a\ge0.1$. On setting $v=\rho s$ and comparing the exponential series from degree two onward,

$$
 as+0.4b(e^s-1)\le0.1v+0.04(e^v-1).
$$

Integrate over $0\le v\le4$. By Jensen's inequality on each unit interval $[i,i+1]$, the integral of $\exp[-0.1v-0.04(e^v-1)]$ is at least $e^{-c_i}$, where

$$
c_i=0.1(i+1/2)+0.04(e^i(e-1)-1).
$$

For $i=0,1,2,3$, using $e<2.72$ gives $c_i<0.08,0.30,0.73,1.71$ respectively. The exponentials exceed $0.92,0.74,0.48,0.18$ respectively. Multiplying their sum by $1/5$ gives $0.464>9/20$.

**Excursions.** Suppose $y\le1/5$ over an interval. There $V=N-b/5$ satisfies $x\ge V$ and

$$
 V'=a(1-V)+b[1-a/5-(1-a)y]\ge a(1-V)+4b/5\ge a(1.8-V).
$$

Such an interval cannot extend to the infinite past. Otherwise boundedness gives $x\ge V\ge1.8$ throughout it, and $D\le1.5$ since $y\le1/5$, $z\le2$. Then $(\log y)'$ has a uniform positive lower bound there, contradicting compactness inside the orthant. At the entrance $V=x\ge0.45$. For elapsed time $t\ge0$ during the excursion we have

$$
 x\ge1.8-1.35e^{-at}\ge X(t):=1.8-1.35e^{-t/10}.
$$

The accumulated decrease of $\log y$ is at most

$$
\int_0^\infty (1-2X(t)/3)_+\,dt=7-2\log(9/2)<4.
$$

This uses $e^{3/2}<9/2$. Consequently $y\ge e^{-4}/5$ everywhere on $K$. In particular,

$$
 (\log z)'\ge\gamma\log(y/z)\ge-\frac{4+\log10}{100}>-1/15. \tag{2}
$$

**Conditional excursion estimate.** End the excursion segment at elapsed time $l$ with $z\le e^{-d/15}$ for $d=0$ or $3$. By (2), at lag $s\in[0,l]$ from that endpoint the value of $z$ is at most $e^{(s-d)/15}$. If $s\le d$ this gives $D\le1$. Otherwise use $r\le e^{(s-d)/15}$ and $\beta\le1/2$ to get

$$
D^{-1}\ge\frac{2}{1+e^{(s-d)/15}}=1-\tanh((s-d)/30)\ge1-(s-d)/30 .
$$

Also $D^{-1}\ge2/3$ throughout the excursion. Therefore

$$
R_d(s)=1-\min\{(s-d)_+/30,1/3\}\le D(l-s)^{-1},\qquad
\log(5y(l))\ge-J_d(l),\qquad
J_d(l)=l-\int_0^l X(t)R_d(l-t)\,dt.
$$

We prove $J_0\le2$ and $J_3\le7/5$. This proves (1), which holds automatically outside excursions.

For $0\le l\le d$ we have $J'_d(l)=1-X(l)>0$. For $l=d+s$, $0\le s\le10$, direct integration gives

$$
\begin{aligned}
J_d(d+s)&=18-0.8d-1.25s+0.03s^2-(4.5+13.5e^{-d/10})e^{-s/10},\\
J'_d(d+s)&=-1.25+0.06s+(0.45+1.35e^{-d/10})e^{-s/10}. \tag{3}
\end{aligned}
$$

The derivative in (3) is convex as a function of $s$. For $l\ge d+10$ we have

$$
J'_d(l)=-0.2+[1.35-0.45e^{d/10}(e-1)]e^{-l/10}. \tag{4}
$$

These formulas can also be obtained by differentiating the convolution, since $J'_d(l)=1-X(l)+\frac1{30}\int_{(l-d-10)_+}^{(l-d)_+} X(t)\,dt$.

* For $d=0$, (3) gives a decreasing derivative on $[0,10]$ with $0<J'_0(10)=-0.65+1.8/e<0.02$. Also $J_0(10)=8.5-18/e<1.9$. On the tail (4) is decreasing with $J'_0(12)<0$, so $J_0(l)\le1.9+2(0.02)<2$.
* For $d=3$, (3) gives a decreasing derivative up to $s=4$, with $0<J'_3(6)<0.005$, $J'_3(7)<0$, $J'_3(13)<0$. The convexity of (3) makes the derivative negative between $l=7$ and $13$, and (4) is negative beyond 13 as well. Since $J_3(6)=12.12-4.5e^{-0.3}-13.5e^{-0.6}<1.392$, we obtain $J_3(l)<1.392+0.005<1.4$.

The rational inequalities in these steps can be checked by the exponential series. See [excursions.py](excursions.py).

## 2. Energy with coefficient one half

Use $Y=y-1$, $Z=z-1$, $T=z'$, $L(y)=y-1-\log y$ and $G(y)=\int_1^y q^{p-1}(q-1)\,dq$. Let $F=\int_0^\infty a e^{-as}Y(t-s)\,ds$ and $\lambda=b(1-a)/a\ge0$. The sum equation gives $x-1=-bY-\lambda F$ and $F'=a(Y-F)$. As in JOINT.md, $F$ is a continuous function of the state for $a\ne1$, and its terms vanish when $a=1$. Put

$$
 U=\alpha L(y)+\beta z^{1-p}G(y)+\frac{\lambda}{2a}F^2+\beta\Phi(z),\qquad
 \Phi'(z)=
 \begin{cases}
 Z/(2\gamma z)-(1-p)z^{-p}G(z),&z<1,\\
 Z/(\gamma z),&z\ge1.
 \end{cases}
$$

Direct differentiation gives $U'=-bY^2-\lambda F^2-\beta E$, where

$$
 E=(r-1)Y-T[(1-p)z^{-p}G(y)+\Phi'(z)] .
$$

If $y\ge\max(1,z)$ we use $T(1-p)z^{-p}G(y)\le\gamma Y^2$ from JOINT.md. Indeed $G(y)\le y^p L(y)\le y^{p-1}Y^2$ and $j v^{j-1}(1-v)\le1$ for $j=(1-p)/\gamma\ge1$, $v=(z/y)^\gamma$. For $z\ge1$ the same proof as in JOINT.md yields $E\ge-\gamma Y^2$.

For $z<1$ write $u=1-z$. We have

$$
 E=(r-1)Y-(1-p)z^{-p}T(G(y)-G(z))+\frac{u}{2\gamma}[(y/z)^\gamma-1].
$$

The last term is at least $(u/2)\log(y/z)$. For $z\le y\le1$ every term is nonnegative.

**If $y<z<1$**, write $v=1-y$ and $Q(y)=-\log y/(1-y)$, decreasing in $y$ by the secant slopes of $\log$. Since $r\le z$, $G(y)\ge G(z)$ and $-\log z\ge u$,

$$
 E\ge \frac{u^2}{2}-(Q(y)/2-1)uv .
$$

If $z\le e^{-1/5}$, then $Q(y)\le Q(e^{-7/5}/5)<3.2$ by (1). The same upper bound holds whenever $y\ge1/10$. Hence $E\ge u^2/2-0.6uv\ge-0.18v^2$. Otherwise $z>e^{-1/5}$ and $y<1/10$, so $u<0.2$, $v>0.9$, and $Q(y)\le Q(e^{-2}/5)<3.8$ by (1). Thus $E\ge-0.9uv>-0.2v^2$. The logarithm estimates here use $\log5<1.62$, $e^{7/5}>4$, $e^2>7$ and $\log10<2.4$.

**If $z<1<y$**, put $t=Y/u$, $q=(y-z)/(y+z)\in(0,1)$ and $A=1+q^2/3$. The logarithm series gives $\log(y/z)\ge2qA$. As $q/u=[(1+q)+(1-q)t]/2$, dropping the nonnegative term involving $G(z)$ gives

$$
 \frac{E+\gamma Y^2}{u^2}
 \ge -t+\frac{A}{2}[(1+q)+(1-q)t].
$$

Adding $3t^2/16$ gives a positive quadratic. Indeed four times the product of leading and constant coefficients minus the square of the linear coefficient is

$$
 \frac38(1+q)A-\left(1-\tfrac12(1-q)A\right)^2
 =\frac{(1-q)(9+3q^2+12q^3-2q^4+2q^5)}{72}>0 .
$$

Therefore $E>-(3/16+\gamma)Y^2$ in this case.

Since $3/16+1/100<1/5\le b/\beta$, the estimates give $U'\le0$ on $K$, with strict inequality for $Y\ne0$. A minimum of $U$ on $K$ has a forward orbit there with constant energy. Thus $y=1$ and $\lambda F^2=0$ on that orbit, giving $x=1$ by the sum identity and $D=1$ by the $y$ equation. Since $p<1$, $z=1$. The equilibrium belongs to $K$, and local stability and compactness give global convergence as in JOINT.md.

## 3. Scaling the conditional excursion argument

The same proof yields a larger range. Keep

$$
1/10\le a\le1,\qquad b\ge a,\qquad 0<\beta\le1/2.
$$

It proves global asymptotic stability for all $p\ge0$ and

$$
0<\gamma\le \frac{10a^2}{35a+6}.
$$

In particular $0<\gamma\le a/10$ is included since $65a\ge6$. As before, use the main note when $p+\gamma>1$.

The entrance comparison and $z\le2$ are unchanged since $\gamma\le a$. On a low excursion use elapsed time $\tau=10at$, so the lower comparison $x\ge1.8-1.35e^{-at}$ reads $x\ge X(\tau)$ exactly. Thus the first bound on accumulated negative logarithmic variation becomes $4/(10a)$ in original log units. Hence

$$
\frac{d}{d\tau}\log z
\ge-\frac{\gamma}{10a}\left(\log10+\frac{4}{10a}\right)
\ge-\frac{\gamma(35a+6)}{150a^2}\ge-\frac1{15}.
$$

Here $\log 10<7/3$, for example by the Taylor series for $e^{7/3}$ through degree six. The same bound applies on the whole compact limit set under this time rescaling because the first unconditional floor holds everywhere. The same conditional convolution estimate therefore gives $\log(5y)\ge-J_d(\tau)/(10a)$ on each such excursion. Since $10a\ge1$, the two floors from (1) are retained.

The energy argument in original time uses $3/16+\gamma<2a\le b/\beta$. Indeed

$$
 (2a-3/16)(35a+6)-10a^2
 =60a^2+(87/16)a-9/8\ge3/160>0 .
$$

This completes the extension without altering the storage or the case estimates.

## Scope and checks

The argument is for the positive autonomous system. No claim is made here for the nonautonomous perturbation or equations outside this system. The finite checks concern algebra and strict constants, with the dynamical proof given above. The argument uses the same compactness and local stability inputs as the preceding filter supplements.
