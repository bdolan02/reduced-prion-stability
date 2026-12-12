# A conditional excursion bound with a mixed filter term

This supplement to the [main note](NOTE.md) combines the [conditional excursion method](EXCURSIONS.md) with a product of the two filter deviations. The [other mixed energy](ZWEIGHT.md) uses a different weight and covers a complementary parameter range. A new upper bound on $z$ is essential here. In particular, the cruder $z\le1+a/b$ would allow $D$ to exceed the limiting lower comparison value during a small-$y$ excursion.

## Claim and scope

Consider the normalized autonomous equations with $R_0>1$ on the open positive orthant,
$$
 x'=a(1-x)+b(1-yP),\quad (\log y)'=P-1,\quad
 z'=T=\gamma z A,\quad A=\frac{(y/z)^\gamma-1}{\gamma},
\qquad P=x/D,\quad D=1-\beta+\beta r,\quad r=y^p z^{1-p}.
$$
The equilibrium $(1,1,1)$ is globally asymptotically stable for
$$
 a=0.1,\quad 0.05\le b\le0.1,\quad 0.495\le\beta\le0.5,\quad
 0.0095\le\gamma\le0.01,\quad 0\le p\le0.02. \tag{1}
$$
In particular this includes $b=0.05$, $\beta=0.5$, $p=0$, $\gamma=0.01$. The [prior excursion theorem](EXCURSIONS.md) handles $b\ge0.1$ under the other hypotheses here. Decimal constants in this argument are exact rationals. The arithmetic certificate is [mixed.py](mixed.py) with [recorded output](mixed.txt).

By [FILTERS.md](FILTERS.md), positive orbits have compact closure in the orthant and the equilibrium is locally exponentially stable. Work on bounded complete trajectories of an arbitrary compact omega-limit set $K$. The identities
$$
 N=x+by,\quad N'=a+b-ax-by,\quad
 x-1=-bY-\lambda F,\quad F'=a(Y-F)
$$
use $Y=y-1$, $Z=z-1$, $\lambda=b(1-a)/a=9b$, and $F$ the exponential average of $Y$ at rate $a$. The sum identity makes $F$ a continuous state function on $K$. At a maximum of $N$, $N'\le a+b-aN$ gives $N\le1+b/a$ throughout. At a maximum of $y$ we have $x=D\ge1/2$, giving $y\le1/a+0.5/b\le20$.

## 1. Upper bound on the delayed coordinate

We claim the function $J=N+a\log y+bz/\gamma$ satisfies
$$
 J'=b(1-z)+a x(1/D-1)-bz(y/z-1-A)\le b(1-z)\qquad(z\ge1.01). \tag{2}
$$
By concavity $A\le y/z-1$, which suffices when $r\ge1$. Otherwise $p>0$ and $\ell=\log(z/y)$ satisfies $p\ell>\log z\ge\log(1.01)>0.0098$, so $\ell>0.49$. Since $D\ge(1+r)/2$ we have
$$
 ax(1/D-1)\le0.2(1-r)\le0.2\min(1,p\ell).
$$
For $0.49\le\ell\le10$,
$$
 -A\ge\ell-\gamma\ell^2/2\ge0.95\ell,\qquad
 1-y/z=1-e^{-\ell}\le0.8\ell .
$$
The second inequality uses the decreasing secant ratio $(1-e^{-\ell})/\ell$ and $e^{-0.49}>0.608$. Thus $bz(y/z-1-A)\ge0.05(0.15)\ell>0.2p\ell$. For $\ell\ge10$, $-A\ge9.5$ by monotonicity, which also suffices. This proves (2).

Suppose the maximum of $z$ exceeds $1.01$. On the complete trajectory through that maximum, the current excursion above $1.01$ has a finite entrance, since $J'\le-0.01b$ there and $J$ is bounded. At the maximum $y=z$ and $J\ge bz+bz/\gamma$. Comparing with the entrance using (2) gives
$$
 (1+\gamma)z\le1.01+\frac{\gamma}{b}(1+b/a+a\log20)
 \le1.37<1.36(1+\gamma).
$$
Hence $z\le1.36$ everywhere on $K$.

## 2. Lower bounds on the current coordinate

We prove
$$
 y\ge1/200\quad\text{on }K,\qquad
 z\le0.675\quad\Longrightarrow\quad y\ge1/30. \tag{3}
$$

**Entrance and global floor.** When $y(t)=0.2$, $y(t-s)\le0.2e^s$ by $(\log y)'\ge-1$. Variation of constants in $x$, using $D\ge1/2$ and retaining the preceding five time units, gives
$$
 x(t)\ge(a+b)\int_0^5 \exp[-as-0.4b(e^s-1)]\,ds >0.42.
$$
For clarity, Jensen on the five intervals of unit length bounds the integral below by
$$
 \sum_{j=0}^4\exp[-0.1(j+1/2)-0.4b(e^{j+1}-e^j-1)].
$$
The script divides $[0.05,0.1]$ into 64 equal pieces. It takes the left endpoint in the prefactor $a+b$ and the right endpoint in the sum and proves the strict comparison on each piece.

During a low excursion $y\le0.2$, $D\le1.18$ and $V=N-0.2b$ satisfies $V\le x$ and
$$
 V'=a(1-V)+b[1-0.2a-(1-a)y]\ge a(1-V)+0.8b\ge0.1(1.4-V).
$$
No such interval extends to the infinite past. Otherwise boundedness gives $x\ge V\ge1.4$ throughout it, forcing uniform positive growth of $\log y$ contrary to compactness. At the finite entrance $V=x>0.42$. With elapsed time $t$ it follows that $x\ge X(t)=1.4-0.98e^{-t/10}$. The cumulative decrease of $\log y$ is bounded by
$$
 \int_0^\infty (1-X(t)/1.18)_+\,dt
 =10\left(1-\frac{42}{118}-\frac{22}{118}\log(98/22)\right)<3.68<\log40.
$$
This proves the first part of (3) and hence $(\log z)'\ge\gamma\log(y/z)\ge-0.01\log272>-0.057$ everywhere.

**Conditional floor.** If at elapsed time $l$ in the excursion we have $z(l)\le0.675$, then at lag $s\in[0,l]$ the value of $z$ is at most $0.675e^{0.057s}$. Since $y\le0.2$ this also bounds $r$. Define $w=0.057s-0.39$, so $r\le e^w$. When $w\ge0$,
$$
 1/D\ge2/(1+e^w)=1-\tanh(w/2)\ge1.195-0.0285s .
$$
For $w<0$, $e^w\ge e^{-0.39}>2/3$. The reciprocal $1/(1-\beta+\beta e^w)$ is at most $0.005(1/3)/(5/6)^2=0.0024$ smaller than $2/(1+e^w)$ by subtraction. The bound $\tanh t\ge t-t^3/3$ for $t\ge0$ follows by differentiating and using $\tanh t\le t$. Hence
$$
1/D\ge1.195-0.0285s-0.195^3/3-0.0024\ge1.19-0.03s.
$$

We thus have $1/D(l-s)\ge R_{\rm low}(s)=1.19-0.03\min(s,12)$ since $1/1.18>0.83$. Set
$$
 H(l)=l-\int_0^l X(t)R_{\rm low}(l-t)\,dt .
$$
Then $\log(5y(l))\ge-H(l)$. For $0\le l\le12$,
$$
 H'(l)=A_0+B_0l+C_0e^{-l/10},\quad
 A_0=1-1.19(1.4)-0.03(9.8),\quad B_0=0.03(1.4),\quad
 C_0=1.19(0.98)+0.03(9.8).
$$
The derivative decreases through time 10 and is convex. Direct checks give $0<H'(9)<0.02$, $H'(10)<0$, $H'(12)<0$ and $H(9)<1.75$. Beyond time 12 its form is a constant plus a multiple of $e^{-l/10}$ with negative limit $1-1.4(0.83)$. Thus $H(l)<1.77<\log6$ for every $l$, proving the second part of (3).

## 3. Energy estimate

Put $L(y)=y-1-\log y$, $G(y)=\int_1^y t^{p-1}(t-1)\,dt$, $\rho=0.6$, and
$$
 k(z)=\begin{cases}0.16+0.1z-0.02z^2,&z<1,\\0.4,&z\ge1,\end{cases}
 \qquad \Phi'(z)=\frac{k(z)Z}{\gamma z}-{\bf1}_{z<1}(1-p)z^{-p}G(z).
$$
Both branches of the derivative vanish at 1, so a continuously differentiable primitive exists. Use
$$
 U=\alpha L(y)+\beta z^{1-p}G(y)+\frac{\lambda}{2a}F^2+\beta\Phi(z)+\frac{\rho\beta}a ZF,
 \qquad \alpha=1-\beta.
$$
Using $D(\log y)'=-bY-\lambda F-\beta(r-1)$ gives
$$
 -U'/\beta=\frac{\lambda}{\beta}\left[F+\frac{\rho\beta}{2\lambda}(Z-T/a)\right]^2+E,
$$
where $b/\beta\ge0.1$, $\rho^2\beta/(4\lambda)\le0.1$ and thus
$$
 E\ge0.1Y^2+(r-1)Y-0.6ZY-k(z)ZA
 -(1-p)z^{-p}T[G(y)-{\bf1}_{z<1}G(z)]-0.1(Z-T/a)^2. \tag{4}
$$

For $y\ge\max(1,z)$, $G(y)\le y^p L(y)\le y^{p-1}Y^2$. Thus
$$
 (1-p)z^{-p}TG(y)\le (1-p)s^{1-p-\gamma}(1-s^\gamma)Y^2<0.004Y^2
$$
for $s=z/y$ and $Y\ne0$. Indeed the coefficient reaches its maximum $\gamma(1-\gamma/(1-p))^{(1-p)/\gamma-1}$ by differentiation. For fixed $p,s$ it increases with $\gamma$ and at $\gamma=0.01$ its maximum is largest for $p=0.02$, since $(1-1/t)^{t-1}$ decreases for $t>1$ by the logarithm derivative. The resulting bound is $0.01(97/98)^{97}<0.004$. For $Y=0$ the weak inequality holds. Concavity also gives $zA\le y-z$ throughout.

### $z\ge1$

* For $y\ge z$ one has $r\ge z$ and $0\le zA\le Y-Z$. Thus $E\ge0.096Y^2+0.4ZY-0.4Z(Y-Z)-0.1[Z^2+0.01(Y-Z)^2]$, positive unless $Y=Z=0$.
* For $1\le y\le z$ write $q=-A$. Then $0.73(Z-Y)\le q\le\log(z/y)\le Z$ and $r\ge z-pz\log(z/y)\ge z-0.0272Z$. The $G$ term is favorable and $E\ge(0.4-0.0272)ZY+0.4(0.73)Z(Z-Y)-0.1(1.136Z)^2$, positive if $Z>0$.
* For $y<1$, put $v=1-y$ and $q=-A$. Concavity and (3) give $0.73(Z+v)\le q\le\log(z/y)\le Z+5.34v$. Indeed $-\log y/(1-y)$ decreases with $y$ and its value at $1/200$ is below $5.34$. Since $r\le z$, (4) gives
$$
 E\ge0.1v^2-0.4Zv+0.4Zq-0.1(Z+0.136q)^2.
$$
The lower bound is concave in $q$. At both endpoints the resulting quadratic has positive pure coefficients and either nonnegative mixed coefficient or negative discriminant, as verified by the script.

### $z<1$

Write $u=1-z$. For $z\le y\le1$ put $v=1-y$ and $j=v/u$. Here $r\le z+p(y-z)$ by the arithmetic-geometric mean inequality and $G(y)\le G(z)$. We have $A\ge\log(y/z)\ge y-z$ and $0\le zA\le y-z$. Thus
$$
 E/u^2\ge 0.38j+0.16(1-j)-0.1(1.1)^2>0.
$$

For $y>1$ write $t=Y/u$ and $q=A/u$. Then $r\ge z$, $0<zq\le1+t$, and dropping the nonnegative $G(z)$ term gives
$$
 E/u^2\ge0.096t^2-0.4t+k(z)q-0.1(1+0.1zq)^2 .
$$
If $t\ge6$ drop $k(z)q$ and use $zq\le1+t$. The resulting polynomial in $t-6$ has all positive coefficients. Otherwise the displayed lower bound increases with $q$ because $k(z)\ge0.16$ and $zq\le7$. The positive series for $2\operatorname{atanh}$ applied to $\log(y/z)=\log y-\log z$ gives
$$
 q\ge q_0=\frac2{1+z}\left(1+\frac{u^2}{3(1+z)^2}+\frac{u^4}{5(1+z)^4}\right)
 +\frac{2t}{2+tu}\left(1+\frac{(tu)^2}{3(2+tu)^2}\right).
$$
The script verifies strict positivity at $q=q_0$ on $0\le z\le1$, $0\le t\le6$ after multiplying by $[(1+z)^5(2+tu)^3]^2$.

Finally suppose $y<z<1$. Put $v=1-y$, $h=u/v$, $\ell=\log(z/y)>0$ and $q=-A/v$. We have $1-h\le q\le\ell/v$. The sum of the terms $(r-1)Y$ and $-(1-p)z^{-p}T(G(y)-G(z))$ in (4) is at least its value at $p=0$. Indeed the first term increases by $zv(1-e^{-p\ell})$ relative to $p=0$. The second is
$$
 \gamma z qv(1-p)\int_0^\ell e^{-ps}(1-ze^{-s})\,ds.
$$
Its decrease is bounded by $\gamma z qv^2(1-e^{-p\ell})(1+\ell)$, since $1-ze^{-s}\le v$ and $1-(1-p)e^{-ps}=(1-e^{-ps})+pe^{-ps}$. This is at most the first increase because $\gamma qv(1+\ell)\le0.01\ell(1+\ell)<1$ using $\ell\le\log200<5.34$.

At $p=0$ the integral equals $\ell-(z-y)\ge v(q-1+h)\ge0$. With $g=0.0095$ expand the square in (4) and use $g\le\gamma\le0.01$. The result is
$$
 E/v^2\ge0.1+0.4h-k(z)hq-0.1h^2+2ghzq-0.001z^2q^2+gzq(q-1+h). \tag{5}
$$
This polynomial is concave in $h$ with $z,q$ fixed. Use the following two boxes.

* If $y\ge1/30$ take $C=3.52$. The logarithm chord gives $-\log y\le Cv$ and $\ell\le C(1-y/z)$ since $y/z\ge y$. Hence $u\le h\le1-zq/C$.
* If $y<1/30$ take $C=5.34$. By (3), $z>0.675$, $-\log y\le Cv$ and $u\le h\le30u/29$.

In either box $q\le C+(\log z)/v\le C-\sum_{i=1}^5 u^i/i$. The script checks (5) at both endpoints for $h$, taking $q=j(C-\sum_{i=1}^5 u^i/i)$ with $0\le j\le1$. It uses $0\le z\le1$ in the first box and $0.675\le z\le1$ in the second. This proves strict positivity in every case except $y=z=1$.

## Conclusion and verification

Choose a minimum of $U$ on $K$. Its forward trajectory stays there at constant energy, forcing $y=z=1$ and then $F=0$ from the square. The sum identity gives $x=1$. Thus the equilibrium belongs to $K$, implying convergence by local asymptotic stability.

Run `python3 -I -B mixed.py` in this directory. The checker uses only rational arithmetic, with exponential bounds from Taylor sums through degree 36 and the first omitted term times a geometric majorant. For a polynomial $\sum c_{ij}s^it^j$ of bidegree $(m,n)$, the tensor Bernstein coefficients are $\sum_{i\le k,j\le l}c_{ij}\binom ki\binom lj/(\binom mi\binom nj)$. Since the basis is nonnegative and sums to 1, positive coefficients imply positivity on the unit square. If necessary the checker bisects by adjacent averages. The five polynomial checks use 16 terminal boxes in total, maximum depth four. This is a written proof with finite arithmetic certificates, without Lean verification or an unrestricted stability claim.
