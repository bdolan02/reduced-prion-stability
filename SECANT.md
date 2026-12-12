# A uniform rate of two sevenths

**Theorem.** For the autonomous system of [Gabriel (2015), equations (13)–(18)](https://arxiv.org/pdf/1406.1807#page=7) with the [parameters and equilibrium of the main note](NOTE.md), assume $R_0>1$. If
$$
 a=\delta/\mu\ge 2/7 ,
$$
the endemic equilibrium is Lyapunov stable and attracts every positive forward solution. This includes equality, every $p\ge0$, every $\gamma>0$, every $b=Q_\ast/V_\ast>0$ and every saturation $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)\in[0,1)$.

This is a written proof for the [Left to Solve question](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability). The full problem and Lean verification of this extension remain open. The bound is sufficient. It makes no claim of a transition at $2/7$. In the autonomous model it rules out nonconstant positive periodic solutions throughout this range. The argument concerns the reduced equations only.

The starting point is the pair of terms for $y,z$ from the [signed quadratic estimate](SIGNED.md) and the entropy for $x$ from [Section 3 of the main note](NOTE.md). For $x<1$ we integrate a varying coefficient against the derivative of the entropy. This allows different estimates on either side of $D=x$, where the sign of $y'$ changes. A bound from the past values of $y$ controls the one remaining logarithmic term.

## 1. Normalization and the history bound

Use time multiplied by $\mu$ and $x=V/V_\ast$, $z=Q/Q_\ast$, $y=zW^{1/\gamma}$. Put $\alpha=1-\beta$, $d=1-p$, $D=\alpha+\beta y^p z^d$ and $D_1=\alpha+\beta z^d$. The equations are
$$
 x'=a+b-ax-bxy/D,\qquad (\log y)'=x/D-1,\qquad
 (z^\gamma)'=\gamma(y^\gamma-z^\gamma).
$$
The [earlier cases](FilterGlobal.lean) cover $a\ge1$, $\beta=0$ or $p+\gamma\ge1$. We may also assume $\gamma\le5/7$. Indeed for $\gamma>5/7$ and $p+\gamma<1$ the [weighted estimate](NOTE.md#4-an-extension-below-the-line-pgamma1) applies since $1-p-\gamma<2/7\le a+b$ and $(1-2p-\gamma)/\gamma<1$. Henceforth
$$
 2/7\le a<1,\qquad 0<\beta<1,\qquad 0\le p<1,\qquad 0<\gamma<d,\qquad \gamma\le5/7 .
$$

By the [positive orbit and local stability arguments](FILTERS.md) each positive orbit has compact closure in the positive orthant, and $(1,1,1)$ is locally exponentially stable. Work on complete trajectories through the points of the compact omega-limit set. Let $M$ be the maximum of $y$ there. In this proof write
$$
 \lambda=a/b,\qquad X=1-x,\qquad k=1+\lambda X .
$$
Here $\lambda$ denotes only this ratio. From the equation for $x+by$ on bounded complete trajectories,
$$
 k=ay+(1-a)f,\qquad f(t)=\int_0^\infty a e^{-av}y(t-v)\,dv .
$$
In particular $y\le k/a$. At the maximum of $y$, $x=D\ge1-\beta$, so $M\le(1+\lambda)/a$. Also $y(t-v)\le\min(M,y(t)e^v)$ since $(\log y)'>-1$. Splitting the integral at $\log(M/y)$ gives
$$
 k\le y^a M^{1-a}. \tag{1}
$$
When $x<1$, put $r=(1+\lambda)/k>1$. Then $rX<1$ and $(1-X)/k=1-rX$. If also $y\le1$, (1) yields
$$
 u=-\log y\le (1/a-1)\log(r/a)-\log k\le (5/2)\log(7r/2). \tag{2}
$$

## 2. Bounds for the two unchanged terms

Write $L(t)=t-1-\log t$, $Q(x)=(x-1)^2/x$, $G(y)=y^\gamma-1$, $m(y)=G(y)/(y-1)$, $m(1)=\gamma$. The function $m$ is decreasing by concavity. Let
$$
 V_0=\frac{L(y^\gamma)}{\gamma}+\frac{\beta}{\gamma}\int_1^{z^\gamma}
 \frac{v^{d/\gamma}-1}{\alpha+\beta v^{d/\gamma}}\,dv .
$$
Direct differentiation gives
$$
 D V_0'=(x-1)G(y)-R,\qquad
 R=(D/D_1-1)G(y)+(D/D_1)(D_1-1)G(z)\ge0 . \tag{3}
$$
Each product is nonnegative and $R=0$ requires $z=1$.

**For $D>1$**, we have $R\ge\gamma(D-1)^2/D$. To prove this set $g_0(v)=1-1/(\alpha+\beta e^v)$, $i=p\log y$, $j=d\log z$. Then
$$
 R/D=[g_0(i+j)-g_0(j)]G(y)+g_0(j)G(z).
$$
If both variables are at least one, denote the two coefficients by $A_1,A_2$. Since $0\le g_0'\le1$ on $[0,\infty)$, $A_1\le i$ and $A_2\le j$. Thus $R/D\ge\gamma(A_1^2/p+A_2^2/d)\ge\gamma(A_1+A_2)^2$, dropping the first term for $p=0$. If one variable is below one, the other is at least $D$ and its coefficient is at least $g_0(i+j)$. Use $G(D)\ge\gamma\log D\ge\gamma g_0(i+j)$.

**For $D<1$**, put $\Delta=1-D$ and $q=D/D_1$. We will use
$$
\begin{aligned}
 R&\ge\gamma \Delta^2 && (y\ge1),\\
 R/m(y)&\ge \Delta^2 &&(y<1,\ \text{except when } y<z<1),\\
 R/m(y)&\ge \Delta\,(-\log D)/K(u) &&(y<z<1),\qquad
 K(u)=\frac{u}{1-\exp(-u)},\quad K(0)=1 .
\end{aligned} \tag{4}
$$
For $y\ge1$ we have $z\le D$, $q\ge1$ and $1-D_1\ge \Delta$. The second product in (3) suffices since $m(z)\ge\gamma$. If $z\ge1$ and $y<1$, then $y\le D$ and $1-q\ge \Delta$, so the first product suffices.

If $z\le y<1$, then $(1-z^\gamma)/(1-y^\gamma)\ge(1-z^d)/(1-y^d)$. Indeed $(1-\exp(-cA))/(1-\exp(-cB))$ decreases in $c>0$ when $A\ge B>0$, by logarithmic differentiation and monotonicity of $t/(\exp(t)-1)$. Put $l=1-q$, $B_1=1-D_1$, $h=1-y^d$. Then $l+qh\le1-y$ since $q\ge y^p$, and $B_1\le1-z^d$. Cauchy's inequality gives
$$
 R/m(y)\ge(1-y)(l+qB_1^2/h)\ge(l+qh)(l+qB_1^2/h)\ge(l+qB_1)^2=\Delta^2 .
$$

Finally let $y<z<1$. Now $(1-z^\gamma)/(1-y^\gamma)\ge\log z/\log y$ by the reversed monotonicity and the limit at $c=0$. Let $\nu=\beta z^d/D_1$, $c_0=(1-q)/\Delta\in[0,1]$. We have $q=1-\nu+\nu y^p$ and $c_0\ge\nu p$ since $1-y^p\ge p(1-y)$ and $y\le D$. Concavity of the logarithm gives
$$
 \log D\ge\nu p\log y+\beta d\log z
 \ge c_0\log y+(1-c_0)\log z .
$$
The last step uses $\nu p+\beta d\le1$ and $\log y<\log z<0$. The two terms in (3), with $q(1-D_1)=\Delta(1-c_0)$, now give the last inequality in (4).

## 3. A variable weight below $x=1$

Put $A=2/7$, $s=3/5$, $B=18/25$. For $0\le t<1$ define
$$
 H(t,y)=
 \begin{cases}
 m(y)(1+\lambda t g(y))^{-s},\quad g(y)=1+(1-y)/5,&0<y\le1,\\
 \gamma y^{-2A}(1+\lambda t y^{-A})^{-s},& y\ge1 .
 \end{cases}
$$
The formulas agree at one. Define
$$
 V=V_0+\frac1b
 \begin{cases}
 \gamma L(x),&x\ge1,\\
 \displaystyle\int_0^X\frac{t H(t,y)}{1-t}\,dt,&x<1 .
 \end{cases}
$$
Denote the integral in the second line by $U(X,y)$. The key bounds on the two smooth pieces are
$$
 0\le -yH_y\le A(2H+tH_t),\qquad
 0\le -yU_y\le A Q(x) H(X,y). \tag{5}
$$
The second follows from the first by integrating $(t^2 H)_t/(1-t)$ and using the nonnegative derivative of $1/(1-t)$. This is the reason for integrating the coefficient inside $U$.

Above $y=1$, direct differentiation gives equality in the upper bound for $H$ and $2H+tH_t\ge(2-s)H$. Below one, write $\ell=-ym'(y)/m(y)$. Then
$$
 \frac y7\le\ell\le\frac1{-\log y}-\frac y{1-y}
 \le\frac12-\frac{1-y}{12}-\frac{(1-y)^2}{24}
 \le\frac25+\frac{3y}{5(6-y)}. \tag{6}
$$
Indeed $m(y)=\gamma\int_0^1(1-v+vy)^{\gamma-1}dv$. Differentiating shows $\ell$ is $(1-\gamma)y$ times the mean of $v/(1-v+vy)$ with this increasing density. Its mean of $v$ is at least $1/2$ by pairing $v$ with $1-v$, giving the lower bound. The first upper bound follows from $\gamma/(\exp(-\gamma\log y)-1)\le1/(-\log y)$. For the next one set $w=1-y$. The product
$$
 (1-w/2-w^2/12-w^3/24)\sum_{n\ge1} w^{n-1}/n
$$
is at least one. The coefficients of degrees one through three vanish and each later coefficient is positive since for $n\ge5$ the sum $n/[2(n-1)]+n/[12(n-2)]+n/[24(n-3)]$ is decreasing and below one. The final comparison in (6), after multiplication of the difference by $120(6-y)$, reduces to $18-51y+50y^2-5y^3\ge18-51y+45y^2>0$.

For $h=\lambda t g/(1+\lambda t g)$ the two sides of the upper inequality in (5) divided by $H$ are $\ell-shy/(6-y)$ and $A(2-sh)$. At $h=0$ use $\ell\le1/2$, and at $h=1$ use (6) and $A(2-s)=2/5$. Affinity proves the comparison. The lower bound follows from $y/7\ge s y/(6-y)$.

**Endpoint of the integral.** Write $H_\ast=H(X,y)$ and $J=m(y)/H_\ast$ for $x<1$. We claim
$$
 H_\ast\le m(y),\qquad H_\ast\le\gamma\quad (y\ge1),\qquad
 J\le k^B\quad (y\le1). \tag{7}
$$
Below one, $(1+\lambda Xg)^s\le k^{sg}\le k^B$ by Bernoulli's inequality. Above one the second claim is immediate. For the first it suffices to have
$$
 \frac{y-1}{\log y}\le y^{2A}(1+\lambda X y^{-A})^s
$$
because $G(y)\ge\gamma\log y$. Write $v=\log y>0$. The series estimate
$$
 \frac{y-1}{\log y}=\sqrt y\,\frac{\sinh(v/2)}{v/2}
 \le\sqrt y\,\exp(v^2/24)
$$
follows from $(2n+1)!\ge6^n n!$ by induction. For $1<y\le5$, $v<12/7$, giving $v^2/24\le v/14$. For $5\le y\le6$, $v<2$ gives $v^2/24-v/14\le1/42$. Here $k\ge ay$ yields $1+\lambda X y^{-A}\ge1+(3/7)6^{-2/7}>6/5$, and $s\log(6/5)>1/42$. For $y\ge6$, use $1+\lambda X y^{-A}\ge k y^{-A}\ge A y^{1-A}$ and $2A+s(1-A)=1$. Indeed $y\log y/(y-1)$ is increasing and at six exceeds $32/15>(7/2)^s$. This proves (7).

## 4. Decrease of the energy

All differentiations along a trajectory are valid almost everywhere. The function $V$ is locally Lipschitz. At $x=1$ the added terms vanish to second order in $x-1$. At $y=1$ the adjacent values agree, and $y'=0$ almost everywhere on this level set, so either formula gives the same derivative there.

When $x>1$, (3) gives
$$
 D V'=-R+(x-1)[G(y)-\gamma(y-D)]-\gamma(1+\lambda)D Q(x).
$$
Concavity bounds the square bracket by $\gamma(D-1)$. For $D\le1$ this proves strict decrease. Otherwise put $w=(D-1)/D$, $Z=x-1$. Section 2 bounds the first two terms divided by $\gamma D$ by $w Z-w^2\le Q(x)$. Indeed the maximum for $0\le w\le1$ is $Z^2/4$ for $Z\le2$ and $Z-1$ for $Z\ge2$. This proves strictness since $\lambda>0$.

Suppose $x<1$. Since $U_X=XH_\ast/x$, (3) yields the exact identity
$$
 \frac{D V'}{H_\ast}=
 -\frac{R}{H_\ast}+X(1-D)+X(J-1)(1-y)
 -(1+\lambda)D Q(x)+\frac{(D-x)(-yU_y)}{bH_\ast}. \tag{8}
$$
Only $y<1$ can give a positive third term. In that case $J-1\le B\lambda X$ by (7) and concavity.

If $D>x$, then $X(1-D)< D Q(x)$ and (5) bounds the last term by $\lambda(D-x)Q(x)$ since $A\le a$. The third is at most $B\lambda x Q(x)$. Thus (8) is strictly negative.

If $D\le x$, the last term is nonpositive. Put $\Delta=1-D\ge X$. For $y\ge1$, (4) gives $R/H_\ast\ge \Delta^2\ge X\Delta$, proving strictness. For $y<1$, use
$$
 X\Delta+X(J-1)(1-y)\le JX\Delta+X(J-1)D .
$$
Consequently
$$
 \frac{D V'}{J H_\ast}\le X\Delta-R/m(y)-C D Q(x),\qquad
 C=\frac{1+\lambda-B\lambda x}{J}
 \ge k^{1-B}[B+(1-B)r]>0 . \tag{9}
$$
Here $\lambda x=(1+\lambda)-k$. The second line of (4) finishes the argument unless $y<z<1$.

## 5. The logarithmic case

Using (2), the bounds $0\le K'\le1$ on the positive half-line and the tangent bound for $\log r$ at $9/4$, we have
$$
 K(u)\le 33/10+(5/2)\log r
 <33/10+(5/2)(41/50+4r/9-1)<4[B+(1-B)r].
$$
For the initial constant use $(5/2)\log(7/2)<63/20$ and $\exp(63/20)>22$, so $K((5/2)\log(7/2))<33/10$. The derivative bounds follow from $\exp(\pm u)\ge1\pm u$. Since $(1-X)/k=1-rX$, weighted AM–GM and (9) give
$$
 [B+(1-B)r]\left(X+\frac{1-X}{C}\right)
 \le [B+(1-B)r]X+(1-X)^B(1-rX)^{1-B}\le1 .
$$
Hence $K(u)[X+(1-X)/C]<4$.

Write $v=-\log D>0$. By (4), $X\Delta-R/m(y)\le \Delta(X-v/K(u))$, so we need only consider $v<XK(u)$. Put $h=X/[X+(1-X)/C]\in(0,1)$ and $s_0=v/(4h)\in(0,1)$. Then
$$
 \frac{X\Delta-R/m(y)}{C D Q(x)}
 \le\frac{1-h}{h}(\exp(v)-1)\left(1-\frac v{XK(u)}\right)
 \le\frac{1-h}{h}(\exp(4hs_0)-1)(1-s_0)<1 .
$$
For the final step take logarithms in the equivalent comparison
$$
 4hs_0<\log(1-s_0+s_0 h)-\log(1-s_0)-\log(1-h).
$$
Both sides vanish at $h=0$. The derivative of the right side is $1/[(1-s_0+s_0h)(1-h)]\ge4s_0$ by $t(1-t)\le1/4$ at $t=s_0(1-h)$, with equality at most once. This proves strict decrease in the last case.

### A shorter comparison checked in Lean

The [standalone Lean file](extras/SecantLog.lean) gives another proof of the last scalar inequality, allowing equality in $K(X+x/C)\le4$. Put $t=x/C>0$, $r=\sqrt D$ and $\widehat R=R/m(y)$. For $0<D<1$ the strict inequality $\log u>2(u-1)/(u+1)$ at $u=1/r$ implies
$$
 (1-D)(-\log D)>4(1-r)^2 .
$$
Completing a square gives
$$
 (X+t)(1-r)^2-\left(X(1-D)-D X^2/t\right)
 =\frac{(t(1-r)-Xr)^2}{t}\ge0 .
$$
Hence if $\widehat R\ge(1-D)(-\log D)/K$ and $K>0$, the last expression in (9) is strictly negative. The declaration `ReducedModel.Secant.logarithmic_sign` checks this implication. The symbol `R` there denotes the divided remainder $\widehat R$. Run `lake env lean extras/SecantLog.lean` from the repository root to see the type and axioms. The history estimate, the input bounds and the stability argument remain outside this file.

## 6. Conclusion and verification

Take a minimum of $V$ on the omega-limit set. Its forward trajectory stays there, so local absolute continuity and the derivative inequalities force constant energy. An open time interval with $x\ne1$ would give strict decrease. Thus $x=1$ throughout, and (3) forces $R=0$ and $z=1$ throughout. The equation for $z^\gamma$ gives $y=1$. The limit set therefore contains the locally stable equilibrium, which implies convergence. The smooth inverse normalization in [the main note](NOTE.md) gives the stated conclusion in the original variables.

[Exact arithmetic checks](secant.py) verify the numerical comparisons and test the identities at rational substitutions. [The output](secant.txt) is reproducible with `python3 -I -B secant.py`. The proof on continuous ranges is the analysis above. No priority or independent human review is claimed.
