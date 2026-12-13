# Global stability through $\gamma=b/2$ at equal normalized rates and $p=0$

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematical research with OpenAI Codex (GPT-6)

**Theorem.** In the positive autonomous limiting system of [Pierre Gabriel (2015)](https://arxiv.org/abs/1406.1807) with $R_0>1$, assume

$$
 \boxed{a=b>0,\qquad p=0,\qquad 0\le\beta\le\tfrac12,\qquad 0<\gamma\le b/2.}
$$

Then the endemic equilibrium is Lyapunov stable and every positive solution exists for all forward time and converges to it. In particular there is no nonconstant periodic solution in the positive octant in this range. The parameters are defined below. At $a=b$ the stated saturation interval corresponds to $2\le R_0\le4$.

The [earlier equal-rate argument](https://github.com/bdolan02/reduced-prion-stability/blob/a7cd1789bb9648a4e0360253e1be35e5f4b95e58/equal-rates/PROOF.md) gave $\gamma\le b/4$. To double that bound we use the [moving reference point](https://github.com/bdolan02/reduced-prion-stability/blob/a7cd1789bb9648a4e0360253e1be35e5f4b95e58/saturation-interval/PROOF.md) with a constant logarithmic coefficient. We retain a negative term proportional to $\gamma/b$ inside an integral. An excursion bound that improves as $\gamma/b$ decreases lets this term control the error down to arbitrarily small positive ratios. The proof below includes the complementary rates and needs no numerical covering.

This is a sufficient condition for stability in the [Left to Solve problem](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability). The [verification notes](VERIFICATION.md) discuss Taprooted's separate periodic-orbit result outside this range.

## 1. Equations and reduction to a compact set

Take $\lambda,\delta,\mu,\tau,M_p,\gamma>0$, $\omega\ge0$, $p=0$, $h_0=\omega M_p$ and $R_0=\lambda\tau/(\delta\mu)>1$. The limiting equations are

$$
 \dot V=\lambda-\delta V-\frac{\tau VW^{1/\gamma}Q}{1+h_0Q},\qquad
 \dot W=\gamma W\left(\frac{\tau V}{1+h_0Q}-\mu W\right),\qquad
 \dot Q=\mu Q(W-1).
$$

At the unique positive equilibrium $W=1$, $\tau V_\ast=\mu(1+h_0Q_\ast)$ and $\lambda=\delta V_\ast+\mu Q_\ast$. Thus

$$
 V_\ast=\frac{\mu+\lambda h_0}{\tau+\delta h_0},\quad
 Q_\ast=\frac{R_0-1}{\tau/\delta+h_0},\quad
 a=\frac{\delta}{\mu},\quad b=\frac{Q_\ast}{V_\ast},\quad
 \beta=\frac{h_0Q_\ast}{1+h_0Q_\ast},\quad R_0=\frac{1+b/a}{1-\beta}.
$$

Set $x=V/V_\ast$, $z=Q/Q_\ast$, $y=zW^{1/\gamma}$, $u=\log y$, $v=\log z$, $\alpha=1-\beta$, $D=\alpha+\beta z$, $P=x/D$, $S=x+by$. With primes denoting differentiation in time scaled by $\mu$, the identity $a=b$ gives

$$
 x'=b(2-x-yP),\quad u'=P-1,\quad v'=e^{\gamma(u-v)}-1,\quad
 S'=b(2-x-y),\quad (z^\gamma)'=\gamma(y^\gamma-z^\gamma). \tag{1}
$$

The coordinate change has smooth inverse with $W=(y/z)^\gamma$. The positive time scaling preserves convergence and stability.

For any positive initial state, $S'\le 2b-\min(b,1)S$ bounds $x,y$ above, and the last equation bounds $z$ above. Since $D\ge1/2$, the equation for $x$ gives a positive lower bound. Also $u',v'\ge-1$, giving continuation at every finite time. During an interval with $y\le1/4$, comparison with $x'\ge b(2-3x/2)$ forces $x\ge1$ in bounded time. While $z\ge1/2$ there, $v'\le2^{-\gamma}-1<0$ forces $z\le1/2$ in bounded time as well. Both bounds persist until exit, and together imply $u'\ge0$. Before they hold, integrate $u'\ge-1$ from entry or the initial time. This bounds $y$ away from zero, hence also $z$ by (1).

The omega-limit set $\Omega$ is therefore nonempty and compact in the positive octant. There is a complete trajectory in $\Omega$ through each point by taking limits of time translates on bounded intervals, using bounded velocity and the integral equations. The characteristic polynomial at $(x,u,v)=(1,0,0)$ is

$$
 t^3+(2b+\gamma)t^2+(2b\gamma+b+\beta\gamma)t+b\gamma(1+\beta).
$$

The coefficients are positive and $(2b+\gamma)(b+\beta\gamma)>b\gamma(1+\beta)$. The cubic Hurwitz criterion and linearization give local asymptotic stability. It suffices to show the equilibrium belongs to $\Omega$, because the original trajectory then enters its attracting neighborhood.

Write $\mathcal L(t)=t-1-\log t$ for $t>0$. If $\beta=0$, then $(\mathcal L(x)/b+\mathcal L(y))'=-2(x-1)^2/x$. This energy has a limit and is constant on $\Omega$. Hence $x=1$ there, then $y=1$ by (1), then $z=1$ by the bounded complete solution of the last equation. Assume $\beta>0$ below.

## 2. Bounds for $0<b\le3/20$

Sections 2–5 concern this range. Let $c=\gamma/b\in(0,1/2]$, $m=1-b$, $d=\beta z$, $C=d-\beta$ so $D=1+C$. Finite decimals are rationals. All bounds on states in these sections are on $\Omega$.

### A maximum comparison

At any maximum of $S$ we have $x+y=2$, so $S\le2$. Thus $bu\le b\log(2/b)\le .40$ by monotonicity and $\log(40/3)<2.6$. We claim

$$
 z\le 1.71,\qquad z\le1+2.4c. \tag{2}
$$

For $z\ge1$ take $L(z)=1+1.35\sqrt{1-1/z}$ and
$$
 B_0=\int_1^z L(\xi)\,d\xi+c(S+bu).
$$
We have $(S+bu)'/b=1-y-CP$. Since $13\gamma\le1$, concavity gives $z'/\gamma\le13z[(y/z)^{1/13}-1]$. For $l=L(z)$ maximize the resulting bound for $lz'/\gamma+1-y$ over $y>0$ at $y=z l^{13/12}$ to get
$$
 B_0'/\gamma\le 1+z(12l^{13/12}-13l)
 \le 1-z+\frac{13}{24}(1.35)^2(z-1)<0\quad(z>1).
$$
The function in parentheses has value $-1$, derivative zero at one and second derivative at most $13/12$ for $l\ge1$.

If $Z_0=\max_\Omega z>1$, the maximum of $B_0$ on $\Omega\cap\{z\ge1\}$ must be at $z=1$ by considering the complete trajectory through a maximizer. At $z=Z_0$ we have $y=Z_0$, $S\ge bZ_0$ and $u>0$. Therefore

$$
 Z_0-1\le\int_1^{Z_0}L(\xi)\,d\xi
 \le c\,[2+b\log(2/b)-bZ_0]\le 2.4c .
$$

If $Z_0\ge1.71$, then $b\log(2/b)-1.71b\le2e^{-2.71}<.20$ by maximization in $b$. This gives an integral at most $1.10$. But integrating $1+1.35\sqrt{(\xi-1)/1.71}$ up to $1.71$ gives more than $.71(1+.90\cdot.64)>1.10$. This proves (2).

### Low excursions

Set $D_0=\max(1,\max_\Omega D)\le\min(1.355,1+1.2c)$ and $r_0=7/(4D_0)\ge350/271>1$. While $y\le1/4$ we have $N_0=S-b/4\le x$ and
$$
 N_0'\ge b(7/4-N_0).
$$
If the interval extended to the infinite past, comparison would give $P\ge r_0$ throughout, contradicting boundedness of $u$. At entry $N_0=x>0$. At elapsed time $t$ we get $P\ge r_0(1-e^{-bt})$. Integrating the positive part of the deficit from one gives
$$
 -bu\le b\log4+g(D_0),\qquad
 g(D_0)=1-(r_0-1)\log\frac{r_0}{r_0-1}.
$$
The same bound holds when $y>1/4$. The function $g$ increases, since its derivative is $[r_0\log(r_0/(r_0-1))-1]/D_0>0$. This derivative is less than one because $r\log(r/(r-1))$ decreases for $r>1$ and $\log(350/79)<1.50$. Also $g(1)<.37$ and $g(1.355)<.57$ by $\log(7/3)>.84$ and $\log(350/79)>1.48$. At both extrema of $z$ we have $y=z$. With $\log4<1.4$ this gives

$$
 -\min(.78,.58+1.2c)\le bu,bv\le .40. \tag{3}
$$

### Slopes

For any real $s$ let
$$
 h=e^s,\qquad q_s=\frac{e^{bc(s-v)}-1}{b}=c(s-v)M_s,\qquad
 M_s=\int_0^1 e^{tbc(s-v)}\,dt,\qquad q=q_u .
$$
For $s$ between $u$ and $v$, (3) gives $|\gamma(s-v)|\le .59$. On that interval the following estimates apply. The tangent and chord estimates for the exponential with $e^{.59}<1.81$ give
$$
 .70\le M_s\le1.405,\qquad |q_s|\le.705|s-v|,\qquad
 \partial_s q_s\le.905,\qquad |bq_s|\le.81. \tag{4}
$$
When $s\le v$ use $M_s\le1$. If $u>v\ge0$, the exponent lies in $[0,.20]$ and $e^{.20}<1.222$, so $M_s\le1.111$, $q_s\le.556(s-v)$ and $bq\le.222$.

## 3. A shifted energy and its derivative

Here $\beta$ denotes the normalized saturation fraction. Gabriel's fragmentation coefficient does not occur as a separate parameter in (1). We use $k$ below for the shift coefficient and write the power in the original equations explicitly as $1/\gamma$.

Use the functions of $v$ and constants
$$
 w=1-C,\quad \hat u=\log w,\quad k=\tfrac14,\quad
 f=m-bk/w,\quad Z=fd,\quad \eta=\tfrac13 .
$$
By (2), $.645\le w\le1.5$, $d\le.855$, $f>.79$, and
$$
 2f\ge1.625-.14c. \tag{5}
$$
Indeed $1/w=1+C/w\le1+1.2c/.645$. The reference value $y=w$ makes $2-D-y=0$. Center the logarithm at this same value and put
$$
\begin{aligned}
 G&=y-w,\quad N=k(u-\hat u),\quad J=b(G+N),\\
 r&=1+b-S+mC-bN=D-x-J,\\
 H&=mG-bN+Zq,\qquad F=DH+kJ .
\end{aligned}
$$
A subscript $s$ on any of these expressions means evaluation at $(s,v)$ in place of $(u,v)$, with $h=e^s$. Use partial derivative symbols for differentiation. Since $\partial_v C=d$ and $\partial_v\hat u=-d/w$, equation (1) gives
$$
 Du'=-(r+J),\qquad r'=b(H-r-ku'),\qquad
 \partial_v J=d-Z,\qquad \partial_v H=Z+q\,\partial_v Z-cZe^{\gamma(u-v)} .
$$

Define the potential
$$
 \Psi(u,v)=\int_v^u F_s\,ds+
 \int_0^v\left[F(t,t)+Z(t)J(t,t)/b+\eta C(t)/c\right]dt,
 \qquad \mathcal E=\frac{r^2}{2b}+\Psi .
$$
All functions here are smooth on a neighborhood of the required set since $w>0$ on the entire interval of $v$ between its extrema and zero. Set
$$
 K=\partial_v F_s-Z\partial_s J_s/b,\qquad I=q\int_v^u K\,ds .
$$
Then $\Psi_u=F$ and $\Psi_v=ZJ/b+\eta C/c+\int_v^u K\,ds$. Substituting into the derivative of $\mathcal E$ gives
$$
\begin{aligned}
 -\mathcal E'&=(1-k/D)r^2+JH+kJ^2/D-bq\Psi_v,\\
 -\mathcal E'/b&=(1-k/D)r^2/b+kJ^2/(bD)+U-\eta Cq/c-I,\\
 U&=(G+N)(mG-bN).
\end{aligned} \tag{6}
$$

### The kernel

Using $\partial_s J_s=b(h+k)$ and $\partial_v Z/Z=1-bkd/(w^2 f)$, we get
$$
\begin{aligned}
 K/Z
 &= (mG_s-bN_s+k)/f+D-h-2k-Dc+Bq_s\\
 &= 2C-2k+\frac{k}{f}\left[1+b\mathcal L(h/w)\right]-Dc+Bq_s,\\
 B&=d+D\left(1-\frac{bkd}{w^2f}-bc\right),\qquad
 d+.82D\le B\le d+D=\alpha+2d .
\end{aligned} \tag{7}
$$
Here the second equality uses $m=f+bk/w$, $D-w=2C$ and $s-\hat u=\log(h/w)$. The lower bound on $B$ follows from $b\le.15$, $d\le.855$, $w\ge.645$ and $f>.79$. The calculation keeps $k=1/4$ fixed as $\beta$ varies.

For $h\le w$ or $h\le z$, we have
$$
 b\mathcal L(h/w)\le\min(.78,.58+1.2c).
$$
If $w\le h\le z$ use $b(h/w-1)\le.15(1.71/.645-1)$. If $h<w$ set $t=\hat u-s$. When $0<t\le1$ use $bt\le.15$. For $t>1$, $1-e^{-t}>.5>\log(1.5)\ge\hat u$ gives $b\mathcal L(h/w)\le-bs$ and (3) applies. Thus (5) yields
$$
 -2k+\frac{k}{f}[1+b\mathcal L(h/w)]
 \le \frac{k}{f}(-.045+1.34c)\le .43c .
$$
In particular,
$$
 K/Z\le 2C-(D-.43)c+Bq_s \quad\text{if }h\le w\text{ or }h\le z . \tag{8}
$$
For $h\ge w$, using $\mathcal L(h/w)\le G_s/w$ and $f>1/2$ instead gives
$$
 K/Z\le 2C+\frac{bk}{wf}G_s+Bq_s . \tag{9}
$$

### The scalar contribution

Since $G,N$ have matching signs, we have
$$
 U\ge \lambda_1(G^2+|GN|),\qquad
 \lambda_1=\begin{cases}
 .79 & u\ge\hat u,\\
 .60 & u<\hat u,\ v\le0,\\
 .46 & u<\hat u,\ v>0 .
 \end{cases} \tag{10}
$$
For $u\ge\hat u$ use $0\le N\le kG/w$ and $f>.79$. For $u<\hat u$ put $t=\hat u-u$. Since $t/(1-e^{-t})\le1+t$ and $\hat u\le\log(1.5)<.41$, we have
$$
 b|N|\le \frac{k}{w}\,[.15+.78+.15\cdot.41]|G|.
$$
Use $m\ge.85$, $w\ge.645$ everywhere and $w\ge1$ at $v\le0$.

We now prove
$$
 U-\eta Cq/c-I\ge .10G^2, \tag{11}
$$
with strict positivity on the left also at $G=0$, $v\ne0$.

## 4. Reversed integral

Suppose $u\le v$. We have $I=|q|\int_u^v K\,ds$ and (8) holds throughout. If $v\le0$ then $C\le0$, $q_s\le0$ and $D>.43$, so $I\le0$. Since $y\le z\le1\le w$, we have $|G|\ge w-z\ge3|C|$ and $v-u\le\hat u-u=4|N|$. Thus the diagonal term costs at most $(4/9)|GN|$ by $M_u\le1$, covered by (10).

For $v>0$ write $A_+=(2C-(D-.43)c)_+$, where $t_+=\max(t,0)$. Since $C\le1.2c$ and $D\ge1$, $A_+\le1.525C$. Also $Z/B\le d/(d+.82)\le .511$. As $|q_s|\ge.70c(v-s)$, the positive part of the affine upper bound in (8) has triangular area at most $A_+^2/(2\cdot.70cB)$. Hence
$$
 I\le\frac{|q| Z A_+^2}{2\cdot.70cB}
 \le \frac{.511(1.525)^2\cdot.355}{2\cdot.70} C|q|/c
 < .302 C|q|/c\quad(u<v).
$$
For $u=v$ both the integral and the diagonal term vanish. Otherwise the positive contribution $\eta C|q|/c$ strictly exceeds the bound. This proves (11) in this orientation. The case $G=0$, $v\ne0$ here requires $v>0$ and $u=\hat u<v$.

## 5. Forward integral and convergence for small rates

Suppose $u>v$. Combine (8) below the graph with (9) above it. Since $D>.43$ and $q_s\ge0$,
$$
 K\le Z[2C+(\alpha+2d)q_s]+\frac{bkd}{w}(G_s)_+ .
$$
If $u>\hat u$, then on the part above the graph we have $h\ge\max(w,z)\ge1$ and $\partial_s G_s^2=2hG_s$. The last term contributes at most
$$
 \frac{bqkd}{2w\max(w,z)}G^2 \tag{12}
$$
to $I$, and it contributes zero if $u\le\hat u$. We will use $t\le e^t-1$ and $t^2\le.8(e^t-1)$ for $t\ge0$. For the latter retain the first three nonconstant exponential terms and use $t+t^3/6\ge(2/\sqrt6)t^2$.

### When $v\ge0$

Let $l=u-v$ and $E_2=y-z$. We have $l\le E_2$, $l^2\le.8E_2$ and $G=E_2+z-w\ge E_2+3C$. Therefore $G^2\ge12CE_2$ and $l^3\le.8G^2$. We bound the four costs using (4) and its sharper estimates at nonnegative $v$.

| Contribution | Upper bound |
|---|---|
| (12) | $.222k\cdot.855G^2/(2\cdot.645)\le .037G^2$ |
| $2CZql$ | $2\cdot.855\cdot.556\cdot.8CE_2\le .064G^2$ |
| $qZ(\alpha+2d)\int_v^u q_s\,ds$ | $.855\cdot2.21\cdot.556^2l^3/2\le .234G^2$ |
| $\eta C q/c$ | $1.111CE_2/3\le .031G^2$ |

Here $\alpha+2d=D+d\le2.21$. The sum is at most $.366G^2$ and $u>\hat u$, so (10) implies (11).

### When $v<0$

Write $A=-C>0$, $T=\hat u-v>0$ and $X=(u-\hat u)_+$. Then $w=1+A$, $d=\beta w e^{-T}$ and
$$
 d(e^T-1)=(1+\beta)A,\qquad dT^2\le.8(1+\beta)A,\qquad
 dT\le\beta w/e\le.28. \tag{13}
$$

On $[v,u]$ monotonicity and (4) give $q_s\le q_{\hat u}+.905(s-\hat u)_+$. For $s>\hat u$ the derivative estimate is used only between $\hat u$ and $s$. Since $\gamma\le1$, concavity gives $q_{\hat u}\le c(e^T-1)$. Consequently
$$
 2d q_{\hat u}\le 2c(1+\beta)A\le1.5A.
$$
This is covered by $2C=-2A$. Integrate the remaining $2d$ term and use $\int_v^u q_s\,ds\le.705(u-v)^2/2\le.705(T^2+X^2)$ for the $\alpha$ term. Besides (12) we get at most
$$
 .705qZ\alpha T^2+qZ(.705\alpha+.905d)X^2 .
$$
By (13), $Z\le d$ and $\alpha(1+\beta)\le1$, the first term is at most $.705\cdot.8c A q/c\le .282 A q/c$. The diagonal contributes $Aq/(3c)$, leaving a strictly positive remainder.

If $X=0$ no other costs remain. If $X>0$ then $X\le G$, $X^2\le.8G$ and $X^3\le.8G^2$. Since $\alpha+d\le1$, $d\le.5$ and $q\le.705(T+X)$, the second term is at most
$$
 .705\cdot.905\,(dT X^2+dX^3)\le .705\cdot.905\,(.28+.40)G^2\le .435G^2 .
$$
The cost in (12) is at most $.81k\cdot.5G^2/2\le .051G^2$. Together these costs are at most $.486G^2$ when $u>\hat u$, covered by (10). This proves (11), including strict positivity at $G=0$, $v\ne0$.

### Minimum on the limit set

Since $D\ge1/2$, (6) and (11) give
$$
 \boxed{-\mathcal E'/b\ge r^2/(2b)+.10G^2 .}
$$
At a minimum of $\mathcal E$ on $\Omega$ the derivative on a complete trajectory through it must vanish. Thus $r=G=0$, and strictness in (11) forces $v=0$. It follows that $y=z=1$ and $r=1-x=0$. Section 1 now gives global attraction and Lyapunov stability for these rates.

## 6. The complementary rates

We include the [earlier complementary estimates](https://github.com/bdolan02/reduced-prion-stability/blob/a7cd1789bb9648a4e0360253e1be35e5f4b95e58/equal-rates/PROOF.md#6-the-complementary-rates). The first uses only $0<\gamma<1$ and the second works for every $\gamma>0$. In this section $H,J,X,Z,f$ denote local quantities independent of Sections 2–5.

### 6.1. When $3/20\le b<1$

Now $0<\gamma\le b/2<1$. With $\ell(t)=t-1-\log t$, put
$$
 \begin{aligned}
 H(y)&=\gamma y^{\gamma-1},\qquad
 E_0=\ell(y^\gamma)/\gamma+
 \frac{\beta}{\gamma}\int_1^{z^\gamma}
 \frac{t^{1/\gamma}-1}{1-\beta+\beta t^{1/\gamma}}\,dt,\\
 E&=E_0+\frac{\ell(x)}b
 \begin{cases}H(y)&x<1,\\ \gamma&x\ge1.\end{cases}
 \end{aligned}
$$
The energy is $C^1$ at $x=1$ because $\ell(1)=\ell'(1)=0$. Write
$$
 X=1-x,\quad Q_x=X^2/x,\quad \Delta=1-D,\quad
 A=\Delta(1-z^\gamma)\ge0,\quad J=1-y^\gamma+H(y)(y-D).
$$
Differentiating gives $D E_0'=X(1-y^\gamma)-A$ and
$D(\ell(x)/b)'=X(y-D)-2D Q_x$. Thus for $x<1$,
$$
 D E'=-A+XJ-2D H(y)Q_x+(x-D)y H'(y)\ell(x)/b. \tag{14}
$$
If $D\le x<1$, then $z\le D$ and the tangent to $t^\gamma$ at $y$ gives
$J\le 1-z^\gamma+H(y)(z-D)\le 1-z^\gamma$. Hence $XJ\le A$, and the term with $H'$ is nonpositive. We have $E'<0$.

If $x<1$ and $x<D$, the same tangent evaluated at one gives $J\le H(y)\Delta$. Use $X\Delta-DQ_x=-X(D-x)/x$ to get
$$
 D E'/H(y)\le -A/H(y)-D Q_x+
 (D-x)[(1-\gamma)\ell(x)/b-X/x].
$$
For $0<x<1$, $-\log x\le (1-x)/\sqrt{x}$ follows from $2\sinh(t/2)\ge t$ at $t=-\log x$. Hence
$$
 (1-\gamma)x\ell(x)/X\le\sqrt{x}-x\le(3/20)(2-x)\le b(1+X).
$$
The middle gap is $[(17\sqrt{x}-10)^2+2]/340$. The square bracket in the estimate for $D E'/H(y)$ is therefore at most $Q_x$. This leaves at most $-A/H(y)-xQ_x<0$.

Finally suppose $x\ge1$, and set $Z=x-1$. Concavity at one yields
$$
 D E'\le -A+\gamma Z(D-1)-2\gamma D Q_x .
$$
If $D\le1$ this is strictly negative for $x>1$. If $D>1$, let $h_1=1-1/D$. Since $z\ge D$, $z^\gamma-1\ge\gamma\log D\ge\gamma h_1$ and $A/D\ge\gamma h_1^2$. The inequality $h_1 Z-h_1^2\le Q_x$ follows from
$$
 (1+Z)(Q_x-h_1Z+h_1^2)=(1-h_1)(Z^2-h_1 Z+h_1^2)+h_1^3\ge0 .
$$
Again $E'<0$ if $x>1$. Thus $E$ is nonincreasing and bounded below on the compact orbit closure. It is constant on $\Omega$, where equality requires $x=1$ and then $A=0$, giving $z=1$. On an entire trajectory there, (1) forces $y=1$.

### 6.2. When $b\ge1$

Along a bounded entire trajectory in $\Omega$ let $f(t)=\int_0^\infty b e^{-bs}y(t-s)\,ds$. Then $f'=b(y-f)$ and $S'=b(2-S)+b(b-1)y$. Boundedness throughout the past gives $S=2+(b-1)f$, so
$$
 x-1=-b(y-1)+(b-1)(f-1).
$$
Let $M=\max_\Omega |y-1|$. Both $|f-1|$ and $|z-1|$ are at most $M$, the latter by $y=z$ at extrema of $z$. At a point attaining $M>0$, $u'=0$, hence $x=D$. It follows that $bM\le (b-1+\beta)M$, impossible since $\beta<1$. Thus $y=1$ throughout $\Omega$, and $z=x=1$ follows. This completes the proof.

The result concerns the limiting ODE for each fixed admissible parameter choice. No uniform convergence speed, conclusion about the full growth-fragmentation equation or experimental implication is claimed.
