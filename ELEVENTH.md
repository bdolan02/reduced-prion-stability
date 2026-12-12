# Global stability for $\delta/\mu\ge 1/11$ at every positive coupling

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematics with OpenAI Codex (GPT-6)

**Theorem.** Consider the [autonomous limiting equations](NOTE.md#1-statement-and-normalization) from [Pierre Gabriel (2015), equations (13)–(18)](https://arxiv.org/abs/1406.1807). If $R_0>1$ and

$$
 \boxed{\quad a=\delta/\mu\ \ge\ 1/11\quad},
$$

the endemic equilibrium is Lyapunov stable and attracts every positive solution. This holds for every $p\ge0$, $\gamma>0$, $b=Q_\ast/V_\ast>0$ and every admissible saturation. In particular no nonconstant positive periodic orbit exists in this range.

This extends [the one-tenth theorem](UNIFORM_TENTH.md) to $1/11\le a<1/10$. For instance it covers $a=0.095$ at every positive coupling. The argument is a computer-assisted written proof. The [unrestricted problem](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability) remains open for part of $0<a<1/11$. There is no claim of a common convergence rate, a Lean verification of this theorem, or an extension to the full growth-fragmentation equation.

**Why the history matters.** The proposed energy can increase at some points of the positive octant. A point of an omega-limit set has an entire bounded trajectory behind it. Two estimates exploit that fact. Below $y=1$ the history bounds the possible deficit in $x$. Above $y=1$ a hypothetical nonnegative derivative forces a lower bound on the denominator $D_1$. That bound makes the recent past of $y$ too large for the exact weighted average recorded by $x$, or forces an impossible nonpositive past value of $x$.

## 1. Reduction and energy

By [UNIFORM_TENTH](UNIFORM_TENTH.md) and the [earlier cases](NOTE.md), it suffices to treat

$$
 1/11\le a\le 1/10,\qquad \lambda=a/b>0,\qquad
 0<\gamma<d=1-p\le1,\qquad 0<\beta<1 .
$$

Here $\lambda$ denotes the ratio, distinct from the source rate in Gabriel's notation. Put $x=V/V_\ast$, $z=Q/Q_\ast$, $y=zW^{1/\gamma}$ and $\beta=\omega M_pQ_\ast/(1+\omega M_pQ_\ast)$. Scaling time by $\mu$ gives

$$
\begin{aligned}
 D&=1-\beta+\beta y^p z^d,\quad D_1=1-\beta+\beta z^d,\quad P=x/D,\\
 x'&=b[1+\lambda(1-x)-yP],\quad (\log y)'=P-1,\quad
 (z^\gamma)'=\gamma(y^\gamma-z^\gamma).
\end{aligned}
$$

Fix a positive solution. By [FILTERS](FILTERS.md#positive-orbit-bounds), its omega-limit set is compact in the positive octant and each point of the set lies on a complete trajectory there. Work on these trajectories. The equilibrium is [locally asymptotically stable](FILTERS.md#local-stability-and-checks).

Write $X=1-x$, $t=y^{1/11}$ and $m=(y^\gamma-1)/(y-1)$ with $m(1)=\gamma$. Choose $F(t)$ for $t\le1$ from the [five rows of the low-side lemma](ELEVENTH_LOW.md#1-profiles-and-identities) according to the **fixed parameters** $\lambda,\gamma$. Choose either applicable row at a shared endpoint. Every row gives $F(1)=4$. Continue the same $F$ above one by

$$
 F(t)=\begin{cases}
  6t-2 &1\le t\le21/20,\\
  t[86/21+(11/20)(t-21/20)] &21/20\le t\le13/10,\\
  t(86/21+11/80)&t\ge13/10 .
 \end{cases}
$$

At the two joins the values of $F/t$ agree. Let $g=Fm/(11\gamma)$ and $L(v)=v-1-\log v$. The single continuous energy is
$$
\begin{aligned}
 V_0&=\frac{L(y^\gamma)}\gamma+
 \frac{\beta}{\gamma}\int_1^{z^\gamma}
 \frac{v^{d/\gamma}-1}{1-\beta+\beta v^{d/\gamma}}\,dv,\\
 \mathcal V&=V_0+\frac1b
 \begin{cases}
 \displaystyle U=\int_0^X\frac{s\,m}{(1-s)(1+\lambda s g)}\,ds &x<1,\\
 \gamma L(x)&x\ge1 .
 \end{cases}
\end{aligned}
$$

It is locally Lipschitz. The added terms vanish to second order at $x=1$. Both one-sided formulas at each join are included in the estimates. Along any solution $y'=0$ almost everywhere on each of the finitely many level sets at the joins.

Set $q=D/D_1$ and
$$
 R=(1-q)(1-y^\gamma)+q(1-D_1)(1-z^\gamma)\ge0.
$$
Direct differentiation gives $DV_0'=X(1-y^\gamma)-R$. For $x\ge1$ apply the unchanged sign calculation of [DIVIDED, Section 4](DIVIDED.md). It gives $\mathcal V'\le0$ with strict sign for $x>1$.

For $x<1$ let
$$
 \ell=-ym'/m,\quad \eta=tF'/F,\quad Q=X^2/x,\quad h=\lambda Xg,\quad
 J=1+h,\quad w=h/J,\quad H_*=m/J .
$$
Differentiation using $yg'/g=\eta/11-\ell$ yields
$$
 I_j=J\int_0^1\frac{xv}{(1-Xv)(1+hv)^j}\,dv,\qquad
 11T=\frac{-11yU_y}{QH_*}=\eta(I_1-I_2)+11\ell I_2\ge0 .
$$
Here $I_1\ge I_2>0$ and $0\le\ell\le1$ by concavity of $y^\gamma$ and monotonicity of $ym(y)$. Substitution gives
$$
 \frac{D\mathcal V'}m=
 \left(1-\frac{\lambda XT}{aJ}\right)\frac{X(x-D)}x
 -\frac{\lambda(1-g)}J DQ-\frac{\lambda X^2gy}J-\frac Rm. \tag{1}
$$

For $y\le1$, [the low-side lemma](ELEVENTH_LOW.md) proves strict decrease for $x<1$ with (1). For $y\ge1$ and $D\le x<1$, discard the nonpositive contribution involving $T$ and regroup (1) to obtain
$$
 \frac{D\mathcal V'}{H_*}\le X(1-D)-(1+\lambda)DQ+Xh(1-y)-R/H_*<0 .
$$
Indeed $H_*\le\gamma$, $X\le1-D$, and [SECANT (4)](SECANT.md#2-bounds-for-the-two-unchanged-terms) gives $R\ge\gamma(1-D)^2$.

## 2. Two comparisons for $y\ge1$, $x<1$ and $D>x$

Set $u=1/D$, $r=1/D_1$. Thus $u\le r\le yu$ and $0<xu<1$. Equation (1) becomes
$$
 \frac{\mathcal V'}{\lambda H_*Q}
 =(1-xu)\left(T/a-\frac1{\lambda X}\right)
 -xu\,g(y-1)-1-x\,\frac F{11wX}\frac R{\gamma D}. \tag{2}
$$
Use upper and lower bounds with the following directions, denoted by $A,G,E$ respectively.
$$
 \begin{aligned}
 T/a-\frac1{\lambda X}
 &\le\eta(I_1-I_2)+11\ell I_2-g(1-w)/w\le A,\\
 g(y-1)&\ge G\ge0,\qquad F/(11wX)\ge E>0 .
 \end{aligned}
$$
This uses $11a\ge1$. When $A\le1$ the sign in (2) is strict. Otherwise substitute the bounds before regrouping. With $L_1=A+G$, a necessary condition for nonnegative derivative is
$$
 \frac{A-1}x\ge \mathcal B:=L_1u+\frac F{11wX}\frac R{\gamma D}. \tag{3}
$$

### A bound using the whole denominator

For $D\ge1$ we have
$$
 \frac R{\gamma D}
 =(r-u)\frac{y^\gamma-1}\gamma+(1-r)\frac{z^\gamma-1}\gamma
 \ \ge\ 4(1-\sqrt u)^2 . \tag{4}
$$
If $D_1\ge1$, then $z\ge1$, $u\le r\le1$, $D/D_1\le y^p$ and $D_1\le z^d$. The right side follows by first bounding the sum below by
$$
 \frac{(r-u)\log(r/u)}p+\frac{(1-r)\log(1/r)}d
 \ \ge\ \left(\int_u^1 v^{-1/2}\,dv\right)^2 .
$$
Use Cauchy–Schwarz on each subinterval and then with weights $p+d=1$. For $p=0$ omit the first term since $r=u$. If $D_1<1\le D$, the second product in (4) is nonnegative and the first is at least $(1-u)\log(1/u)$ since $y\ge D$.

Minimizing $L_1u+4E(1-\sqrt u)^2$ in $\sqrt u$ and using $\mathcal B\ge L_1$ if $D<1$ gives, in all cases,
$$
 \mathcal B\ge\frac{4EL_1}{4E+L_1}. \tag{5}
$$

For **all $t\ge3$**, take $A$ bounding $I_1+10I_2$ since $\eta=1$, $G=12$ since $F\ge12$ and $\log t\ge1$, and $E=12/(11wX)$. Equations (3) and (5) involve only $X,w$ after this substitution. The last test in [eleventh_low.py](eleventh_low.py) excludes (3) on 497 closed rectangles by $A\le1$ or strict comparison with (5).

### A necessary lower bound on $D_1$

The part of $\mathcal B$ arising from $L_1u$ and the first product in (4) is at least
$$
 L_1u+B(r-u)\ge Cr,\qquad 0\le B\le G/(wX),\qquad
 C=\min\{L_1,B+(L_1-B)/y\}.
$$
Minimize the affine expression over $r/y\le u\le r$. The other product is nonnegative. If $v$ bounds $(A-1)/x$ from above, (3) forces $D_1\ge D_*:=C/v$.

Whenever $D_*>1$ one has $z\ge D_1>1$. For a lower endpoint $\alpha\le\gamma$,
$$
 (z^\gamma-1)/\gamma\ge\log D_1+\tfrac12\gamma\log^2 D_1
 \ge(-\log r)[1+\alpha(D_*-1)/(D_*+1)].
$$
Use $e=E$ first, then repeat with $e=E[1+\alpha(D_*-1)/(D_*+1)]$ using the updated $D_*$. In each pass $v\ge Cr+2e(1-r)^2/(1+r)$ is necessary, giving
$$
 (C+2e)r^2+(C-4e-v)r+2e-v\le0 . \tag{6}
$$
A negative discriminant or a nonpositive upper bound on the larger root rules this out. Otherwise the reciprocal of that upper bound can increase $D_*$.

## 3. Exclusion by the recent past

For a component $j$ write $j_s=j(\tau-s)$ at lag $s\ge0$ from a fixed time $\tau$. Put
$$
 k=1+\lambda X,\quad N=1+\lambda,\quad f=(k-ay)/(1-a),\quad
 \sigma=\lambda/y,\quad Y_s=y_s/y.
$$
From $k'=a(yP-k)$ and $f'=a(y-f)$, boundedness on the complete trajectory gives
$$
 k=ay+(1-a)\int_0^\infty a e^{-as} y_s\,ds.
$$
In particular $k_s>a y_s$ and $x_s<1+1/\lambda$. For every finite $s\ge0$,
$$
 \begin{aligned}
 K_{\rm true}:=\frac{k}{y}
 &=\frac1y+\sigma X=\frac1y+\frac w{(1-w)g y}\\
 &>\frac1{11}+\frac{10}{121}\int_0^s H(v)\,dv,\qquad H(v)=e^{-v/10}Y_v . \tag{7}
 \end{aligned}
$$
Here $a(1-a)\ge10/121$ and the omitted tail is strictly positive.

### Preserving a lower bound on the denominator

Take $0<\gamma\le\Gamma\le1/5$ for the history test. Choose $q_*\ge1$ so that
$$
 q_*\ge\begin{cases}
 \max(1,(y/D_*)^\Gamma)&D_*>1,\\
 y^\Gamma/D_*&D_*\le1 .
 \end{cases}
$$
While $y_s\ge1$ and $\Gamma q_* s<1$ we claim
$$
 D_s\ge D_{1,s}\ge D_* e^s B_s,\qquad B_s=(1-\Gamma q_*s)^{1/\Gamma}. \tag{8}
$$

Indeed $Y_s\le e^s$ and direct integration yields
$$
 z_s^\gamma=e^{\gamma s}\left(z^\gamma-\gamma\int_0^s e^{-\gamma v}y_v^\gamma\,dv\right)
 \ge e^{\gamma s}(z^\gamma-\gamma s y^\gamma).
$$
For $c=\gamma/d\in(0,1)$ and $A_0=\gamma s y^\gamma$, the function $v\mapsto(v^c-A_0)_+^{1/c}$ is convex and nondecreasing. Where positive its derivative is $(1-A_0/v^c)^{1/c-1}$. Also $1\ge e^{ds}(1-A_0)_+^{1/c}$ since $y\ge1$. Apply Jensen with inputs $1,z^d$ and weights $1-\beta,\beta$ to get
$$
 D_{1,s}\ge e^{ds}(D_1^{\gamma/d}-A_0)_+^{1/c}
 \ge D_*[e^s(1-\gamma q_*s)^{1/\gamma}]^d .
$$
For the last inequality use $y^\gamma/D_*^{\gamma/d}\le q_*$ in both ranges of $D_*$. This also works if $D_*<1$, where one cannot infer $z\ge D_*$. The bracket is at most one and replacing $\gamma$ by $\Gamma$ decreases it by concavity of the logarithm. This proves (8), as $d\le1$. Both $B_s$ and $e^s B_s$ are nonincreasing.

### A finite comparison with explicit error directions

Suppose $y_l\le y\le y_u$, $\sigma_l\le\sigma\le\sigma_u$ with $\sigma_l>0$, $K_{\rm true}\le K$. Use steps of length $\Delta=1/n$ with right endpoints $s_j$. Let $B_j,E_j$ be positive lower bounds on $D_*B_{s_j}$ and $D_*e^{s_j}B_{s_j}$, respectively. Until any first crossing of $y_s=1$, (8) implies
$$
 \frac{dx_s}{ds}=a\left[\left(1+\frac{Y_s}{\sigma D_s}\right)x_s-
 (1+1/\lambda)\right]\le a(C_j x_s-m_j),\qquad
 C_j=1+\frac1{\sigma_l B_j},\quad m_j=1+\frac1{y_u\sigma_u}.
$$
Let $v_0$ be an upper bound on $x_s$ at step start, initially $x_{\max}$. For $C_j<10n$ put
$$
 d_j=C_jv_0-m_j,\quad
 U=v_0+\begin{cases}
 d_j/(11n)&d_j\le0,\\
 d_j/(10n-C_j)&d_j>0 .
 \end{cases}
$$
The affine comparison equation gives the increment $d_j(e^{a C_j\Delta}-1)/C_j$. Use $1\le(e^v-1)/v\le1/(1-v)$ for $0<v<1$, with the appropriate endpoint of the $a$ interval. The comparison solution is monotone. Throughout the step we have
$$
 x_s\le M=\min\{M_*,\max(v_0,U)\},\qquad M_*=1+1/(y_l\sigma_l),\qquad
 H'(s)\ge A_j H(s),\quad A_j=9/10-M/E_j .
$$
For a lower bound $g_0$ on $H$ at step start, initially one, first require
$$
 y_l g_0(1+\Delta\min(A_j,0))>1.
$$
Since $y_s=y e^{s/10}H(s)$, the tangent inequality for the exponential precludes a first crossing during this step. A box touching $y=1$ cannot pass this strict test at the first step. Only after the test can $U\le0$ give a contradiction. Otherwise add a lower bound to the running integral and update the step endpoints by
$$
 \begin{aligned}
 \int_{s_{j-1}}^{s_j}H(s)\,ds &\ge g_0\Delta(1+\Delta A_j/2),\\
 g_{\rm next}&=g_0[1+\Delta A_j+(\Delta A_j)_+^2/2],\\
 v_{\rm next}&=\min\{U,M_*-g_{\rm next}/(11\sigma_u)\}.
 \end{aligned}
$$
The second bound follows by the tangent for negative arguments and Taylor's inequality for nonnegative arguments. The third uses $k_s>a y_s$. A nonpositive upper endpoint contradicts positivity. An accumulated lower integral $I$ with $11+10I>121K$ contradicts (7). Every unsuccessful history attempt requests further subdivision.

### An explicit point with increasing energy

At $a=\gamma=1/11$, $\lambda=10$, $p=0$, $\beta=99/100$, take $x=7/20$, $y=(5/4)^{11}$, $z=(107/100)^{11}$. At this point the expression in (2) lies strictly between $0.00848$ and $0.00850$. The [short check](eleventh_point.py) uses rational arithmetic and enclosures for just $\log(1/x)$ and $\log J$. Thus the energy can increase at an initial point. The proof excludes such a point on the compact limit set.

## 4. Finite verification

The [low-side lemma](ELEVENTH_LOW.md#5-exact-finite-checks) details its scalar, two-variable and three-variable checks. For $1\le t\le3$ the [high-side program](eleventh_high.cpp) bisects closed boxes in $(X,t,w,\gamma)$, starting with $X,w,\gamma$ in $[0,1]$. Actual states have $0<X,w<1$ and $0<\gamma<d$. Both children retain the common face at every split. The program checks the total volume of each band and fails if an unresolved box reaches its size or count limit.

### Bounds for a box

Write $t\in[l,h_t]$, $\gamma\in[\alpha,\Gamma]$ and $s=\log y=11\log t$, with $s_l,s_u$ its endpoints. The code uses `a,b` for the gamma endpoints in `bounds`. Define
$$
 P_0(t)=11\frac y{y-1}-\frac1{\log t},\qquad P_0(1)=11/2 .
$$
This function increases to 11, by differentiating and using $(y-1)/\sqrt y\ge\log y$. By monotonicity of $\ell$ in $\gamma$, the following is an upper bound, evaluated by limits at zero.
$$
 11\ell\le P_0(h_t)-11\alpha/2-
 \frac{55\alpha^2 s_l}{60+\alpha^2s_u^2} . \tag{9}
$$
Indeed $11\ell=11y/(y-1)-11\gamma/(1-e^{-\gamma s})$. The function $\gamma/(1-e^{-\gamma s})$ increases in $\gamma$ by $e^v\ge1+v$. Use
$$
 v\coth v\ge1+\frac{5v^2}{15+v^2},\qquad v=\alpha s/2 .
$$
After multiplication by $(15+v^2)\sinh v$, the difference has coefficients $8j(j-1)(j-2)/(2j+1)!$ at $v^{2j+1}$ for $j\ge0$.

* For $\eta$ take the larger endpoint of each piece. It decreases on the first high piece, increases on the second and equals one thereafter. Substitute upper bounds for $\eta,11\ell$ before expanding $\eta(I_1-I_2)+11\ell I_2$. The resulting coefficient of $I_2$ is always nonnegative in this check, as asserted. Use the closed formulas in [the low-side calculation](ELEVENTH_LOW.md#5-exact-finite-checks), with lower $X$ in both, upper $w$ for $I_1$ and lower $w$ for $I_2$.
* Put $J_0(v)=(e^v-1)/v$, $J_0(0)=1$ and $g_0(t)=F(t)\log t/(y-1)$ with $g_0(1)=4/11$. Then $g=g_0(t)J_0(\gamma s)$ and $g(y-1)=F(t)\log t\,J_0(\gamma s)$. Take the left endpoints for the latter to bound it below by $G$. The product $gy$ increases with $t,\gamma$ since $y\log y/(y-1)$ increases. Bound $g$ below by both the lower $gy$ divided by upper $y$, and $g_0(h_t)F(l)J_0(\alpha s_l)/F(h_t)$ since $\log y/(y-1)$ decreases. Use upper $w$ in the subtraction in $A$.
* Use lower $F$, upper $w,X$ in $E$, upper $w,X$ in the denominator of $B$, and upper $y$ in the formula for $C$ when $B<L_1$. Use lower $x$ in (3). Evaluate (6) with $C,e$ rounded down and $v$ rounded up. The program starts with $D_*$ rounded down and rounds the square root of the integer discriminant up by bisection.
* For (7), enclose $\sigma X=w/[(1-w)gy]$ and then divide by $X$ for bounds on $\sigma$. The lag calculation needs $X_{\min}>0$, $w_{\min}>0$, $w_{\max}<1$ and $\Gamma\le1/5$. It bounds $y^\Gamma$ from above. For $D_*>1$ it uses $D_*^\Gamma\ge1+\Gamma(D_*-1)/(D_*+1)$ in $q_*$, retaining the maximum with one.

### Directed arithmetic

The high-side program uses signed integer arithmetic at scale $10^8$, with 128-bit products and a separate $10^{12}$ scale for logarithms. Each nonnegative quotient is rounded down or up as required. In the negative branch of $d_j$ the language rounds signed division toward zero, which gives the needed upper bound. Compile with signed overflow traps and assertions enabled.

* Compute logarithms from $2\operatorname{atanh}v$, with $0\le v\le1/2$ after powers-of-two reduction for the integral formulas, or $v=(t-1)/(t+1)$ directly for $1\le t\le3$. Sum through power 49 with outward rounding. The remaining tail is at most $2(1/2)^{51}/[51(1-1/4)]<10^{-12}$.
* For $v\ge0$, $1+v/2+v^2/6+v^3/24$ bounds $J_0(v)$ below. Upper exponential bounds are used only when $v\le\Gamma s_u<6$. For $e^v$ sum through degree four and bound the remaining tail by $v^5/[120(1-v/6)]$. Subtracting the constant and dividing the polynomial and tail by $v$ gives the upper bound for $J_0$ by continuity.
* For (8) use $n\in\{4,8,16,32,64\}$ according to box width, up to lag 9. The ratio $B_{s_j}/B_{s_{j-1}}$ is $(1-\Gamma\delta)^{1/\Gamma}$ with $\delta=q_*/[n-\Gamma q_*(j-1)]$. Require the denominator to exceed $q_*$, round $\delta$ up to $\hat\delta\le1$ and use
$$
 1-\hat\delta+(1-\Gamma)\hat\delta^2/2-\hat\delta^3/6 .
$$
  This is a lower bound because the ratio decreases with $\delta$, the fourth derivative is nonnegative for $\Gamma\le1/5$, and the actual cubic coefficient is $-(1-\Gamma)(1-2\Gamma)/6$. For $e^{s_j}$ iterate the degree-three lower Taylor sum for $e^{1/n}$. The other step calculations follow Section 3 with upper bounds on $C_j,M,U$, lower bounds on $m_j,A_j,H,I$, and upper bounds on the necessary $K$. Small-denominator safeguards only abandon the history attempt and request subdivision.

### Results and reproduction

Run from the repository root using Python 3 with assertions and a Clang C++17 compiler with 128-bit integer support. The programs require no downloaded data.

```sh
python3 -I -B eleventh_low.py
python3 -I -B eleventh_point.py
clang++ -std=c++17 -O3 -ftrapv -fsanitize=undefined -fno-sanitize-recover=all eleventh_high.cpp -o /tmp/eleventh_high
/tmp/eleventh_high
```

The [low-side output](eleventh_low.txt) gives 1,989 lower rectangles, 55,273 upper boxes and 497 tail rectangles. The [high-side output](eleventh_high.txt) gives these counts. Each leaf uses one sufficient test.

| $t$ | $A\le1$ | (5) | (6) | $K\le1/11$ | History | Total |
|---|---:|---:|---:|---:|---:|---:|
| 1 to 1.05 | 18 | 7,417 | 0 | 0 | 0 | 7,435 |
| 1.05 to 1.12 | 23 | 65,157 | 0 | 0 | 40,467 | 105,647 |
| 1.12 to 1.20 | 25 | 312,387 | 15 | 0 | 499,607 | 812,034 |
| 1.20 to 1.30 | 43 | 224,852 | 459 | 0 | 1,966,279 | 2,191,633 |
| 1.30 to 1.50 | 136 | 29,176 | 174 | 47 | 87,224 | 116,757 |
| 1.50 to 1.80 | 152 | 3,668 | 7 | 96 | 5,260 | 9,183 |
| 1.80 to 2.20 | 221 | 977 | 0 | 107 | 652 | 1,957 |
| 2.20 to 3 | 539 | 788 | 0 | 129 | 144 | 1,600 |
| **Total** | **1,157** | **644,422** | **655** | **379** | **2,599,633** | **3,246,246** |

### Independent interval checks

The [separate implementations](eleventh_replay/README.md) use different integral bounds and partitions. On the low side they resolve 2,204 lower rectangles and 82,016 upper boxes. On the high side they use 93,846 boxes with an internal subdivision of the exponent interval and 327 tail rectangles. These checks share the mathematical reduction, so they test the interval calculations within that argument.

## 5. Conclusion

The energy is absolutely continuous on compact solution intervals in the limit set. Its derivative is nonpositive almost everywhere, with strict decrease on any interval containing a point where $x\ne1$. Choose a minimum on the compact limit set. On its forward trajectory the energy must stay constant, so $x=1$ throughout. Then $x'=0$ gives $y=D$, hence $y'=1-y$ and $y\to1$. The linear equation for $z^\gamma$ gives $z\to1$ as well. The equilibrium belongs to the original omega-limit set. Local asymptotic stability now gives convergence of the original positive solution and Lyapunov stability. The normalization is invertible in the positive octant. Combining with the earlier cases proves the theorem.
