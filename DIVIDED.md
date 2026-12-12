# A divided difference that controls the full lower sector

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematics with OpenAI Codex (GPT-6)

**Theorem.** Consider the positive solutions of the autonomous reduced system of [Gabriel (2015), equations (13)–(18)](https://arxiv.org/pdf/1406.1807#page=7) under the hypotheses in [the normalization](NOTE.md#1-statement-and-normalization). Assume $R_0>1$. Put $a=\delta/\mu>0$, $b=Q_\ast/V_\ast>0$ and $S=\max(1-\gamma,0)$. Then the endemic equilibrium is Lyapunov stable and attracts every positive solution if

$$
 b\ \ge\ \sup_{0<x<1}\left[S\frac{x(x-1-\log x)}{1-x}-a(1-x)\right]. \tag{1}
$$

In particular $b\ge0.216216595502\,S$ suffices for every $a>0$, $p\ge0$ and admissible saturation. The proof allows equality. The constant bounds this comparison only. It need not be necessary for stability.

The main step proves strict decrease throughout the sector $D\le x<1$ **without (1)**. The weight is the tangent value of a divided difference in the variable $z^d$. This yields an estimate on both sides of $z=y$. Condition (1) enters solely for $x<1$ with $x<D$. This is a written partial result for the [Left to Solve question](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability).

## 1. Setting and energy

Use $x=V/V_\ast$, $z=Q/Q_\ast$, $y=zW^{1/\gamma}$ and time multiplied by $\mu$. The change is invertible in the positive orthant. Set $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$, $\alpha=1-\beta$, $d=1-p$ and $\lambda=a/b$ (this ratio is distinct from the source input rate). Write

$$
 D=\alpha+\beta y^p z^d,\qquad D_1=\alpha+\beta z^d,\qquad q=D/D_1 .
$$

The normalized system is

$$
 x'=b[1+\lambda(1-x)-xy/D],\qquad (\log y)'=x/D-1,\qquad
 (z^\gamma)'=\gamma(y^\gamma-z^\gamma).
$$

The [earlier cases](FilterGlobal.lean) cover $\beta=0$ or $p+\gamma\ge1$. Hence we work with $0<\beta<1$, $0<\gamma<d\le1$ and $p\ge0$. For $L(t)=t-1-\log t$, $X=1-x$, $Q=X^2/x$, $\Delta=1-D$ and $B(t)=1-t^\gamma$, take the two terms from [the earlier secant estimate, Section 2](SECANT.md#2-bounds-for-the-two-unchanged-terms).

$$
 V_0=\frac{L(y^\gamma)}{\gamma}+\frac{\beta}{\gamma}\int_1^{z^\gamma}
 \frac{v^{d/\gamma}-1}{\alpha+\beta v^{d/\gamma}}\,dv,\qquad
 R=(1-q)B(y)+q(1-D_1)B(z).
$$

Both terms of $R$ are nonnegative, and direct differentiation gives $D V_0'=X B(y)-R$.

Define the new coefficient and the full energy by

$$
 H(y)=\frac{\gamma}{d}\frac{y^\gamma-y^{\gamma-d}}{y-1},\quad H(1)=\gamma,\qquad
 E=V_0+\frac{L(x)}{b}
 \begin{cases}
 H(y)&x<1,\\
 \gamma&x\ge1 .
 \end{cases} \tag{2}
$$

The energy is $C^1$ across $x=1$ since $L(1)=L'(1)=0$. It has a strict global minimum at $(1,1,1)$.

The function $y^\gamma-y^{\gamma-d}$ is increasing and strictly concave. Its secant from one shows that $H$ is positive and decreasing. Logarithmic differentiation and the tangent bound $y^d-1\le d(y-1)$ give

$$
 0\le\ell(y)=-\frac{yH'(y)}{H(y)}
 =1-\gamma+\frac1{y-1}-\frac d{y^d-1}\le 1-\gamma=S,
 \qquad \ell(1)=(1+d)/2-\gamma .
$$

For $y\ne1$ the product $(y-1)(y^d-1)$ is positive. Also, applying concavity of $t^{\gamma/d}$ at one with $t=y^{-d}$ gives

$$
 H(y)(y-1)=\frac{\gamma}{d}y^\gamma(1-y^{-d})\le y^\gamma-1 .
$$

Thus $K=B(y)+H(y)(y-D)\le H(y)\Delta$. On $x<1$ we have exactly

$$
 D E'=-R+XK-(1+\lambda)D H(y)Q
       +(x-D)yH'(y)L(x)/b . \tag{3}
$$

## 2. A sign throughout $D\le x<1$

Here the last term of (3) is nonpositive. It suffices to prove $R\ge\Delta K$, since $0<X\le\Delta$ and $R\ge0$ also handles negative $K$.

* If $y\ge1$, then $z\le D<1$, $q\ge1$ and $D_1\le D$. Therefore $R\ge\gamma\Delta^2$ by $1-z^\gamma\ge\gamma(1-z)$. Use $K\le H(y)\Delta\le\gamma\Delta$.
* If $y<1\le z$, then $y\le D$, $D_1\ge1$ and $1-q\ge\Delta$. Hence $K\le B(y)$ and $R\ge\Delta B(y)$.
* Suppose $y,z<1$. Rearranging the two products gives

$$
 R=\Delta B(y)+q(1-D_1)(y^\gamma-z^\gamma),\qquad
 D-y=qD_1-y\ge q(z^d-y^d).
$$

The inequality uses $D_1\ge z^d$ and $q\ge y^p$. For fixed $y$ define the continuous function

$$
 T_y(z)=\frac{1-z^d}{1-y^p z^d}
         \frac{z^\gamma-y^\gamma}{z^d-y^d},\qquad
 T_y(y)=\frac{1-y^d}{1-y}\frac{\gamma}{d}y^{\gamma-d}=H(y).
$$

The first factor is nonnegative and nonincreasing in $z^d$, including $p=0$ when it equals one. The second is a positive divided difference of the concave function $v^{\gamma/d}$ with one argument fixed, so it too is nonincreasing. Since $(1-D_1)/\Delta=(1-z^d)/(1-y^p z^d)$, it follows that

$$
 R-\Delta K\ \ge\ q\Delta(z^d-y^d)[H(y)-T_y(z)]\ \ge\ 0. \tag{4}
$$

The estimate also holds at $z=y$ by continuity.

Thus (3) gives $D E'\le -(1+\lambda)D H(y)Q<0$ on the entire sector. No smallness of the initial state, exponent or rates was used.

## 3. The only rate restriction

If $x<1$ and $D>x$, then $X\Delta-DQ=-X(D-x)/x$. From (3),

$$
 \frac{D E'}{H(y)}
 \le -\frac R{H(y)}-\lambda DQ+(D-x)
     \left[\frac{\ell(y)L(x)}b-\frac Xx\right]. \tag{5}
$$

Condition (1) is $SxL(x)\le X(b+aX)$ for every $0<x<1$. It bounds the bracket by $\lambda Q$. Thus the right side is at most $-R/H(y)-\lambda xQ<0$. This strict remainder is why equality is allowed.

## 4. The unchanged side $x\ge1$ and convergence

For $Z=x-1\ge0$, concavity gives $y^\gamma-1\le\gamma(y-1)$, so

$$
 DE'=-R+Z[y^\gamma-1+\gamma(D-y)]-(1+\lambda)\gamma DQ
 \le -R+\gamma Z(D-1)-(1+\lambda)\gamma DQ.
$$

This suffices if $D\le1$. If $D>1$, write $w=1-1/D$. The earlier bound $R/D\ge\gamma w^2$ can be proved directly. Put $i=p\log y$, $j=d\log z$ and $g(v)=1-1/(\alpha+\beta e^v)$. Then

$$
 R/D=[g(i+j)-g(j)]\,(y^\gamma-1)+g(j)(z^\gamma-1).
$$

For $y,z\ge1$, the coefficients $A,B$ are nonnegative and bounded by $i,j$ respectively since $0\le g'\le1$ on $[0,\infty)$. Hence $R/D\ge\gamma(A^2/p+B^2/d)\ge\gamma(A+B)^2$ by Cauchy's inequality, omitting the zero term if $p=0$. For one variable below one, the other is at least $D$ and its coefficient is at least $w$. Its contribution suffices since $D^\gamma-1\ge\gamma\log D\ge\gamma w$. Finally $wZ-w^2\le Z^2/(1+Z)$ for $0\le w\le1$. For $Z\le2$ use $Z^2/4$, and for $Z\ge2$ use $Z-1$. This proves strict decrease for $x>1$ and nonincrease for $x=1$.

To see compactness of the trajectory, use the sublevel set determined by its starting point. The $y$ term alone bounds $y$ above and away from zero. The coefficient of $L(x)$ then has a positive lower bound, so $x$ is similarly confined. The integral bounds $z$ above, but need not bound it away from zero. For that last bound use the equation for $z^\gamma$, which gives $z(t)\ge\min(z(0),\inf_{0\le s\le t}y(s))$ on the interval of existence. These bounds give global existence and a compact positive orbit closure.

On the omega-limit set the energy is constant, so a bounded complete trajectory in it must have $x\equiv1$. Then $y=D$ by $x'=0$, whence $y'=1-y$. Boundedness at negative times forces $y\equiv1$, and the equation for $z^\gamma$ forces $z\equiv1$. Thus every orbit converges. Lyapunov stability follows by minimizing the positive definite energy on a small sphere about the equilibrium. This proves (1) in the remaining exponent range.

## 5. Evaluating the comparison

For $2a\ge S$ the supremum is zero. Indeed $L(x)/(1-x)^2=\int_0^1 t/[1-(1-x)t]\,dt$ decreases from infinity to $1/2$, and $(xL(x)/(1-x))'=L(x)/(1-x)^2-1$. For $0\le a<S/2$ the unique maximizer $r$ is specified by

$$
 L(r)/(1-r)^2=1-a/S,\qquad
 b_{\rm suff}=(1-r)[(S-a)r-a].
$$

Here $a=0$ is used only to bound the supremum uniformly in $a>0$. In that comparison $c_\ast=r(1-r)$, where $L(r)=(1-r)^2$ and

$$
 0.3161973762479<r<0.3161973762480,\qquad
 0.2162165955018<c_\ast<0.2162165955020.
$$

These bounds follow from the terms $2$ through $100$ of $L(r)=\sum_{k\ge2}(1-r)^k/k$ and the omitted tail bound $(1-r)^{101}/(101r)$ at each endpoint. The [rational checks](divided.py) reproduce them. An elementary, looser formula follows from $-\log x\le(1-x)/\sqrt{x}$ by $2\sinh(t/2)\ge t$ for $t\ge0$. Maximizing $S\sqrt x-(S-a)x-a$ gives $b\ge(S-2a)^2/[4(S-a)]$ when $2a<S$.

For example, $a=\gamma=1/100$, $p=0$, $\beta=9/10$, $b=1/4$ satisfies (1). It misses the hypotheses of the earlier uniform one-eighth and one-tenth theorems, the comparison $b\ge\beta$, and the weighted test $1-p-\gamma\le 2a+b$. This comparison concerns the specified tests only. Both the unrestricted conjecture and its formal verification remain open.

Run `python3 -I -B divided.py` and compare [the recorded output](divided.txt). Only the two endpoint enclosures are used in the decimal comparison. The finite grid of rational powers checks particular instances of the algebra, including equality cases. The proof of the general sign is analytical. No Lean proof of this result is claimed.
