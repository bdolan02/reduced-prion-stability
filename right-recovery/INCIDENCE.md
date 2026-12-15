# Global attraction for every incidence exponent at the fixed rates

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

**Theorem.** In [Gabriel's limiting equations](https://doi.org/10.3934/mbe.2015.12.789) take the rates of [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453),
$$
 \lambda=\mu=M_p=1,\quad\delta=1/16384,\quad\tau=1/8192,\quad\omega=512 .
$$
Allow the denominator in [THEOREM.md](THEOREM.md) to be $1+512 W^{p/\gamma}Q$. The positive equilibrium $(4202496/257,1,1/514)$ is globally asymptotically stable in the positive octant whenever
$$
                     p\ge0,\qquad \gamma\ge1/20 .
$$
This conclusion holds also throughout a sufficiently small common neighborhood of the normalized rates $(a,b,\beta)=(1/16384,1/8404992,256/513)$, with the corresponding equilibrium.

The [earlier theorem for $p+\gamma\ge1$](https://github.com/bdolan02/reduced-prion-stability/blob/a85401b61b2444f1d3b4f63737e81081a3f6fcc3/NOTE.md) already covers the unbounded parts of the parameter region. Its [Lean statement](https://github.com/bdolan02/reduced-prion-stability/blob/a85401b61b2444f1d3b4f63737e81081a3f6fcc3/FilterGlobal.lean#L119-L124) is an earlier result. The proof below is a written argument for $0\le p\le1$, $1/20\le\gamma\le1$. It uses [the energy calculation](LARGE.md) and [the six polynomials](POLYNOMIAL.md). It does not depend on either fold computation.

## 1. History on a compact invariant set

Retain all the notation of [LARGE §§1–4](LARGE.md), in particular $D=\alpha+\beta z$, $P=w/D$, $s=1/\gamma$, $R=(n/z)^\gamma$, $f=R-1$, $x=z/D$, $r=1-\beta x$. Write
$$
 D_p=\alpha+\beta zR^{ps},\qquad P_p=w/D_p .
$$
The [normalized equations](ROBUSTNESS.md) become
$$
 \dot w=a+b-aw-bnP_p,\qquad (\log n)^{\cdot}=P_p-1,\qquad
 (\log z)^{\cdot}=f,\qquad (\log R)^{\cdot}=\gamma(P_p-R).
$$
Forward compactness and local exponential stability follow from [ROBUSTNESS §1](ROBUSTNESS.md). Its lower bound on $n$ includes $p=1$ since $n^p z^{1-p}\le1/2$ for $n\le1/4$, $z\le1/2$ throughout $0\le p\le1$.

On a nonempty compact two-sided invariant set $\mathcal K$ we still have $w\le\Xi=514/513$ and $R\le2$ by maxima. At a maximum of $n$, $D_p=w\le\Xi$, so $zR^{ps}\le257/256$. Hence $n=(zR^{ps})R^{s(1-p)}\le (257/256)2^s$ there and everywhere.

We still have $z\le400$. At a maximum of $z$ we have $R=1$. For a maximum above 6, $\dot R<0$ since $P_p=P<1/3$ at that point. Trace backwards while $z>6$ and $R>1$. There $P_p\le P<1/3$ and $n$ decreases at logarithmic speed at least $2/3$ in forward time. The interval must start at $z=6$, since $n$ is bounded and a crossing at $R=1$, $z>6$ has strictly negative derivative. Thus the entire cubic comparison of [LARGE §3](LARGE.md) up to the maximum applies.

For $16\le s\le20$ we need the joint bound (1) of LARGE only at $R(0)>1$. Trace back from time 0 along $R>1$ to the latest $R(-\sigma)=1$ or to the infinite past. On this interval $P_p\le P$, so with $v=\beta z(0)/\alpha$ and $\Phi(u)=[(1+v)/(1+ve^{-u})]^{2\gamma}$,
$$
       (n(-u)/n(0))^\gamma\ge e^{-\gamma u}\Phi(u).
$$
For infinite history the proof in LARGE applies. For finite history the filter gives
$$
 \frac1{R(0)}\ge\int_0^\sigma\gamma e^{-2\gamma u}\Phi(u)\,du
                         + e^{-2\gamma\sigma}\Phi(\sigma)
$$
because $n(-\sigma)=z(-\sigma)$. The entrance derivative is nonnegative, so $P_p(-\sigma)\ge1$ and $z(-\sigma)\le257/256$. Therefore $ve^{-\sigma}\le\beta z(-\sigma)/\alpha\le1$. For $u\ge\sigma$ this implies $\Phi(u)\le 2^{2\gamma}\Phi(\sigma)$. The last term in the display covers the omitted integral from $\sigma$ to infinity since $2^{2\gamma}/2\le1$. Jensen's inequality now gives the same bound as in LARGE. When $R\le1$ the upper bound $U$ of LARGE §6 holds automatically since $U>1$. This proves every history estimate needed for that section.

## 2. The change in the derivative

Use exactly the function $\mathcal V$ of LARGE §4, with $D$ unchanged. Let $E_p$ be its negative derivative along the vector field with exponent $p$, so $E_0$ is evaluated at the **same state**. Put
$$
 \begin{gathered}
 \rho=9/10,\quad \theta=1-\rho,\quad J_0=wH-\rho m_+,\qquad
 \varepsilon=1-D/D_p,\\
 B_0=d-m+x(wH+\rho m_*)=x(\theta+J_0)+w(\rho x-1).
 \end{gathered}
$$
Here $d=x-1$, $m=w-1$, $m_*=\min(m,0)$, $m_+=\max(m,0)$ and $H=p_0(w)+k$ as in LARGE. Since $\partial_{\log n}\mathcal V=n-D+\lambda_0Af-\rho(n-zR)$ and $b\partial_w\mathcal V=m/w-H-\rho m_*/w$, direct subtraction gives
$$
 \begin{aligned}
 E_p&=E_0+\varepsilon B,\\
 B&=P(\partial_{\log n}\mathcal V-bn\partial_w\mathcal V)\\
  &=x(\theta+J_0)R^s+w(\rho xR-1)+\lambda_0 A P f\\
  &=B_0+x(\theta+J_0)T_s+
        [x(s(\theta+J_0)+\rho w)+\lambda_0 A P]f .
 \end{aligned}
$$

We record precisely the slack in [LARGE §§5–6](LARGE.md). Retain $\beta/r$ in (6) and save the remainders after allocating $500m_+^2$ and $4m_*^2$ to the two square completions. The resulting lower bound using [the polynomial comparison](POLYNOMIAL.md) is
$$
 \begin{aligned}
 E_0&\ge S+.0401\lambda_0 A f^2,\\
 S&=(\beta/r-.46)d^2+(L/w-1/6-500)m_+^2
                   +(\theta L/w-1/6-4)m_*^2\\
  &\ge .039d^2+12m_+^2+47m_*^2 .
 \end{aligned}                                                     \tag{1}
$$
This is a pointwise estimate. The preceding section supplies its assumptions on $\mathcal K$ for the actual exponent $p$. Alternatively, the [two direct panel estimates](large.txt) both allow $.038$ in place of $.0401$ in (1). That would suffice for strict positivity below since $.038>1/32$.

The quantity $\theta+J_0$ is at least $wk\ge-.3w$ since $p_0\ge0$ and $\rho m_+\le\theta$. Thus
$$
                  .3s xw\le .02\lambda_0 A P                       \tag{2}
$$
by $z/A\le400$ and $.3\cdot20\cdot400<.02\lambda_0$. We have $\varepsilon f\ge0$, with $\varepsilon=0$ if $f=0$.

## 3. Positive lag

If $f>0$ then $0\le\varepsilon\le1$. Add the term $\varepsilon x(\theta+J_0)T_s$ to $E_0$ **before** bounding the coefficient of $T_s$ in LARGE (7). The new coefficient is
$$
               x[(1-\varepsilon)(\theta(D-1)-J_0)+\varepsilon\theta D].
$$
It is a convex combination of the old coefficient and a positive one. The same bound (1) holds for this sum. By (2) the bracket multiplying $f$ in $B$ is positive. It remains to pay at most $\varepsilon(-B_0)_+$.

For $x\le1$ we have $x|k|\le-x\log(x)/30\le(1-x)/30$ by $I'=A/x$ and $A\le1$. The term $m_*(\rho x-1)$ in $B_0$ is then nonnegative. For $x\ge1$ we have $k\ge0$ and the same term is bounded below by $-\rho d$ since $|m_*|\le1$. Thus
$$
                       (-B_0)_+\le(1+\Xi/30)|d|+m_+ .
$$
We claim $\varepsilon^2\le400 A f^2$. The following short estimate arose during separate AI review. Put $q=\beta x\in(0,1)$. Since $D_p/D=1+q(R^{ps}-1)$ and $ps\le20$,
$$
 \varepsilon\le (1-R^{-20})\frac{qR^{20}}{1-q+qR^{20}}
      \le (1-R^{-20})\min(1,qR^{20})
      \le (1-R^{-20})(qR^{20})^{1/14}.
$$
After division by $f=R-1$ the last bound is
$$
 q^{1/14}\sum_{j=1}^{20}R^{10/7-j}\le q^{1/14}\sum_{j=1}^{20}R^{2-j}
                             \le20 q^{1/14}.
$$
Indeed terms $1,3,4$ in the second sum have sum at most $R+2/R\le3$ on $[1,2]$, and every other term is at most one. Now $A\ge q^{1/7}$.

Completing a square now gives
$$
 \begin{aligned}
 \varepsilon(-B_0)_+
 &\le \lambda_0 A f^2/32+
   \frac{3200}{\lambda_0}\left[\frac65(1+\Xi/30)^2d^2+6m_+^2\right]\\
 &\le\lambda_0 A f^2/32+.030d^2+.14m_+^2 .
 \end{aligned}
$$
All coefficients fit strictly inside (1), so $E_p>0$.

## 4. Negative lag

Suppose $f<0$ and put $t=-f$. Now $\varepsilon\le0$. The first expression for $B$ and $0\le1-R^s\le st$ give, by (2),
$$
                    B\le B_0-.98\lambda_0 A P t .                   \tag{3}
$$
Also $|\varepsilon|\le\beta z/\alpha\le400$, and $|\varepsilon|R^s\le1$ since $D_p/D\ge R^{ps}\ge R^s$.

For $w<1/4$ use the expression with $R^s$ directly. We have $x<2.01$, $|d|\le1.01$, $H\le.3+1.01/30<.34$ and $\rho x<2$. Consequently
$$
             |\varepsilon|B\le x(\theta+wH)_+
                  +400w(\rho xR-1)_+<101 .
$$
But $(\theta L/w-1/6-4)m_*^2>113$ in (1).

Take $w\ge1/4$ for the rest of the proof. By $k\le d_+/30$ and $x<1/\beta$,
$$
 B_0\le1.07|d|+|m_*|+xwp_0,\qquad xwp_0<.61 .                     \tag{4}
$$
Here $-m+\rho xm_*\le |m_*|$. If $t\ge.02$ and $x\ge1/2$, then $A=1$, $D\le\alpha+400\beta<201$, so the term subtracted in (3) exceeds $3.4$ whereas $B_0<2.45$. For $x<1/2$ use $B_0=x(\theta+wH+\rho\min(w,1))-w\le1.35x$ and $A\ge2x$, $D<1$. Again $B\le0$ for $t\ge.02$.

Finally for $0<t<.02$,
$$
 |\varepsilon|=\frac{\beta x(1-R^{ps})}{D_p/D}
       \le\beta x[(1-t)^{-20}-1]\le25\beta xt
$$
by convexity and $.98^{-20}<1.5$. If $B>0$, multiply (3) by the last bound and maximize the quadratic in $t$. With $B\le0$ the resulting upper bound holds as well,
$$
            |\varepsilon| B\le
           \frac{25\beta z}{4\cdot.98\lambda_0 A w}(B_0)_+^2 .
$$

* For $x\le1.5$ use $z/A\le3$ by $z=\alpha x/r$ and $A\ge\min(2x,1)$. The coefficient is below $.0003$. Since $wp_0\le128|m_*|$, (4) bounds the cost by $.0003\cdot2(1.07^2d^2+193^2m_*^2)\le.001d^2+23m_*^2$.
* For $x\ge1.5$ use $z/A\le400$. The coefficient is below $.037$ and (4) gives $B_0\le2.3d+|m_*|$ since $d\ge.5$. The cost is at most $.4d^2+.074m_*^2$, while $\beta/r-.46>1.5$.

In both cases (1) gives strict positivity, including when $m=d=0$ because $t>0$.

## 5. Conclusion and checks

At $f=0$ use (1) directly. The estimates using the polynomial bound give, on $\mathcal K$,
$$
        E_p\ge .009d^2+11m^2+\frac{177}{20000}\lambda_0 A f^2 .
$$
Indeed in the case $w<1/4$, $f<0$, the contribution from $m_*^2$ after subtracting the loss still exceeds $113-101=12\ge12m^2$. In the other cases use the componentwise bounds. Thus $E_p>0$ except at $f=d=m=0$, which forces $w=n=z=1$. A minimum of $\mathcal V$ on $\mathcal K$ has zero derivative. Applying this observation to each omega-limit set proves global attraction by local stability.

The compactness and local stability estimates in [ROBUSTNESS §1](ROBUSTNESS.md) are uniform in sufficiently small rate neighborhoods on the closed rectangle used here. If no common neighborhood gave the conclusion, compact invariant sets disjoint from equilibrium for a sequence of rates tending to the given ones would give, after taking a subsequence in the rectangle, an entire limiting trajectory in a compact set away from equilibrium. Its closure contradicts the conclusion just proved. For the remaining unbounded region use the earlier theorem for $p+\gamma\ge1$, which holds for all admissible rates. This compactness argument gives no explicit neighborhood size. A [separate calculation](REGION.md) gives explicit bounds on rates and saturation that include the reference parameters in their interior.

The [rational checks](incidence.py) reproduce the [numerical comparisons](incidence.txt) in this proof. They supplement the checks in LARGE and POLYNOMIAL. From the repository root run

~~~sh
python3 -I -B right-recovery/incidence.py --check
~~~
