# A second region of global attraction on the same line

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

**Theorem.** For [the fixed rates with $p=0$](THEOREM.md), the positive equilibrium is globally asymptotically stable for every
$$
                            \gamma\ge1/20.
$$
Thus any component of failure after [the first interval](WINDOW.md) must lie in $(171/80000,1/20)$. The proof uses a history estimate and a scalar inequality with a [six-polynomial proof](POLYNOMIAL.md). It requires no periodic-orbit certificate. It applies on the line of [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) in [Gabriel's limiting equations](https://doi.org/10.3934/mbe.2015.12.789).

We use the energy of [criterion C](../LIMITS.md) at $p=0$, also used for [weak saturation](../uniform-rates/UNIFORM_RATES.md). The additional estimates are a bound on the history of the filter, a second energy with a variable weight, and two corrections coupling the slow coordinate and the lag. We include the calculation for $\gamma\ge1$ to make this argument self-contained. This last range is already known in greater generality in the [earlier work](https://github.com/bdolan02/reduced-prion-stability/blob/a85401b61b2444f1d3b4f63737e81081a3f6fcc3/FilterGlobal.lean).

## 1. A sharper bound on the lag

Use $w,n,z$ from [TRAP §1](TRAP.md) in original time. Throughout this note set
$$
 \alpha=257/513,\quad \beta=256/513,\quad b=1/8404992,\quad a=513b,
 \quad L=514,\quad \Xi=1+1/513=2\alpha .
$$
Use the following variables only in this note
$$
 \begin{gathered}
 D=\alpha+\beta z,\quad P=w/D,\quad s=1/\gamma,\qquad
 R=(n/z)^\gamma,\quad f=R-1,\quad m=w-1,\\
 x=z/D,\qquad r=\alpha/D=1-\beta x,\qquad d=x-1=r(z-1).
 \end{gathered}
$$
Thus $0<x<1/\beta$, $n=zR^s$, and
$$
 \dot w=-b[Lm+w(n/D-1)],\qquad
 (\log n)^{\cdot}=P-1,\qquad
 (\log z)^{\cdot}=f,\qquad
 (\log R)^{\cdot}=\gamma(P-R).
$$
All positive forward orbits have compact closure inside the octant by [THEOREM §1](THEOREM.md), whose confinement proof works for every fixed $\gamma>0$. Local exponential stability follows from [ROBUSTNESS §1](ROBUSTNESS.md).

On any nonempty compact two-sided invariant set $\mathcal K$ take maxima of $w$ and $R$ separately. The first equation gives $w\le\Xi$ and the last gives $R\le\Xi/\alpha=2$. There is a joint bound
$$
             R\le 2\left(1-\frac{\beta x}{1+2\gamma}\right)^{2\gamma}.       \tag{1}
$$
Indeed at time 0 write $v=\beta z(0)/\alpha$. For $u\ge0$, $z(-u)\ge z(0)e^{-u}$ because $f\le1$. Hence $P(-u)\le 2/(1+ve^{-u})$. Integrating the bound on $(\log n)^{\cdot}$ gives
$$
 \frac{n(-u)}{n(0)}\ge e^{-u}
              \left(\frac{1+v}{1+ve^{-u}}\right)^2 .
$$
On an entire bounded orbit $(z^\gamma)^{\cdot}=\gamma(n^\gamma-z^\gamma)$ yields
$$
 \frac1{R(0)}=\int_0^\infty \gamma e^{-\gamma u}
                    \left(\frac{n(-u)}{n(0)}\right)^\gamma\,du .
$$
Insert the lower bound and use Jensen's inequality for the convex function $y\mapsto(1+vy)^{-2\gamma}$ under the probability density $2\gamma e^{-2\gamma u}$. The mean of $e^{-u}$ is $2\gamma/(1+2\gamma)$, giving (1) since $v/(1+v)=\beta x$.

## 2. The starting energy

Let $l(t)=t-1-\log t$, $G(z)=z(z-1)/D=x d/r$, $T_s=R^s-1-sf$. Put
$$
 \mathcal F=l(w)/b+\alpha l(n)+\beta(n-z-z\log(n/z))
          +\beta s\int_1^z\frac{q-1}{\alpha+\beta q}\,dq .
$$
The derivatives in $\log n,\log z$ are $n-D$ and $\beta s(G(z)-z\log R)$. Substitution and $n/D-1=d+x(sf+T_s)$ give
$$
 -\dot{\mathcal F}= Lm^2/w+\beta E,\qquad
 E=d^2/r+G(z)T_s+s z f\log R.                                      \tag{2}
$$

For $0<s\le1$, $t=-T_s$ satisfies $0\le t\le1$ and $t\le s f\log R$. Indeed $R^s\ge1+s\log R$ and $f-\log R\le f\log R$. For $f\le0$ use $1+sf-R^s\le1$, and for $f\ge0$ use $t\le sf\le1$. When $z\le1$ the claim $E\ge0$ in (2) is immediate. When $z>1$, put $y=(z-1)/z\in(0,1)$. Then
$$
 DE/z^2=\alpha y^2-yt+(1-\alpha y)s f\log R
             \ \ge\ \alpha y^2+(1-(1+\alpha)y)t>0,
$$
using $(1-y)(1-\alpha y)>0$ when the coefficient of $t$ is negative. Thus $-\dot{\mathcal F}>0$ except at equilibrium. The conclusion follows as in §7.

## 3. A uniform bound for $1\le s\le20$

At a maximum of $n$ on $\mathcal K$ we have $D=w\le\Xi$, hence $z\le257/256$. Thus $n\le N=(257/256)2^s$ everywhere. At a maximum of $z$ we have $z=n$. For $s\le8$ this already gives $z<400$. We prove
$$
                             z\le400                              \tag{3}
$$
for the whole interval.

Let $8\le s\le20$. While $z\ge6$, $P\le\Xi/(\alpha+6\beta)<1/3$, so $n$ decreases at logarithmic speed at least $2/3$. A point with $z>6$ must have a preceding entry from 6 since $n$ is bounded and positive on $\mathcal K$. Starting time at this entry gives $n(t)\le N e^{-2t/3}$. Integrate the filter for $z^\gamma$ with $y=e^{-\gamma t/3}$ to obtain
$$
 z(t)^\gamma\le 6^\gamma y^3+3N^\gamma y^2(1-y)
          \le p_1 y^3+q_1 y^2(1-y),\qquad 0\le y\le1.
$$
Here $q_1=6.01$, $p_1=1.26$ for $8\le s\le16$ and $p_1=1.12$ for $16\le s\le20$. The maximum is $4q_1^3/[27(q_1-p_1)^2]$. Raising this to 16 or 20, respectively, gives a number less than 400.

## 4. A second energy and the two corrections

We continue with $1\le s\le20$. The objective is to keep the term $G(z)T_s$ of (2) from dominating when $z<1$ and $R>1$. First put
$$
 \mathcal B=n-z-szf+(s-1)\int_1^z\frac{D(q)-1}{D(q)}\,dq,
 \qquad D(q)=\alpha+\beta q.
$$
The derivative of the first three terms is $(n-zR)(P-1)-(s-1)zf^2$. Since $n-zR=z[T_s+(s-1)f]$, this gives
$$
           \dot{\mathcal B}=x(w-D)T_s+(s-1)xmf-(s-1)zf^2.          \tag{4}
$$
Subtracting $\rho\mathcal B$, $\rho=9/10$, from $\mathcal F$ leaves only a tenth of the troublesome coefficient in the negative derivative, at the cost of a term proportional to $mT_s$ and a loss in $zf^2$.

Use $y=2x$ in the following functions of $x$
$$
 A(x)=
 \begin{cases}
 y^{1/7}(8-y)/7 & y\le1,\\
 1& y\ge1,
 \end{cases}
 \qquad
 I(x)=
 \begin{cases}
 y^{1/7}(8-y/8)& y\le1,\\
 63/8+\log y& y\ge1 .
 \end{cases}
$$
The values and first derivatives agree at the join. We have $xI'=A$ and
$$
 c(x)=xA'/A=
 \begin{cases}
 8(1-y)/(7(8-y)) & y\le1,\\
 0 & y\ge1.
 \end{cases}
$$
Thus $0\le c\le1/7$. With $x(q)=q/D(q)$ define
$$
 \begin{aligned}
 K(z)&=\int_1^z A(x(q))\,\frac{dq}{qD(q)}
       =\frac{I(x)-I(1)}{\alpha},\\
 \mathcal J&=\int_1^z A(x(q))(1-1/D(q))\,\frac{dq}{q}
                  +sA(x)(f-\log R)-mK(z).
 \end{aligned}
$$
Indeed $d\log x/d\log z=r$. Therefore $dA/d\log z=crA$. Since $s(f-\log R)^{\cdot}=f(P-R)$, the mixed terms cancel to give
$$
 -\dot{\mathcal J}=A[f^2-crs f(f-\log R)]+\dot w K(z).              \tag{5}
$$
For $-1<f<0$ the term $-crs f(f-\log R)$ is nonnegative. For $0<f\le1$ the ratio $(f-\log R)/f$ increases to $1-\log 2<.307$. The latter logarithm bound follows from four positive terms of the inverse hyperbolic tangent series at $1/3$.

Now set
$$
 \begin{gathered}
 \lambda_0=\frac{\alpha}{30b},\quad
 \tau_0=I(1)/30=(63/8+\log 2)/30<3/10,\quad
 k=\lambda_0 bK=(I(x)-I(1))/30,\\
 m_+=\max(m,0),\qquad m_*=\min(m,0),\\
 p_0(w)=\min(\tau_0,128(1-w)_+),\qquad H=p_0(w)+k .
 \end{gathered}
$$
The final correction uses the slow coordinate. It makes the term proportional to $mT_s$ favorable when $m\ge0$ and cancels it when $m<0$. Use the continuously differentiable function
$$
 \mathcal V=\mathcal F-\rho\mathcal B+\lambda_0\mathcal J
               -\frac1b\int_1^w\left(p_0(q)+\rho\frac{\min(q-1,0)}q\right)dq .
$$
The two contributions involving $\dot w$ from (5) and the integral in $-\dot{\mathcal V}$ add to
$$
 -(H+\rho m_*/w)[Lm+w(d+xs f+xT_s)] .
$$
As $D-1=\beta d/r$, (2), (4) and (5) give
$$
 \begin{aligned}
 -\dot{\mathcal V}\ge{}&
 L(m^2-\rho m_*^2)/w+\beta d^2/r-H(Lm+wd)-\rho m_* d\\
 &-xf[swH+\rho m_*-\rho(s-1)m_+]\\
 &+x[(1-\rho)\beta d/r-wH+\rho m_+]T_s\\
 &+\lambda_0 A(1-.307\cdot20cr)f^2
                   +\beta s z f\log R-\rho(s-1)z f^2 .             \tag{6}
 \end{aligned}
$$

## 5. Slow-coordinate bounds

For $x\le1/2$, $A\ge 2x$ and $z=\alpha x/r$ give $z/A\le\alpha/(2-\beta)<1$. For larger $x$, $A=1$. Consequently $x^2/A\le1/\beta^2$ and $z/A\le400$ by (3). Since $f\log R\ge.693 f^2$ for $0<R\le2$,
$$
 \beta s z f\log R-\rho(s-1)z f^2
        \ge -(19\rho-20\cdot.693\beta)400Af^2
        \ge -.03\lambda_0 A f^2 .
$$
The absolute value of the bracket multiplying $-xf$ in (6) is at most $20(\Xi |H|+|m|)$. Completing a square bounds that line from below by
$$
             -.04\lambda_0 A f^2-(H^2+m^2)/6
$$
since $2\Xi^2\cdot20^2/(4\cdot.04\lambda_0\beta^2)<1/6$.

We have
$$
 \frac{L(m^2-\rho m_*^2)}w-\frac{m^2}6-\rho m_* d
        \ge 500 m_+^2-.051 d^2
$$
by using $L/\Xi-1/6>500$ for $m\ge0$, and $(1-\rho)L/\Xi-1/6>4$ with $\rho^2/16<.051$ for $m<0$. Also $I$ is concave since $I'=A/x$ decreases. For $d\le0$, $I(x)\ge xI(1)$ gives $|k|\le.3|d|$. For $d\ge0$, $0\le k\le d/30$.

Here are upper bounds on the possible loss in
$$
                 500m_+^2-H(Lm+wd)-H^2/6
$$
as a multiple of $d^2$.

* If $m\ge0,d\le0$ then $H=k\le0$ and the loss is at most $.3\Xi+.09/6$.
* If $m<0,d\le0$ and $H\ge0$, then $H\le p_0\le128|m|$. Thus $LH|m|$ absorbs $H^2/6$ and there is no loss. If $H<0$ the cap is inactive, hence $|H||m|=(|k|-128|m|)|m|\le k^2/(4\cdot128)$. The loss is at most $.09L/(4\cdot128)+.3+.09/6$.
* If $m<0,d\ge0$, then $LH|m|\ge Lp_0^2/128$, $H^2\le2(p_0^2+k^2)$ and $Hwd\le(p_0+k)d$. Completing the square in $p_0$ gives a loss at most $1/[4(L/128-1/3)]+1/30+1/2700$.
* If $m\ge0,d\ge0$, then $H=k$. Completing the square in $m$ bounds the loss by $L^2/(2000\cdot900)+\Xi/30+1/5400$.

Each bound plus $.051$ is below $.46<\beta$. In particular (6) implies
$$
 \begin{aligned}
 -\dot{\mathcal V}\ge{}&
   (\beta-.46)d^2+\lambda_0 A(.93-.307\cdot20cr)f^2\\
 &+x[(1-\rho)\beta d/r-wH+\rho m_+]T_s .                            \tag{7}
 \end{aligned}
$$

## 6. Lag and scalar comparison

We have $T_s\ge0$. Put
$$
 j=1-\tfrac89\beta x,\qquad U=2j^{1/10},\qquad
 C(x)=\max\left(2^{16},\frac{2^{20}j^2}{(U-1)^2}\right).
$$
Then $T_s\le C(x)f^2$. First, $T_s$ increases in $s\ge1$ at fixed $R$ since its derivative at 1 is $R\log R-R+1\ge0$ and it is convex in $s$. For $s\le16$ use the binomial expansion at 16 and $|f|\le1$. For $16\le s\le20$ we have $1/20\le\gamma\le1/16$. Formula (1) implies $R\le U$ where $U>1$ because $j\ge1/9$. At $s=20$ the continuous ratio
$$
 T_{20}/f^2=380\int_0^1(1-t)(1+tf)^{18}\,dt
$$
is increasing in $f$, so it is bounded by $U^{20}/(U-1)^2$.

Since $H\le \tau_0+k=I(x)/30$, the negative part of the coefficient of $T_s$ in (7) is at most $x[(1-\rho)\beta(1-x)_+/r+\Xi I(x)/30]$. The last comparison is
$$
 .93-.307\cdot20cr-
 \frac{C(x)}{\lambda_0}
 \left[\frac{\Xi x I(x)}{30 A}+(1-\rho)\beta\frac{x}{A}\frac{(1-x)_+}{r}\right]
 >\frac1{40}.                                                     \tag{8}
$$

The [rational check](large.py) covers $[0,1/2]$, $[1/2,1]$ and $[1,1/\beta]$. Take the continuous limits of $I/A$ and $x/A$ at zero, and set the last summand to zero throughout the third interval. On each closed panel $[u,v]$, use the left endpoint for $c,r$, which are nonnegative and decreasing, and for $(1-x)/r$ on the first two intervals. Use $j(u)$ in the numerator of the second entry of $C$ and a lower bound on $2j(v)^{1/10}-1>0$ in its denominator. Use $v$ for $x$, $I/A$ and $x/A$. On the first interval the latter ratios are increasing functions
$$
               7(8-y/8)/(8-y),\qquad 7y^{6/7}/[2(8-y)]
$$
of $y=2x$. On the other intervals $A=1$. Bound $\log y$ for $y\ge1$ by $2h(1+h^2/(3(1-h^2)))$ with $h=(y-1)/(y+1)$, using the power series for the inverse hyperbolic tangent. Root bounds use integer bisection and exact power comparisons. The [two runs](large.txt) use 256 and 401 panels per interval at different precisions. The [polynomial calculation](POLYNOMIAL.md) independently gives a lower bound of $.0401$. Reproduce from the repository root with

~~~sh
python3 -I -B right-recovery/large.py --check
~~~

## 7. Conclusion

Combining (7)–(8) gives $-\dot{\mathcal V}\ge(\beta-.46)d^2+\lambda_0 A f^2/40$. If $d=f=0$, then $k=0$, the logarithm estimate in (6) is an equality, and the exact expression gives $L(m^2-\rho m_*^2)/w-Lp_0m$, strictly positive unless $m=0$. The three equalities force $w=n=z=1$.

A point minimizing the relevant function on $\mathcal K$ lies on a complete trajectory there, so the derivative at the point is zero. Hence every such set contains equilibrium. The functions need no positivity or properness assumption for this step. Apply it to each omega-limit set and use local stability to obtain the theorem. The estimates use only the history bound (1), the analytical inequalities and the one-dimensional rational comparison.

The interval $[1/20,1]$ also retains global attraction under sufficiently small admissible changes of the normalized rates, saturation and incidence exponent. Indeed the compactness and common attracting neighborhood argument of [ROBUSTNESS §1](ROBUSTNESS.md) applies to this entire compact interval. Failures for perturbations tending to zero would give a central compact invariant set avoiding equilibrium at a limiting exponent in this interval. No explicit perturbation radius follows.
