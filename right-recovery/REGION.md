# An explicit region of rates with global attraction

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

**Theorem.** Consider [Gabriel's limiting system](https://doi.org/10.3934/mbe.2015.12.789) with positive rates, nonnegative saturation and $R_0>1$. Use the [normalized parameters](ROBUSTNESS.md) $a=\delta/\mu$, $b=Q_*/V_*$, $\beta=\omega M_pQ_* /(1+\omega M_p Q_*)$. The positive equilibrium is globally asymptotically stable relative to the positive octant if
$$
 \boxed{\quad a/b\ge512,\qquad b\le 2^{-23},\qquad
          a+b\le514\cdot 2^{-23},\qquad
 0\le\beta\le1/2,\qquad p\ge0,\qquad\gamma\ge1/20 .\quad}          \tag{1}
$$
The normalized rates and saturation from [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) are **strictly inside** these rate and saturation bounds. The example's $\gamma=1/640$ is below this range. These inequalities permit both rates to tend to zero and the ratio $a/b$ to diverge.

This gives an explicit region in the [all-incidence result](INCIDENCE.md). The proof uses its derivative formula, the weighted energy in [LARGE](LARGE.md) and the [earlier weak-saturation argument](../uniform-rates/UNIFORM_RATES.md). We change the coefficients to keep the comparisons uniform as the rates or saturation decrease. For the single reference line the earlier [six-polynomial check](POLYNOMIAL.md) avoids the rectangle check in §4.

## 1. Setting and weak saturation

By the [earlier result](https://github.com/bdolan02/reduced-prion-stability/blob/a85401b61b2444f1d3b4f63737e81081a3f6fcc3/NOTE.md) for $p+\gamma\ge1$ or $\beta=0$ it suffices to consider $0<\beta\le1/2$, $1/20\le\gamma<1-p$. Take a nonempty compact two-sided invariant set $\mathcal K$ in the positive octant. We work in normalized time. Use the variables of [INCIDENCE §1](INCIDENCE.md),
$$
 \begin{gathered}
 \alpha=1-\beta,\quad R=(n/z)^\gamma,\quad f=R-1,\quad s=1/\gamma,\quad
 D=\alpha+\beta z,\quad D_p=\alpha+\beta z R^{ps},\\
 P=w/D,\quad P_p=w/D_p,\quad x=z/D,\quad r=\alpha/D=1-\beta x,\quad
 d=x-1,\quad m=w-1,\quad L=1+a/b .
 \end{gathered}
$$
Then $\dot w=a+b-aw-bnP_p$, $(\log n)^{\cdot}=P_p-1$, $(\log z)^{\cdot}=f$, $(\log R)^{\cdot}=\gamma(P_p-R)$. Separate maxima imply
$$
 w\le1+b/a\le\Xi:=513/512,\qquad R\le \Xi/\alpha\le M:=513/256 .
$$

First suppose $\beta\le.01$. In the notation here let $r_p=n^p z^{1-p}$, $g=P_p-1$, $Q=m^2/w$ and $\sigma=(1-p)/\gamma\in[1,20]$. Use the energy $F$ of [UNIFORM_RATES §2](../uniform-rates/UNIFORM_RATES.md) with the variables there $(x,y,z,w,s)$ equal to $(w,n,z,R,\sigma)$ here. In its estimate use $R\le\Xi/.99<1.013$ in place of $2X_0$. Explicitly, the Taylor remainder $R^\sigma-1-\sigma f$ is bounded by $200(1.013)^{18}f^2$ for $R\ge1$ and by $200 f^2$ below 1. Below 1 integrate $\sigma(1-u^{\sigma-1})\le 20\cdot19(1-u)$. The difference of the two terms involving $G$ in that proof can cost at most $2\cdot 20^2 f^2$ since $G'\ge-1/\alpha$ and $|r_p-z|\le20|f|$ whenever both are below 1. With $G\ge-1/(4\alpha)$ this gives
$$
 -\dot F\ge LQ+\beta[\alpha(r_p-1)^2/D_p-1000 f^2]
$$
as $400(2+1.013^{18}/4)<1000$. Add $2001\beta(R-1-\log R)/\gamma$ to $F$. Its derivative is $2001\beta f(g-f)$ and
$$
 g^2\le 2\Xi Q/\alpha^2+2\beta^2(r_p-1)^2/(\alpha D_p).
$$
The resulting negative derivative is bounded below by
$$
 (L-4\cdot2001\beta\Xi)Q
 +\beta(\alpha-2\cdot2001\beta^2)(r_p-1)^2/D_p+\beta f^2/2.
$$
All coefficients are positive by (1). A minimum on $\mathcal K$ thus forces $w=n=z=1$.

## 2. Bounds for $.01\le\beta\le.5$

We prove on $\mathcal K$ that
$$
             x\le6,\qquad z\le390,\qquad
             z\le120\ \text{if }\beta\le1/3.                       \tag{2}
$$
On a closed band $l\le\beta\le h$ a maximum of $n$ satisfies $D_p=w\le\Xi$. Hence, as in INCIDENCE,
$$
       n\le N(l,h,s):=(1+1/(512l))[\Xi/(1-h)]^s .
$$
This bound also applies to $z$ since $n=z$ at a maximum of $z$. For $i=1,\ldots,16$ take $l=i/100$, $h=(i+1)/100$, $N=N(l,h,20)$. Then $x\le N/(1+l(N-1))<6$ by monotonicity in $z$ and $N\ge1$. Above these bands use $x<1/\beta$. Direct substitution proves the bounds for $z$ if $\beta\le1/5$ or $s\le8$.

Use the following table otherwise. If the maximum of $z$ exceeds $z_0$, trace back from it to the preceding $z=z_0$. The segment has $R\ge1$ and $P_p\le P\le\Xi/(1+l(z_0-1))<1/3$ as in INCIDENCE. Hence in the elapsed time $t$ since entrance, $n\le N(l,h,s)e^{-2t/3}$. Integrating the filter for $z^\gamma$ gives, with $y=e^{-\gamma t/3}$,
$$
 z^\gamma\le u y^3+v y^2(1-y)\le 4v^3/[27(v-u)^2] .
$$
Here $v\ge 3N(l,h,s)^{1/s}$ by checking at $s=8$. Use the corresponding column for $u\ge z_0^{1/s}$. All rows have $v>3u$. Raise the last bound to the right endpoint of the $s$ interval to get (2).

| $l$ | $h$ | $z_0$ | $v$ | $u$, $[8,12]$ | $u$, $[12,16]$ | $u$, $[16,20]$ |
|---:|---:|---:|---:|---:|---:|---:|
| $1/5$ | $1/3$ | 15 | 4.53 | 1.41 | 1.26 | 1.19 |
| $1/3$ | $15/32$ | 12 | 5.68 | 1.37 | 1.24 | 1.17 |
| $15/32$ | $1/2$ | 6 | 6.02 | 1.26 | 1.17 | 1.12 |

For $16\le s\le20$ we also use a joint bound for $R$ and $x$. Set $J=2$ if $\Xi/\alpha\le2$ and $J=M$ otherwise, and $k=J-1$. With $v=\beta z(0)/\alpha$, along the preceding $R>1$ interval of a point with $R(0)>1$ we have
$$
 z(-u)\ge z(0)e^{-ku},\quad P_p(-u)\le J/(1+v e^{-ku}),\quad
 [n(-u)/n(0)]^\gamma\ge e^{-k\gamma u}
       \left(\frac{1+v}{1+ve^{-ku}}\right)^{J\gamma/k}.
$$
At a finite entrance time $-\sigma$, $R=1$, $P_p\ge1$, so $1+ve^{-k\sigma}\le J$. In the integral for $1/R(0)$ the entrance term covers the omitted comparison tail as in INCIDENCE §1, now using $J^{J\gamma/k}/J\le1$. Applying Jensen to the full comparison integral with probability density $J\gamma e^{-J\gamma u}$ gives
$$
 R(0)\le J\left(1-\frac{k\beta x}{k+J\gamma}\right)^{J\gamma/k}.
$$
Indeed the mean of $e^{-ku}$ is $J\gamma/(k+J\gamma)$. Since $J/k\le2$, $k/(k+J\gamma)\ge8/9$. Put $j=1-8\beta x/9\ge1/9$. Thus
$$
 R\le U=F_* j^{1/10},\qquad
 F_*=\begin{cases}2&J=2,\\2.005&J=M.\end{cases}                  \tag{3}
$$
For $J=M$ use $M/(20(M-1))=1/10-1/5140$ and $M\cdot9^{1/5140}<2.005$. The bound is automatic when $R\le1$ since $U>1$.

## 3. The modified energy

Keep the weight $A(x)$, primitive $I(x)$ and logarithmic derivative $c(x)=xA'(x)/A(x)$ of [LARGE §4](LARGE.md). We have $A\ge\min(2x,1)$, $z/A\le390$, $x^2/A\le\max(1,x^2)$, and $I'=A/x$. Use new constants and functions
$$
 \begin{gathered}
 \kappa=2\beta,\quad \eta=2^{23}b,\quad
 \ell=2^{23}\alpha/30,\quad \lambda_0=\kappa\ell,\quad
 \rho=.9\kappa,\quad\theta=1-\rho,\\
 k_0=(I(x)-I(1))/30,\quad P_0(w)=\min(I(1)/30,180(1-w)_+),\\
 \bar H=P_0+k_0,\quad p_0=\kappa\eta P_0,\qquad H=\kappa\eta\bar H .
 \end{gathered}
$$
Thus $0<\eta\le1$, $L\eta\le514$, $L\ge513$. Use the same $\mathcal V$ as in LARGE with these $\rho,\lambda_0,p_0$. In particular $\lambda_0 bK=\kappa\eta k_0$ with $K$ as in LARGE. We write $m_+=\max(m,0)$, $m_*=\min(m,0)$.

Let $E_0$ be the negative derivative at the same state using $p=0$. The algebra in LARGE (6) carries over unchanged with the new coefficients and with $.307$ replaced by $.308$. Indeed $\log M/(M-1)>.692$ by the first five terms of the inverse hyperbolic tangent series. Thus $f\log R\ge.692 f^2$ and $(f-\log R)/f<.308$ for $f>0$. We give the full bounds on the terms of that inequality.

* The last two terms have sum at least $-\kappa(19\cdot.9-10\cdot.692)390Af^2\ge-.03\lambda_0 A f^2$.
* The absolute value of the bracket multiplying $-xf$ is at most $20\kappa(\Xi\eta|\bar H|+.9|m|)$. Completing a square bounds the loss by
$$
             .04\lambda_0 A f^2+\kappa(.55\eta^2\bar H^2+4m^2).
$$
Indeed $2500(x^2/A)(\Xi^2/.55+.9^2/4)\le\ell$ by (2) if $\beta\le.2$, using $\alpha\ge.8$. Otherwise use $x<5$, $\alpha\ge.5$.
* Use $|\rho m_*d|\le4m_*^2+.051\kappa^2 d^2$. Reserve the terms $500m_+^2$ for the next bounds. The possible loss from
$$
       500m_+^2-\kappa\eta\bar H(Lm+wd)-.55\kappa\eta^2\bar H^2
$$
is at most $\kappa d^2$ times the appropriate entry of this table.

| Case | Bound on the loss factor |
|---|---:|
| $m\ge0$, $d\le0$ | $.3\Xi+.55\cdot.09$ |
| $m<0$, $d\le0$ | $.09\cdot514/(4\cdot180)+.3+.55\cdot.09$ |
| $m<0$, $d\ge0$ | $1/[4(513/180-1.10)]+1/30+1.10/900$ |
| $m\ge0$, $d\ge0$ | $514^2/(2000\cdot900)+\Xi/30+.55/900$ |

As in LARGE §5, $-.3|d|\le k_0\le0$ when $d\le0$, and $0\le k_0\le d/30$ when $d\ge0$. The first row uses $\bar H=k_0$. In the second, $\bar H\ge0$ costs nothing since $\bar H\le180|m|$ and $L\ge513$. When $\bar H<0$ the cap is inactive, so $|\bar H||m|\le k_0^2/(4\cdot180)$ and one uses $L\eta\le514$. In the third, $L\bar H |m|\ge LP_0^2/180$ and $\bar H^2\le2(P_0^2+k_0^2)$. Complete the square in $P_0$ after factoring out $\kappa\eta$. In the fourth, complete the square in $m$ using $(L\eta)^2\le514^2$ and $\kappa^2\le\kappa$.

Each entry plus $.051$ is below $.465$. Thus with $T_s=R^s-1-sf\ge0$, the resulting bound is
$$
 \begin{aligned}
 E_0\ge{}& S+\lambda_0 A(.93-6.16cr)f^2
              +x[\theta\beta d/r-wH+\rho m_+]T_s ,\\
 S={}&(\beta/r-.465\kappa)d^2+(L/w-4\kappa-500)m_+^2
                +(\theta L/w-4\kappa-4)m_*^2\\
 \ge{}&(.035\kappa+\beta^2 x/r)d^2+8m_+^2+43m_*^2 .
 \end{aligned}                                                       \tag{4}
$$
For $w<1/4$ the full $m_*^2$ term in $S$ exceeds $110$.

## 4. A comparison on six saturation intervals

We now verify
$$
                   E_0\ge S+.003\lambda_0 A f^2 .                   \tag{5}
$$
As in LARGE §6, $T_s$ is increasing in $s\ge1$ and $T_{20}/f^2$ is increasing in $R$, using the continuous limit at $R=1$. On a band $l\le\beta\le h$ put $m_h=\Xi/(1-h)$, and use $F_*=2$ when $m_h\le2$, otherwise $F_*=2.005$, throughout that band. On each rectangle with $u\le x\le v$ we bound $T_s/f^2$ by $C$ defined below.
$$
 \begin{aligned}
 j_0&=1-8lu/9,\qquad Z=F_*j_0^{1/10}-1,\\
 C&=\min\left\{\frac{m_h^{20}-1-20(m_h-1)}{(m_h-1)^2},
            \max\left\{2^{17},F_*^{20}j_0^2/Z^2\right\}\right\}.
 \end{aligned}
$$
The first entry uses $R\le m_h$. In the second, for $s\le16$ use $T_{16}/f^2$ at $R=M$ and $M^{16}<2^{17}$, since $M-1>1$. For larger $s$ use (3) and monotonicity.

By $H\le\kappa I(x)/30$, the negative part of the coefficient of $T_s$ in (4) is at most
$$
             \kappa x[\Xi I(x)/30+(1-1.8\beta)(1-x)/(2r)]_+.
$$
It therefore suffices to check
$$
 .93-6.16 c(u)(1-lu)-
      \frac{C}{(1-h)2^{23}/30}
      \frac{v}{A(v)}[\Xi I(v)/30+Q]_+>.003,                       \tag{6}
$$
where
$$
 Q=\begin{cases}
 (1-1.8l)(1-u)/(2(1-hu)) & u<1,\\
 (1-1.8h)(1-u)/(2(1-lu)) & u\ge1 .
 \end{cases}
$$
Indeed $(1-x)/r$ decreases in $x$, and its sign determines which bounds to take on the other factors. The two positive functions $x/A(x)$ and $I(x)$ increase, while $c$ decreases. The last panel always has $lu<1$, even if its right endpoint equals $1/l$.

Use consecutive cuts $.01,.45,.47,.48,.49,.498,.5$ for $\beta$. On each band take the three intervals in $x$ cut at $0,1/2,1,\min(6,1/l)$. For each such interval of length $D_0$ use $1+\lfloor nD_0\rfloor$ equal closed panels, with $(n,\text{bits})=(1024,26),(1433,33)$. The [check](region.py) uses the same formulas for $I/A,x/A$, integer root enclosure and upper logarithm as [LARGE §6](LARGE.md). For $v\le1/2$ the first product in (6) involving $I$ uses $vI(v)/A(v)$ directly and $Q\ge0$. Otherwise $A(v)=1$. Both [runs](region.txt) prove (6) on every rectangle. This proves (5) including endpoints. A [second proof](SHORT_REGION.md) replaces the grids with 23 low-degree polynomials.

## 5. All incidence exponents

Retain $\varepsilon=1-D/D_p$, $J_0=wH-\rho m_+$ and
$$
        B_0=d-m+x(wH+\rho m_*)=x(\theta+J_0)+w(\rho x-1).
$$
We have $\theta+J_0\ge-.3\kappa w$ since $\rho m_+\le\theta$. Also $.3s\kappa xw\le.02\lambda_0 A P$ since $z/A\le390$. By the subtraction formula of [INCIDENCE §2](INCIDENCE.md),
$$
 E_p=E_0+\varepsilon B,\qquad
 B=x(\theta+J_0)R^s+w(\rho xR-1)+\lambda_0 A P f .
$$
If $f=0$, then $E_p=E_0$. If $f>0$, add $\varepsilon x(\theta+J_0)T_s$ to (4) before applying the comparison in §4. As in INCIDENCE §3 the negative part of the coefficient can only decrease. The bracket multiplying $f$ in the rest of $B$ is at least $.98\lambda_0 A P$. For $f<0$ use $1-R^s\le s|f|$ directly as in INCIDENCE §4. Consequently the only costs to be subtracted from the right side of (5) are at most
$$
 \begin{cases}
   \varepsilon[-B_0-.98\lambda_0 A P f]_+ & f>0,\\
   |\varepsilon|[B_0-.98\lambda_0 A P |f|]_+ & f<0 .
 \end{cases}                                                       \tag{7}
$$
A useful bound is
$$
       D/\lambda_0=(1/\beta+z/\alpha)/(2\cdot2^{23}/30)
            \le \begin{cases}
              280/(2\cdot2^{23}/30)&\beta\le1/3,\\
              783/(2\cdot2^{23}/30)&\beta\ge1/3
            \end{cases}                                            \tag{8}
$$
by (2). In both signs we will bound the cost by terms strictly within $S$ away from $d=m=0$. The $f^2$ term of (5) is left intact.

### Positive lag

If $w<1/4$ then $\bar H\ge0$, so $B_0\ge-w$ and the cost is at most $w<1/4$. For $w\ge1/4$ put $q=\beta x$. As in [INCIDENCE §3](INCIDENCE.md), now using the power $1/7$,
$$
 \varepsilon/f\le q^{1/7}\sum_{j=1}^{20}R^{20/7-j}
      \le q^{1/7}\sum_{j=1}^{20}R^{3-j}\le20q^{1/7}\le20A.
$$
Indeed the second sum is convex in $\log R$ and its values at $1,M$ are at most $20$, using $M^2+M+1+1/(M-1)<20$. If $\beta\le.05$ we also have $\varepsilon/f\le40\beta x$ by the chord bound for $R^{20}$ on $[1,\Xi/.95]$.

For $x\ge1$, $(-B_0)_+\le m_+$ because $k_0\ge0$ and $m_*(\rho x-1)\ge-\rho d$. A positive cost then requires $w>1$. By maximizing the quadratic in $f$ in (7) the cost is at most $20D m_+^2/(4\cdot.98\lambda_0)$, below the allowance by (8).

For $x\le1$, $(-B_0)_+\le(1+\Xi/30)|d|+m_+$ by $x|k_0|\le(1-x)/30$. Here $D\le1$. The quadratic bound is a coefficient times $(-B_0)_+^2$. When $\beta\le.05$ use $x/A\le1$ and $w\ge1/4$ to bound the coefficient by $40\beta/(.98\lambda_0)\le20/(.98\cdot.95\cdot2^{23}/30)$. Otherwise use $20/(.98\lambda_0)\le20/(.98\cdot.1\cdot2^{22}/30)$. In each case use $(a_1+a_2)^2\le2(a_1^2+a_2^2)$ and the lower endpoint of the respective $\beta$ range. The resulting coefficients are strictly below $.035\kappa$ and $8$.

### Negative lag

Put $t=-f$. We have $|\varepsilon|\le\beta z/\alpha\le390$, $|\varepsilon|R^s\le1$. For $w<1/4$ use $B$ directly, since $H\le.3+5/30<.47$ and $\rho x\le1.8$. The cost is at most
$$
      x(\theta+wH)_++390w(\rho xR-1)_+
       \le 6(1+.47/4)+390\cdot.8/4<100 .
$$
For $w\ge1/4$ we have
$$
 B_0\le1.07|d|+|m_*|+xwp_0,\qquad xwp_0\le.3\kappa x\le.6
$$
by $k_0\le d_+/30$, $\kappa x\le2$ and $wP_0\le.3$. For $t\ge.02$, $x\ge1/2$, the subtracted term $.98\lambda_0 A P t$ in (7) exceeds the upper bound on $B_0$ by (8), using $x\le6$ for $\beta\le1/3$ and $x\le3$ otherwise. For $t\ge.02$, $x<1/2$, we have $B_0\le1.35x$ as in INCIDENCE, while $A\ge2x$, $D<1$. Again the cost is zero.

For $0<t<.02$ the unchanged bound $|\varepsilon|\le25\beta xt$ gives a cost at most
$$
       \frac{25\beta z}{4\cdot.98\lambda_0 A w}(B_0)_+^2
       \le c_*\,\frac{z}{\alpha A}(B_0)_+^2,\qquad
       c_*=\frac{25}{2\cdot.98\cdot2^{23}/30}.
$$

* For $x\le1.5$, $z/A\le3$ since $z=\alpha x/r$ and $\beta\le.5$. Thus the coefficient is below $.00028$. We have $xwp_0\le270|m_*|$. The loss is at most $.00028\cdot2(1.07^2d^2+271^2m_*^2)$, within the bounds in (4).
* For $x\ge1.5$, $A=1$ and $z/\alpha=x/r$. We have $B_0\le2.3d+|m_*|$ since $d\ge.5$. The $m_*^2$ coefficient is at most $2c_*\cdot780<43$. For $\beta\ge.025$, $2c_*\,2.3^2<\beta^2$ gives the $d^2$ bound. For $\beta\le.025$ use $\kappa x\le.3$, so $B_0\le1.26d+|m_*|$. Then $2c_*\,1.26^2<.00015$, and $(.00015-.01^2)x/r\le.00005\cdot6/(1-.025\cdot6)<.035\kappa$.

## 6. Conclusion

On $\mathcal K$ the derivative calculation forces $E_p>0$ except at $m=d=f=0$, which is exactly equilibrium. As in the weak-saturation case, a minimum on $\mathcal K$ proves that every such set contains equilibrium. Forward compactness in the open octant and local exponential stability hold by [ROBUSTNESS §1](ROBUSTNESS.md), applied at each parameter with $\alpha\ge1/2$. Thus each omega-limit set meets the local attracting neighborhood and every positive solution converges to equilibrium. No common speed of convergence as the rates approach zero is claimed.

The [rational checks](region.py) include both complete rectangle covers. Run from the repository root with

~~~sh
python3 -I -B right-recovery/region.py --check
~~~
