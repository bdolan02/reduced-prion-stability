# From a compact invariant set to a common section

[bdolan02](https://github.com/bdolan02) · Computer-assisted mathematics with OpenAI Codex (GPT-6)

We work with [Gabriel's limiting system](https://doi.org/10.3934/mbe.2015.12.789) and the fixed rates and coordinates of [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). Only the exponent $\gamma$ varies. Each trajectory keeps it fixed. The analytic bounds and stationary search use a slightly enlarged interval. The conclusion about visits to the entrance set is asserted only for the interval of [the count theorem](README.md), where all comparison domains are available.

## 1. Uniform estimates

Let
$$
 q=40000\gamma,\qquad 265/8\le q\le2727/32,\qquad
 g=.000825<\gamma<h_0=.00214.
$$
Take a nonempty compact invariant set $\mathcal K$ in the open octant that misses the equilibrium $e$. Every orbit in $\mathcal K$ is complete in it. We allow $\mathcal K$ to contain either or both cycles. The estimates in this note use no information about cycles.

For the [trapping argument, §§1–4](../right-recovery/TRAP.md), substitute $g,h_0$ in place of its exponent bounds and use
$$
 \ell=5/8,\quad P=.20,\quad J=6,\quad r=4,\quad L=16,\qquad
 i=.993,\quad o=1.007,\quad k_+=17,\quad m_0=124,\quad J_0=5.49 .
$$
The variable called $q$ in the trapping lemma is a state coordinate, here denoted $q_0$. The [rational calculations](bounds.py) give [these strict inequalities](bounds.txt).

* The two faces exceed $16.181$ and $18.298$. The reduced coefficients $p_1,p_2$ exceed $.402$ and $.000108$, and four times their reduced matrix determinant exceeds $.000082$.
* The logarithmic secant and both inward tests in that proof hold. The upper $w$ face uses the identical algebraic identity. At a small maximum the entry estimate is less than $15.373$.

Consequently the trap gives convergence to $e$ on its sublevel, which $\mathcal K$ must miss, and $\max_{\mathcal K} W^{1/\gamma}Q/Q_*>124$. Here $Q_*=1/514$. We use the following chart and auxiliary variables.
$$
 \begin{gathered}
 x=\log(2 W^{1/\gamma}Q),\quad y=\log(2Q),\quad
 m=1/128,\quad E=e^x,\quad K=32768e^y,\quad D=1+mK,\\
 H=128(\tau V-1)+mE,\quad X=H-mE,\quad h=H-m,\quad
 t=1-E,\quad l=1-m^2,\quad P_0=1-m^2 E .
 \end{gathered}
$$
In forward time $\sigma=t_{\rm orig}/128$,
$$
 \dot x=(X-K)/D,\qquad \dot H=1-mH-lE,\qquad
 \dot y=G:=128(e^{\gamma(x-y)}-1).
$$
The trajectory comparisons allow signed times. For $M=\max_{\mathcal K} x$ we have $257 e^M>124$, so $M>-.75$.

In the [contact estimates, §§1, 3–4](../right-recovery/CONTACT.md) replace the lower bound on $M$ by $-.75$. The argument for $M>0$ is unchanged. For $M\le0$ it uses only $f(M)\le f(-.75)<1$ with $f(x)=e^x-1-x$. Convexity on $[-.75,M_0]$ and $f(2)>1$ keep the same height table for $M_0\ge2$. The height proof with $t_0=1$ uses the upper bound $h_0$. For the speed test we have $128\exp(37h_0)<140$. In particular
$$
            M<8.525,\quad -76<X<H<128,\quad y<-4.5,\quad K<365 .
$$
Neither the excursions through $y=-28$ nor the resulting additional restrictions on maxima in the contact proof are used.

In fact the separate small-maximum estimate is optional for this count. If $M\le0$ and $\min_{\mathcal K}X\le0$, evaluate the reverse derivative $mX-1+E(1+mX)/D$ at a minimum of $X$. There $0<1+mX\le1,\ E\le1,\ D>1$, so the derivative is negative, impossible at an extremum on a complete orbit. Thus $X>0$ in that case and all required lower height bounds are automatic. When $M>0$, the argument in CONTACT §1 already gives the bounds using only that sign. The attracting sublevel from TRAP §§1–3 is still used for individual entry tests.

In [the shorter energy test, equation (11)](../longer-recovery/README.md#3-a-sharper-test-for-a-trajectory-to-enter-the-trapping-region), take $|q_0|\le Q_0\le .19$, a slightly stricter condition than $.20$. Use the divisor $.000825$ instead of $.00213$ and require the resulting whole expression to be less than $16$. Indeed $o/2<.504$ still holds. The bounds on $A,B,\alpha$ of that test, its use of $\ell\le w_1\le 1$ and positivity of the denominators are unchanged. These substitutions validate the entry checks anywhere on $\mathcal K$.

## 2. Stationary graph

Let
$$
 \mathcal E=\tfrac12h^2-t-x-\tfrac12m^2t^2,\qquad
 C=\max_{\mathcal K}\mathcal E .
$$
We use a maximum on the **whole** set. In particular $\mathcal E$ anywhere else on the same orbit is at most $C$, even before the maximum. This is the source of comparison inequalities in both directions.

The [energy calculation, §2](../longer-recovery/README.md#2-one-surface-replaces-the-different-types-of-contacts) through its equation (7) gives $C>79/8$, $y+C>-1.001$ on $\mathcal K$ and
$$
 \begin{aligned}
 D\dot{\mathcal E}&=KB-A,\\
 A&=m[(P_0+mh)t^2+h^2],\qquad
 B=t(P_0+mlh)-m^2 h^2 .
 \end{aligned}
$$
At a maximizer $A,B>0$, $t>0$, $x<0$ and $K=A/B$, so $y=\log(A/(32768B))>-15.5$. These symbols $A,B$ are local to the energy formula. They are unrelated to the trap constants or the attracting orbit.

The [flight inequality, (7)](../right-recovery/CONTACT.md#3-height-and-admissible-contact-rectangles) rules out $x\le-160$ at this point. Use the displayed lower bound on $y$, target $-4.5$, $d_0=144.5$ and $L=76$. In fact
$$
 g d_0^2(1/2+g d_0/6)>(76/128)\cdot11+(52/128)(11/8).
$$
The two stationary domains for $(x,h,q)$ are therefore
$$
 \begin{array}{c|ccc}
 N&[-160,0]&[-77,0]&[265/8,2727/32]\\
 P&[-160,0]&[0,128]&[265/8,2727/32] .
 \end{array}
$$
Every stationary candidate also satisfies equations (9) and (10) of the same energy calculation. To see the signs directly, put $d=B+mA$, so $\dot t=E(A-XB)/d$. Differentiating $KB-A$ gives the necessary inequality
$$
 K(BG+B_t\dot t+B_h\dot h)-A_t\dot t-A_h\dot h\le0 .
$$
Multiplication by $Bd>0$ and substitution of the lower bound $128\gamma(x+4.5)$ for $G$ gives the cleared test. Here $P_0=1-m^2+m^2t$ in the derivatives with respect to $t$. The cleared test is valid at any potential solution even when a box also contains points of nonpositive $B$.

## 3. The entrance set

On the plane $x=-1$, define the closed set $\mathcal W$ by the following inequalities. Use the parameter $T=(q-60)/32$.
$$
 \begin{aligned}
 c&=-9.519+T(1.026+T(.419-.146T)),\\
 k&=.695+T(.125+T(-.087+.015T)),\\
 \ell_0&=-5.028+T(-1.163+T(-.057-.078T)),\\
 j&=.734+T(-.588+T(-1.035+.797T)),\\
 F(H)&=(H-\ell_0)^2-j,\qquad Y(H)=c+k(H+5)-.2 F(H),\\
 -53/8&\le H\le-13/4,\qquad |F(H)|\le .42,\qquad |y-Y(H)|\le .075 .
 \end{aligned}
$$
The auxiliary polynomials are coordinate choices. No approximation hypothesis on their fit to the two cycles enters the proof.

**Maximum test.** From here on take $67897/2048\le q\le10907/128$. The [complete stationary covers](CHECKS.md) give at a maximum
$$
              C\le30,\qquad \mathcal K\cap(\mathcal W\cup\mathcal B\cup D_+)\ne\varnothing .
$$
Indeed, the first eleven tests are contradictions to §§1–2. Each remaining test checks the energy cap on the **initial** box and projects the **final** box to $\mathcal W$, the outer region $\mathcal B$ below or the [positive strip](README.md#3-the-comparisons-in-coordinates) $D_+$ of any applicable row. The initial cap makes it possible to exclude the last two destinations in that order. Using a bound on the energy at the final mark alone would not suffice.

For later coverage, $|T|<1$. For $T\ge0$, $j\le.734$. For $T<0$, $j\le.734+.588^2/(4\cdot1.035)<.82$. Hence $|H-\ell_0|<1.25$ on $\mathcal W$. The [geometry check](geometry.py) uses a second bound $j<.86$ from a uniform grid of spacing $1/64$ and $|j'|<6$ on $[-1,1]$. Either bound suffices.

## 4. A closed outer region

Still at $x=-1$, let
$$
 \begin{aligned}
 H_b(q)&=-2.68-(q-41)(.032+.00046(q-41)),\quad s=H+2,\\
 Y_b(H,q)&=-8.367+s(.186+s(-.0259+.0038s))\\
          &\quad+T(.4676+s(-.0632+.0086s)+T(-.04+.0061s+.0013T)),\\
 \mathcal B&=\{H_b(q)\le H\le0,\quad |y-Y_b(H,q)|\le1/16\}.
 \end{aligned}
$$
The boundary $H=0$ is included for compactness. We reserve the word *mark* for $x=-1,H<0$. A point on that boundary is a section point. All the stated sets lie inside the physical chart since $X>-128$ there.

**Outer test.** The [outer cover](CHECKS.md) gives a transfer from each point of $\mathcal K\cap\mathcal B$ to another point on the same orbit with either $\mathcal E>30$ or a mark in $\mathcal B$ with strictly larger $H$. The first is impossible after §3. If the intersection is nonempty, choose a point maximizing $H$ there. The second is also impossible. Thus $\mathcal K$ must miss $\mathcal B$.

The final exclusion of $D_+$ in [§2 of the proof](README.md#2-what-the-global-tests-must-show) then implies $\mathcal K\cap\mathcal W\ne\varnothing$ on the stated count interval. This conclusion still allows $\mathcal K$ to contain the attracting orbit. The [remaining reductions](README.md) will invoke the absence of that orbit only where needed.
