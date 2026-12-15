# Four trapping sublevels and an entry test

[bdolan02](https://github.com/bdolan02) · Mathematical analysis and checks with OpenAI Codex (GPT-6)

Consider the same positive autonomous ODE on the fixed line with incidence exponent zero. Use the coordinates, constants and energy $\mathcal V$ of [TRAP §§1–3](../right-recovery/TRAP.md), including $r=4$ and $\eta=\gamma/4$. In these paragraphs $A=a+b/\beta$ and $B=b/\beta$ are the constants in TRAP, distinct from the two stationary polynomials. Use $q_0$ for the coordinate called $q$ in that proof. In the energy chart it is
$$
 w=\alpha(1+mX),\qquad q_0=m(K-X)/(1+mK),\qquad j=x-y .
$$
Here $\alpha=257/513,\ \beta=256/513,\ \Xi=2\alpha$.

For each row put $g\le\gamma\le h$, with $40000g,40000h$ given in the first column. The remaining entries are exact rationals. No lower bound on a maximum of $x$ is used.

| $40000\gamma$ | $l$ | $P$ | $J$ | $i$ | $o$ | $k_+$ | $L$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| [100,200] | .655 | .28 | 5.7 | .985 | 1.015 | 17.3 | 14.9 |
| [200,400] | .700 | .37 | 5.3 | .973 | 1.027 | 14.5 | 12.6 |
| [400,800] | .760 | .47 | 4.8 | .951 | 1.050 | 10.2 | 10.1 |
| [800,2000] | .855 | .59 | 4 | .899 | 1.108 | 6.1 | 6.5 |

**Lemma.** On every such closed band, the intersection
$$
 l\le w\le\Xi,\qquad |q_0|\le P,\qquad |j|\le J,\qquad
 \mathcal V\le L\gamma
$$
is positively invariant and attracts each of its points to equilibrium. At a common parameter endpoint either row may be used in full.

**Proof.** Keep the notation of TRAP with $R=l-\alpha,\ T=A(1-l)/R,\ k_-=(\Xi-\alpha+\alpha P)^{-1}$. The exact comparisons for each row are
$$
 R>\alpha P,\quad P<1,\quad
 (1+P)/(4l)<i<1-hJ/2,\quad
 e^{hJ}<1+ohJ,\quad (R-\alpha P)e^{k_+\alpha P}>R .
$$
They give compact coordinate boxes in the positive domain, the required bounds on the exponential and logarithmic secants, and positivity of $F+C_0$ in TRAP (3). The inward derivative bound at $w=l$ is $I=A(1-l)-B[(R+\alpha P)e^J-R]$. At $w=\Xi$ the derivative is strictly negative by the equation itself.

Use TRAP's separate square completions with
$$
 c_0=i/2-(A+T)/(8g),\qquad c_j=c_0-h k_+^2/64,\qquad c_q=c_j/c_0.
$$
In the table below, $p_1,p_2,c_3$ are from TRAP §3, and $\Delta_*=4p_1p_2-c_3^2$. The entries are **lower bounds**, rounded down.

| $40000g$ | $10^6I$ | $c_jJ^2$ | $c_qP^2/h$ | $p_1$ | $p_2$ | $\Delta_*$ |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | .205725 | 14.919147 | 14.920261 | .414145 | .000811 | .000852 |
| 200 | .069705 | 12.635095 | 12.758208 | .400729 | .001718 | .001361 |
| 400 | .442060 | 10.172434 | 10.287442 | .374078 | .003336 | .002119 |
| 800 | .513087 | 6.718238 | 6.511208 | .312916 | .006252 | .000686 |

Indeed, the derivative comparison for the triple $(|d_0|,|Y|,|q_0|)$ is the quadratic form with symmetric matrix
$$
 \begin{pmatrix}
 4&-C_1/2&-C_4/2\\
 -C_1/2&L_1&-C_3/2\\
 -C_4/2&-C_3/2&L_2
 \end{pmatrix}
$$
in the notation of TRAP §3. Its leading principal minors are $4,4p_1,\Delta_*$. The script also checks $c_0>0$. In particular $p_2>0$ ensures positivity of the bracket in $L_2$. The bounds hold with the upper enclosure of $e^J$ used in $N_*,U_*,I,L_2$. Both face bounds exceed $L$, so the sublevel misses the $q_0,j$ faces. The energy derivative is strictly negative away from equilibrium, including when $Y=q_0=0$ but $d_0\ne0$. Inward motion at the remaining box faces and strict decay on the sublevel boundary give positive invariance. On this compact set any orbit accumulates only on the zero-derivative set by constancy of the limiting energy along its limit orbits. This proves convergence.

The rational check in [traps.py](traps.py) uses $S_{42}(z)=\sum_{k=0}^{42}z^k/k!$ as a lower bound on $e^z$ and adds $z^{43}/[43!(1-z/44)]$ for an upper bound. Each argument is positive and at most 6. It checks the unrounded inequalities before printing the above floors. No sample trajectories enter these comparisons.

## Sufficient condition for entry

Suppose
$$
 l\le w_1\le1,\quad w_1\le w\le\Xi,\quad |q_0|\le Q\le P,\quad |j|\le J_1\le J .
$$
On any compact invariant set under consideration, $w\le\Xi$ follows from $X<128$. Put
$$
 R_1=w_1-.501,\qquad r_1=R_1-.501Q,\qquad
 T_1=.000062(1-w_1)/R_1+.00000025.
$$
The worst case $w_1=l,\ Q=P$ gives $r_1>0$ in each row. A sufficient entry condition is
$$
 \boxed{\quad
 \frac{w_1Q^2/[2(1-Q)r_1]+T_1J_1+.0001+2T_1^2/.000061}{g}
       +\frac{oJ_1^2}{2}+\frac{J_1Q}{4r_1}< L .\quad}                 \tag{A}
$$
To see this, write $\rho=w-\alpha$. At fixed $w$, $dq_0/dv=(1-q_0)(\rho+\alpha q_0)/w$ in the normalized log coordinate of TRAP. Therefore
$$
 H_0=\int_0^{q_0}\frac{\zeta w}{(1-\zeta)(\rho+\alpha\zeta)}\,d\zeta,
 \qquad k=\int_0^{q_0}\frac{d\zeta}{\rho+\alpha\zeta}.
$$
The quotient $w/[w-\alpha(1+Q)]$ decreases in $w$. Thus $H_0\le w_1Q^2/[2(1-Q)r_1]$ and $|k|\le Q/r_1$, including negative $q_0$. Since $A<.000062,\ B<.00000025,\ A-B>.000061$, monotonicity of $\theta$ gives $|\theta|\le T_1$, and the slow contribution in TRAP (2) is at most $2T_1^2/.000061$. Also $B(e^j-1-j)\le B(e^6-7)<.0001$. The secant bound gives $\int_0^j(e^{\gamma t}-1)\,dt\le o\gamma J_1^2/2$. Finally $\eta=\gamma/4$, so the cross term after division by $\gamma$ is at most $J_1|k|/4$. Combining proves (A). A compact invariant set disjoint from equilibrium cannot meet this entry region.

## Sharper entry test used in the verification

One can replace the two bounds used for $H_0$ and $|k|$ by
$$
 H_0\le\frac{w_1Q^2}{6}
  \left(\frac1{R_1}+\frac{2}{(1+Q)r_1}\right),
 \qquad |k|\le\frac Q2\left(\frac1{R_1}+\frac1{r_1}\right).          \tag{B}
$$
Accordingly, replace the first term of the numerator in (A) by the first bound of (B), and its final term by $J_1Q(1/R_1+1/r_1)/8$.

Indeed, at fixed $|\zeta|=u$, the denominator
$(1-\zeta)(\rho+\alpha\zeta)=\rho+(2\alpha-w)\zeta-\alpha\zeta^2$
is smallest at $\zeta=-u$, since $w\le2\alpha$. After bounding the ratio in $w$ and using $\alpha<.501$, the absolute integrands are at most
$$
 \frac{w_1u}{(1+u)(R_1-.501u)},\qquad \frac1{R_1-.501u}.
$$
The denominators in these fractions are positive and concave on $[0,Q]$, hence their reciprocals are convex and bounded above by the respective endpoint chords. Integrating the chords against $w_1u$ and 1 gives (B). The case $Q=0$ follows directly. Both new bounds are no larger than those in (A).

This lemma proves tests on the listed rectangles in $(w,q_0,j)$ and uses no small-maximum entry claim from TRAP §4.
