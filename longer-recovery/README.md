# A maximum principle for a longer interval of global attraction

[bdolan02](https://github.com/bdolan02) · Analysis of [Pierre Gabriel's limiting equations](https://doi.org/10.3934/mbe.2015.12.789) with OpenAI Codex (GPT-6)

**Theorem.** The [upper-fold argument](../right-recovery/THEOREM.md) and the maximum principle below give global attraction for every $\gamma_+<\gamma\le1/400$. The [next proof](../last-gap/README.md) treats the larger exponents.

## 1. The interval and the question

Use $\lambda=\mu=M_p=1$, $\delta=1/16384$, $\tau=1/8192$, $\omega=512$ and $p=0$. As in [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453), work in the open octant. For
$$
                 \frac{171}{80000}\le\gamma\le\frac1{400},             \tag{1}
$$
every positive solution converges to the locally exponentially stable equilibrium $(4202496/257,1,1/514)$. At the lower end this joins the earlier result without a gap. The method below excludes periodic and nonperiodic obstructions together. It needs no estimates of first returns or their derivatives.

By [confinement and local stability](../right-recovery/THEOREM.md), failure of this assertion is equivalent to existence of a nonempty compact invariant set $\mathcal K$ disjoint from equilibrium. The confinement proof uses only $\gamma>0$. For local stability on (1) one can use the [extended trapping region](../right-recovery/TRAP.md) or the [cubic test](../right-recovery/ROBUSTNESS.md). Invariance here means that each trajectory through $\mathcal K$ stays in it for every real time. Throughout, assume such a set for a fixed parameter in (1).

In **forward** time $\sigma=t_{\rm original}/128$, use
$$
 \begin{gathered}
 m=1/128,\quad l=1-m^2,\quad x=\log(2W^{1/\gamma}Q),\quad y=\log(2Q),\\
 E=e^x,\quad t=1-E,\quad P=1-m^2E,\quad K=32768e^y,\quad D=1+mK,\\
 X=(\tau V-1)/m,\qquad H=X+mE,\qquad h=H-m=X-mt .
 \end{gathered}
$$
From now on $t$ denotes $1-E$. In the chart of [the contact proof](../right-recovery/CONTACT.md) the equations are
$$
 x'=(h+mt-K)/D,\qquad h'=lt-mh,\qquad y'=G=128(e^{\gamma(x-y)}-1).
                                                               \tag{2}
$$
That proof and the extended row of [the trap calculation](../right-recovery/extended.out) give
$$
 -.625<M:=\max_{\mathcal K} x<8.525,\qquad
 -76<X<H<128,\qquad y<-4.5,\qquad K<365 .                       \tag{3}
$$
In using the speed tests of CONTACT §4, use its **secant** bound $128(e^{37\gamma}-1)/(37\gamma)<135<140$ throughout (1). The coarser exponential derivative bound for the earlier, narrower range would be insufficient here.

## 2. One surface replaces the different types of contacts

Define an energy
$$
 \mathcal E(x,h)=\tfrac12 h^2+U(x),\qquad
 U(x)=-t-x-\tfrac12m^2t^2 .
$$
We have $U'=-tP$. Here and below $E<5100$ and $P>0$ even for $x\le8.53125$. Thus $U$ has minimum zero at $x=0$ on this range. Write $C=\max_{\mathcal K}\mathcal E$.

**Lower bound.** At a minimum of $y$ we have $x=y$ and $0\le y''=128\gamma x'$, hence $K\le X<128$. It follows that $x<-\log256$, $0<t<1$ and $h\ge K-m$. Therefore
$$
 C\ge\log32768-1-\log K-\tfrac12 m^2+\tfrac12(K-m)_+^2.
$$
Use $\log K\le K-1$. For $K\ge m$ the lower bound becomes $\log32768-K+K^2/2-mK$. For $K<m$ it exceeds $\log32768-m-m^2/2$. Consequently
$$
 C\ge\log32768-\tfrac12(1+m)^2>9.889>79/8 .                       \tag{4}
$$
This estimate itself requires only a compact invariant set and $X<128$, hence works at every $\gamma>0$. At every state $x\ge-1-m^2/2-C$ by the definition when $x\le0$ and by (4) when $x>0$. At a minimum of $y$ we have $x=y$, so throughout the set
$$
                   y+C>-1.001.                                 \tag{5}
$$

**Stationarity.** Differentiating the energy along (2) yields
$$
 D\mathcal E'=KB-A,\qquad
 A=m[(P+mh)t^2+h^2],\qquad B=t(P+mlh)-m^2h^2.                     \tag{6}
$$
Here $P+mh=1+mX-m^2>.4$ by (3), and $-77<h<128$. Thus $P+mlh=P+mh-m^3h>.399$. At an energy maximum $A>0$, since equality would force $t=h=0$ and $C=0$. Hence
$$
             B>0,\qquad t>0,\qquad x<0,\qquad K=A/B.              \tag{7}
$$
At such a mark $P+mlh\le2$. For $t\ge.9$ we get
$$
 K\ge mt\frac{P+mh}{P+mlh}
     \ge m\cdot.9\frac{.4}{.4+77m^3}>.0069 .
$$
For $0<t<.9$ we have $x>-\log 10$ and $U(x)<\log 10-.9<1.5$. By (4), $h^2>4$ so $K\ge mh^2/2>.015$. In either case $K>32768e^{-15.5}$, or $y>-15.5$.

If $x\le-97$ at this point apply [the flight test, inequality (7)](../right-recovery/CONTACT.md) with $x_U=-97$, $y_L=-15.5$, $Y=-4.5$, $L=76$ and $g_0=.00213$. Its hypothesis follows from
$$
 .00213(81.5)^2(1/2+.00213\cdot81.5/6)>
 (76/128)\cdot11 + (52/128)(11/8)
$$
and $\log(1+256e^{-4.5})<11/8$. Reaching $Y$ is impossible by (3).

Thus a single graph $y=\log(A/(32768B))$ over two closed rectangles suffices. Put $q=40000\gamma$ for the parameter in the check. The rectangles with parameter included are
$$
 \begin{array}{c|ccc}
 &x&h&q\\ \hline
 N&[-97,0]&[-77,0]&[171/2,100]\\
 P&[-97,0]&[0,128]&[171/2,100].
 \end{array}                                                    \tag{8}
$$
The label $P$ in this table denotes the nonnegative half of the domain. The polynomial $P$ in the equations remains $1-m^2E$.

**Curvature.** At the maximum let $d=B+mA$. Then $t'=E(A-XB)/d$. By (6), the second derivative condition is
$$
 K(BG+B_t t'+B_h h')-A_t t'-A_h h'\le0.                         \tag{9}
$$
Multiplying by $Bd>0$ and substituting $G\ge128\gamma(x-y)\ge128\gamma(x+4.5)$ gives the necessary inequality
$$
 128\gamma ABd(x+4.5)+(AB_t-BA_t)E(A-XB)
                  +(AB_h-BA_h)h'd\le0.                          \tag{10}
$$
This version can be used even when a full box does not have a verified positive lower bound on $B$, since positivity is necessary at any candidate in it.

## 3. A sharper test for a trajectory to enter the trapping region

The extended row of [TRAP §§2–3, 5](../right-recovery/TRAP.md) uses $w=(1+mX)257/513$, $j=x-y$ and $q_0=m(K-X)/D$. Here $q_0$ is the variable called $q$ in that proof. Let $w\ge w_1\ge.625$, $w_1\le1$, $|q_0|\le Q_0\le.21$, $|j|\le J\le6$. The upper bound $w\le\Xi$ holds throughout. Set
$$
 r_1=w_1-.501-.501Q_0,\qquad
 T_1=.000062(1-w_1)/(w_1-.501)+.00000025.
$$
In particular $r_1>0$. In the notation of TRAP, $dq_0/dv=(1-q_0)(\rho+\alpha q_0)/w$ at fixed $w$. The quantity $w/(w-\alpha(1+Q_0))$ decreases with $w$. Changing variables in $H_0$ along the integration segment from $q_0=0$ to its signed endpoint therefore gives
$$
 H_0\le\frac{w_1 Q_0^2}{2(1-Q_0)r_1},\qquad |k|\le Q_0/r_1 .
$$
Distinguish the constants $A_0,B_0$ called $A,B$ in TRAP from (6). We have $A_0<.000062$, $B_0<.00000025$, $A_0-B_0>.000061$, so $|\theta|\le T_1$. The exponential remainder contributes at most $B_0(e^6-7)<.0001$. The last term of the trap energy is bounded by $2T_1^2/.000061$ and the extended exponential secant is at most $1.008$. Thus a sufficient condition for the energy in TRAP (2) to be strictly less than $16.8\gamma$ is
$$
 \frac{w_1 Q_0^2/(2(1-Q_0)r_1)+T_1J+.0001+2T_1^2/.000061}{.00213}
             +.504J^2+\frac{J Q_0}{4r_1}<16.8.                   \tag{11}
$$
Every trajectory meeting this condition converges to equilibrium, impossible within $\mathcal K$.

## 4. From exclusions to global attraction

Every candidate point from (8) must satisfy (3)–(10), avoid (11), and have an entire trajectory within $\mathcal K$. At every other point on that trajectory, in either time direction, (3), (5), the upper bound $\mathcal E\le C$ and exclusion of (11) still hold. The same flight and speed tests apply. An upper bound $U_0$ for $M$ is available whenever $0<U_0\le8.53125$ and $U(U_0)>C$, since $U$ is increasing for positive $x$ in this range.

The [finite checks](VALIDATION.md) exclude every box of (8). The [two rows](cover.txt) together contain 171,715 terminal boxes and 19,415,156 propagation steps. Thus no maximum is possible. This contradicts compactness, proving global asymptotic stability throughout (1). Combining with the [exact upper-fold classification](../right-recovery/WINDOW.md) then replaces $171/80000$ there by $1/400$. The [uniform compactness argument](../right-recovery/ROBUSTNESS.md) applies to (1) as well. Otherwise a sequence of nearby failures would have a limiting parameter in (1) and, by taking complete orbits from their compact invariant sets, a compact invariant obstruction at that parameter. The orbits all avoid a common local Lyapunov neighborhood by local exponential stability and stay in a common compact subset of the positive octant. The contradiction proves persistence under sufficiently small admissible changes of the normalized rates and exponent $p$. No numerical size for this neighborhood follows.

This analysis concerns a mathematical dynamical system. Earlier equations, rates, trapping bounds and trajectory estimates are identified above. The new extremum argument, comparison and checks were developed under bdolan02 with OpenAI Codex (GPT-6). No Lean certification or human peer review is claimed.
