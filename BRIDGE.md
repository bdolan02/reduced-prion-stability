# Stability for every positive coupling at one pair of equal rates

**Theorem.** Consider the positive autonomous moment equations in [Gabriel's reduction](NOTE.md) with $R_0>1$. Write $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. The endemic equilibrium is Lyapunov stable and attracts every positive solution when

$$
 \boxed{a=\gamma=1/10,\qquad \beta=1/2,\qquad p=0,\qquad b>0.}
$$

Here $R_0=2+20b$. The [last section](#5-a-neighborhood-uniform-in-b) also proves that one relative neighborhood of $(a,\gamma,\beta,p)=(.1,.1,.5,0)$ works for every $b>0$. Its size is unknown.

The proof combines differential inequalities with certified interval arithmetic. It is a written, computer-assisted result. The differential argument and the checker have no Lean verification. All terminating decimals in the estimates are exact rationals.

| Range of $b$ | Argument |
|---|---|
| $0<b\le .001$ | [Bound on upward excursions](BARRIER.md) |
| $.001\le b\le .01$ | Sections 1–3 below |
| $.01\le b\le .1$ | [History bound](HISTORY.md) |
| $.1\le b\le .25$ | Section 4 below |
| $.25\le b$ | [Logarithmic estimate](LOGBOUND.md), first theorem |

The first row allows both rates to equal $.1$ and $\beta$ to equal $.5$. In the last row $\gamma=a\le1/8$, $a^2\le1/10$ and $b-\beta(3/8+\gamma)\ge1/80$. All four joins include their endpoints.

## 1. A bound using both filter ratios

Use the [coordinates and energy in HISTORY](HISTORY.md#1-coordinates-on-complete-histories). We first prove the second row, so $D=b/a\in[.01,.1]$. Set $\sigma=1+D$, $T=2\sigma$, $a=.1$ and $\ell=.9D$. On a complete trajectory in the compact positive limit set, use

$$
 f=\frac{\sigma-x-by}{\ell},\qquad P=\frac{2x}{1+z},\qquad
 t=\log(f/y),\quad Q=\log(f/z),\quad U=e^{-t}.
$$

A dot denotes differentiation in normalized time. The two averages give $z\le f$, hence $Q\ge0$. With $A=a(U-1)$, $j=e^{a(Q-t)}-1$ and $\Delta=j-A$ we have

$$
 (\log f)^{\cdot}=A,\qquad \dot t=1+A-P,\qquad \dot Q=-\Delta.
$$

The maximum argument for $U$ gives $U\le 1+(T-1)/a\le13$, so $t>-3.5$. The derivations of the cap and energy in Sections 1–3 of HISTORY use only these equations, positivity, $T>1$ and the displayed parameter formulas. We give the changed bounds explicitly.

Let $u_1$ be the upper endpoint of a band of $D$ and put

$$
 m_*=\frac{u_1+.5}{.1+.09/(1.1+2u_1)},\qquad C=\frac98\frac{2m_*}{1+2m_*}.
$$

For $t\ge0$ define $X=-A$, $I(t)=\int_0^t X(s)/(1-X(s))\,ds$, and extend $I$ by zero on $t<0$. The [first history estimate](HISTORY.md#2-using-the-shared-history) gives

$$
 f e^{I(t)}\le\frac{\sigma}{D}\frac{2m_*}{1+2m_*},\qquad
 e^{-I(t)}\le\frac98 e^{-t/9}\quad(t\ge0).
$$

To sharpen it define

$$
 B(t,Q)=\max\{0,\min\{.055(t-3),.16(Q-4.15)\}\}.
$$

**Claim.** For $t\ge0$ one has $f\le(\sigma/D)F$ with $F=C e^{-t/9-B(t,Q)}$.

On $B>0$, the original estimate with $B$ omitted and $m_*<4$ gives $Df/\sigma\le e^{-t/9}$. Also $1-X<.905$ and $(\sigma/D)e^{-Q}\le101e^{-4.15}<1.6$. Since $P=2[\sigma-(\ell+bU)f]/(1+e^{-Q}f)$ decreases in $f$, we get

$$
 P\ge P_0(t):=\frac{2.02(1-.905e^{-t/9})}{1+1.6e^{-t/9}}.
$$

The function $P_0$ is increasing and $P_0(3)>.33$. The derivative of $\log f+I(t)$ is $-XP/(1-X)<-.104P$. The two branches defining the positive correction satisfy

$$
 .055\dot t\le.055(.905-P)<.104P,\qquad
 .16\dot Q\le.16(.905-e^{.415-.1t})<.104P .
$$

For the last inequality, [the checker](bridge.py) compares the middle expression at the right endpoint with $.104P_0$ at the left endpoint on successive intervals cut at $3,6,8,10,13,17,22,\infty$. The exponential term is zero in the limit at infinity.

Thus wherever $B>0$, a short backward step on the complete trajectory increases both candidate sums of $\log f+I$ and the corresponding affine branch. It increases their minimum even at a tie. At a maximum of $\log f+I+B$ on the compact set we must have $B=0$. Applying the original bound there proves the claim. Consequently

$$
 P\ge P_-=\frac{2\sigma[1-(.9+.1U)F]}{1+(\sigma/D)e^{-Q}F}. \tag{1}
$$

## 2. A potential depending on the first ratio

Retain $W,H,G$ from [the kinetic identity](HISTORY.md#3-kinetic-energy-and-its-correction) with the piecewise constant $\chi(Q)$ defined below. In particular

$$
 r=\frac{\sigma}{.9D}e^{-Q},\quad
 \lambda_r=\frac1{1+r},\quad N=\lambda_r r/\sigma,\quad
 d=\frac1{1+\lambda_r U/9},\quad w=1.8D e^Q.
$$

Add a continuous piecewise affine function $\Phi(t)$ with $\Phi(0)=0$. Its slope $s$ is zero outside $[6.2,20]$.

| Interval of $t$ | $6.2$ to $6.6$ | $6.6$ to $6.9$ | $6.9$ to $7.3$ | $7.3$ to $20$ |
|---|---:|---:|---:|---:|
| $s$ | $.055$ | $.077$ | $.10$ | $.15$ |

Since $\dot t=1+A-P$, the resulting dissipation is

$$
 -\frac1N\frac{d}{du}(W+H+\Phi)
 =d(wA^2+j^2)-\Delta G
 +aw d(1+U/9)\frac{(P-1)^2}{P}
 +\frac{s}{N}(P-1-A). \tag{2}
$$

Here $u$ denotes normalized time. The last term uses the lower bound (1) throughout the support of $s$, since $s\ge0$ and $1/N=\sigma+w/2$. The quadratic term can be dropped or bounded using $P_-$ when $P_->1$. Both adjacent choices are tested at each switch of $s$ and $\chi$. The energy is locally Lipschitz. On the preimage of each switching level the derivative of the corresponding coordinate is zero almost everywhere, so the identity holds almost everywhere along trajectories.

Write $j_0=e^{aQ}-1$. For $t=-v<0$, the direct proof for $\Delta\le0$ in [HISTORY, Section 4](HISTORY.md#4-bounds-used-in-the-certificate) is unchanged. For $\Delta>0$, integrate the two terms in $G$ separately. Since $d(-s_1)$ decreases on $0\le s_1\le v$ and $A(-s_1),j(-s_1)\ge0$,

$$
 G\le\chi j_0+\lambda_r\left[
 d(0)^2\{10e^{aQ}(e^{av}-1)-v\}
 -T d(t)^2 a(e^v-1-v)\right].
$$

For $t\ge0$ use the upper and lower bounds on $G$ in the same section of HISTORY according to the sign of $\Delta$. For an interval of $t$ with midpoint rounded down to $m$ in that interval, enclose the integral $J$ using $J(t)=J(m)+(t-m)(TA(\xi)-j(\xi))$ for some $\xi$ between $m$ and $t$. This is the mean value theorem at fixed $D,Q$. When $s>0$ the checker tests the nonnegative sign of $\Delta$ even for $\chi=0$, since the last term in (2) could have either sign.

## 3. Compact certificate and omitted regions

Run `python3 -I -B bridge.py` alongside [history.py](history.py). It uses the [same outward arithmetic](HISTORY.md#6-finite-certificate-and-conclusion) with integer scale $10^{18}$. The input intervals are closed. All 68 lower bands and their counts appear in [bridge.txt](bridge.txt). Each row below gives pairs $(Q,\chi)$, starting a new constant value at the indicated $Q$ and ending it at the next cut. At $D=.015,.024,.04$ choose either adjacent row and keep that choice along the entire trajectory.

| Range of $D$ | Pairs $(Q,\chi)$ |
|---|---|
| $.01$ to $.015$ | $(0,0),(2.6,.23),(3.1,.44),(3.5,.61),(3.8,.8),(4.05,.88),(4.77,.8),(5.25,.74),(5.7,.61),(8.5,0)$ |
| $.015$ to $.024$ | $(0,0),(2.5,.3),(3,.55),(3.5,.8),(3.9,.88),(4.5,.83),(4.9,.75),(5.5,.65),(8.5,0)$ |
| $.024$ to $.04$ | $(0,0),(2.5,.48),(3,.72),(3.5,.855),(4.35,.82),(4.8,.73),(5.5,.62),(8.5,0)$ |
| $.04$ to $.1$ | $(0,0),(2.5,.48),(3,.72),(3.5,.825),(4.35,.79),(4.8,.73),(5.5,.62),(8.5,0)$ |

The 421,616 terminal rectangles cover $0\le Q\le15$, $-3.5\le t\le-.01$ and either $0\le t\le80$ when $\chi>0$ or $.2\le t\le80$ when $\chi=0$. For the omitted pieces the [analytical estimates in HISTORY](HISTORY.md#5-outside-the-rectangles) apply with these changes.

* For $t=-v<0$ with $\Delta>0$ we still have $G\le\chi j_0+\lambda_r vj$. If $v\le.01$, $d>.89$ and $G\le.89j$. If $Q\ge15$ and $v\le.25$, then $\chi=0$, $d>9/11$ and $G\le.25j$. Use $\Delta\le j$ in both cases. If $Q\ge15$ and $v\ge.25$, $d\ge9/22>.4$ and $w\ge.018e^Q$. Thus $dwA^2>.000072e^Q v^2>ve^{.2Q+.7}\ge\Delta G$, using $.000072(.25)e^{12}>e^{.7}$.
* For $0\le t\le.2$, $\Delta<0$, use $w\ge2.02\lambda_r$. Then $dwA^2\ge .9(2.02)\lambda_r(.1t/1.2)^2>.051\lambda_r t^3\ge\Delta G$. For $t\ge0$, $\chi=0$ and $\Delta\ge0$, $G\le0$ independently of $s$, as in HISTORY.
* When $Q\ge15$ and $t\ge6.2$, the original cap already gives $P\ge2.02(1-.901\cdot.51)/(1+101/3000000)>1$. Hence the new term in (2) is nonnegative on this tail whenever active. For $\Delta<0$ we have $t>Q$, $|A|>.09$ and $-\Delta<1$. The adverse estimate $.4(Q+6)+.05Q^2e^{.1Q}$ is less than $.9(.018)e^Q(.09)^2\le dwA^2$ at $Q=15$ and remains smaller since both ratios decrease.
* At $t\ge80$ and $Q\le15$, $s=0$ and the original bound $J>3$ applies. At $t=Q=0$ strictness follows from the quadratic term unless $P=1$, which gives the equilibrium.

Thus (2) is strictly positive away from equilibrium. At a minimum of the energy on the limit set, the forward orbit has constant energy. Absolute continuity and strict decrease almost everywhere away from equilibrium force that minimum point to be the equilibrium. [Local exponential stability](FILTERS.md#local-stability-and-checks) now gives convergence of the initial orbit.

## 4. The range from one tenth to one quarter

For $1\le D\le5/2$ use the energy of HISTORY with $\chi=0$, $B=0$ and $\Phi=0$. Here $4\le T\le7$, $U\le61$, $t>-4.2$, $d\ge9/70>1/8$, $w\ge1.8e^Q$ and $w\ge4\lambda_r$. The original upper bound $C e^{-t/9}$ applies with $C$ calculated for each band, without assuming $C\le1$.

The checker calls the original interval routine on $0\le Q\le12$, $-4.2\le t\le-.1$ and $.2\le t\le128$. The five bands cut at $1,1.1,1.3,1.6,2,2.5$ require 6,786 rectangles. We justify the other regions here.

* At $t=-v<0$, $\Delta\le0$ is handled directly as before. For $\Delta>0$, $\Delta G\le vj^2<dj^2$ when $v\le.1$. For $v\ge.1$ and $Q\ge12$ we have $dwA^2>.00225e^Qv^2>ve^{.2Q+.84}\ge\Delta G$ since $.000225e^{9.6}>e^{.84}$.
* At $t\ge0$, $\Delta\ge0$ implies $G\le0$. If $\Delta<0$ and $t\le.2$, then $Q<t$, $-\Delta\le.1t$ and $|TA(s_1)-j(s_1)|\le.81t$ for $0\le s_1\le t$. Thus $\Delta G\le.081\lambda_r t^3<.025\lambda_r t^2\le dwA^2$.
* For $Q\ge12$ and $\Delta<0$, $t>Q$ and $|A|>.09$. The integrand in the definition of $G$ is nonnegative after $Q+13$ because $1-e^{-1.3}>.7$. As in HISTORY its negative part gives $-G\le.7(Q+13)+.05Q^2e^{.1Q}$. This is less than $.9(1.8)e^Q(.09)^2$ at 12, and division by $e^Q$ gives decreasing ratios thereafter. Use $-\Delta<1$.
* For $Q\le12$ and $t\ge128$, $\Delta<0$ and $J\ge.3t-10e^{1.2}>4$. The lower bound (4) of HISTORY gives $G>0$.

The same minimum argument completes this interval. Together the five rows of the first table cover all positive $b$.

A separate implementation by another Codex agent checked all 73 new bands using scale $10^{23}$, a different exponential enclosure and direct interval division. It used 421,612 rectangles for the lower interval and 6,786 for the upper interval. The subdivision counts can differ because a tighter enclosure can end a subdivision earlier. Both checks covered the entire intervals.

## 5. A neighborhood uniform in b

**Corollary.** There is an $\varepsilon>0$ such that the same conclusion holds for every $b>0$ whenever

$$
 |a-.1|<\varepsilon,\quad |\gamma-.1|<\varepsilon,\quad
 |\beta-.5|<\varepsilon,\quad 0\le p<\varepsilon .
$$

Only existence of this radius is proved. It gives no uniform convergence rate. To see why the radius can be independent of $b$, start in the larger box $a,\gamma\in[.05,.2]$, $\beta\in[.4,.6]$, $p\in[0,.1]$.

* If $0<b\le10^{-13}$, the [filter difference theorem](DIFFERENCE.md) gives $M\le(1+b/(a\beta))R_0^{1/\gamma}\le1.5\cdot3^{20}$. Hence $(1-a)bM/a\le20\cdot10^{-13}\cdot1.5\cdot3^{20}<.02\le(1-\beta)\min(a,\gamma)$.
* If $b\ge12$, use [the joint filter criterion](JOINT.md) at $m=0$, $k=1$. Its left side is $b/\beta\ge20$ and its right side is at most $\max\{19,.6\}$, since $C=1/\gamma-1$.

On the compact middle interval $10^{-13}\le b\le12$, apply the [persistence argument](KINETIC.md#6-persistence-near-each-parameter-point). Here are details of the uniform bounds. On any compact positive limit set the maximum of $x+by$ gives $x+by\le1+b/a$, so $x\le241$ and $y,z\le Y=10^{13}+20$, using $z=y$ at a maximum of $z$. The equation at a minimum of $x$ gives $x\ge(a+b)/(a+bY/.4)$, uniformly positive.

Let $L=\max\{30,\log(5Y)/(1-2^{-1/20})\}$. If $y\le.1$ throughout an interval of length $L$, the inequality $\dot x\ge a+b-(a+b/4)x$ gives $x\ge1-e^{-L/20}>.75$ at the end. While $z\ge.2$, its logarithmic derivative is at most $2^{-1/20}-1$, so $z\le.2$ at the end and the denominator $1-\beta+\beta y^p z^{1-p}$ is at most $.68$. Thus $\dot y>0$ there. At a minimum of $y$ on the limit set, the preceding interval on a complete trajectory must contain a value above $.1$. Since $(\log y)^{\cdot}\ge-1$, this gives $y\ge.1 e^{-L}$, and the same lower bound follows for $z$ at its minimum.

If there were no such radius, take counterexamples approaching the fixed four parameters. Pass to a subsequence with $b$ converging in the middle interval. By the [strict Hurwitz property](FILTERS.md#local-stability-and-checks), a single positive definite quadratic form about equilibrium has strictly negative derivative in a common small punctured ball for all sufficiently close parameters. Indeed take the solution of the Lyapunov equation with right side $-I$ at the limiting Jacobian and use continuity of the state derivative. Every trajectory entering a small open sublevel in the ball converges to equilibrium. The counterexamples must therefore fail attraction, and their limit sets avoid the sublevel. Otherwise the original trajectories would visit it.

Pick a point on each such set. The uniform interior bounds give a convergent subsequence with a positive limit. The fixed-parameter theorem just proved implies that its forward orbit enters the open sublevel in finite time. Continuous dependence then gives the same entry for the approximating points, contradicting invariance of their limit sets. This proves the corollary.

The result concerns the autonomous equations. It does not establish convergence for arbitrary model parameters, the growth-fragmentation PDE or experimental systems. The present sufficient conditions build on the earlier companion proofs. The calculations cover continuous ranges independently of any simulated trajectory.
