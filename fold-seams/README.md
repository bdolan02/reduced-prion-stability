# Two return charts between the folds

[bdolan02](https://github.com/bdolan02) · Computer-assisted mathematics with OpenAI Codex (GPT-6)

We study [Pierre Gabriel's reduced autonomous equations](https://doi.org/10.3934/mbe.2015.12.789) on the fixed line of [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453), using the scaled section of that example. [147as001](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453#issuecomment-7670454282) gave numerical return and stability estimates. The [earlier continuation](../periodic-fold/CONTINUATION.md) already gives two periodic solutions at each of the exponents here. Our objective is to control **all** returns that stay in a specified rectangle and locate every possible first exit.

## 1. Result

Use $\lambda=\mu=M_p=1$, $\delta=1/16384$, $\tau=1/8192$, $\omega=512$, $p=0$ and positive states. Write $q=40000\gamma$, $r=6400\gamma=4q/25$. Consider these two closed ranges.

| Chart | Range of $q$ | Parameter $t$ | Verified range of $t$ |
|---|---|---|---|
| Lower | $[67897/2048,33.25]$ | $r-5.304101705$ | $[.0003,.016]$ |
| Upper | $[84.90625,10907/128]$ | $13.634851848-r$ | $[.001,.05]$ |

The last column contains the indicated $q$ range, converted to $t$, strictly in its interior. We prove the local estimates on that entire last column. Here $t$ is constant along each orbit. All finite decimals in the proof are exact rationals.

Use $m=1/128$, $x=\log(2W^{1/\gamma}Q)$, $y=\log(2Q)$, $H=128(\tau V_{\rm orig}-1)+me^x$. With $E=e^x$ and $K=32768e^y$, the field in forward time $\sigma=t_{\rm orig}/128$ is
$$
 x'=(H-mE-K)/(1+mK),\qquad
 H'=1-mH-(1-m^2)E,\qquad y'=128(e^{\gamma(x-y)}-1).
$$
A **mark** means $x=-1,\ H<0$, so $x'<0$. At a mark use
$$
 h=H-H_0,\qquad v=y-Y(h,t),\qquad
 Y(h,t)=Y_0+kh+ah^2+bt+ch^3+dht+et^2.
$$

| Chart | $H_0$ | $Y_0$ | $k$ | $a$ | $b$ | $c$ | $d$ | $e$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Lower | $-4.044335326$ | $-9.499549895$ | $.520121$ | $-.143$ | $.158$ | $.055$ | $-.053$ | $-.01$ |
| Upper | $-6.015575206$ | $-9.278201085$ | $.74636518$ | $-.283$ | $-.214$ | $.111$ | $.123$ | $-.01$ |

The polynomial is a coordinate choice. No invariance or approximation accuracy of its graph is assumed. Define the closed rectangle
$$
 \mathcal R=\{ |h|\le .18,\ |v|\le w \}
$$
and the possible exit region
$$
 \mathcal E=\{ .18<h<M,\ |v|<.00022\}.
$$

| Chart | $w$ | $M$ | Slope of the separating graph | Vertical contraction factor |
|---|---:|---:|---:|---:|
| Lower | $.00075$ | $.191$ | $(3,5.1)$ | $.251$ |
| Upper | $.0025$ | $.197$ | $(.78,1.5)$ | $.023$ |

**Local theorem.** There is a smooth first positive marked return $F=(P,V)$ on $\mathcal R$, expressed in the same coordinates even if the image is outside. The scaled return time lies in $(11,13)$ below and $(14,16)$ above. There are exactly two fixed marks in $\mathcal R$, an attracting mark $a_*$ and a saddle mark $s_*$. Write their abscissae as $h_a,h_s$. Then
$$
 -.14<h_a<-.007<0<.007<h_s<.14 .
$$
For $t\ge.015$ in the lower chart and $t\ge.049$ in the upper chart, $h_s-h_a>.2$.

For each $|v|\le w$ there is a unique $\chi(v)$ in $(0,.146)$ with all the following properties.

* If $h<\chi(v)$, every return stays in $\mathcal R$ and the marks converge to $a_*$.
* If $h=\chi(v)$, every return stays in $\mathcal R$ and the marks converge to $s_*$. Vertical differences between any two such sequences contract at each step by the factor in the table.
* If $h>\chi(v)$, a first exit occurs after finitely many returns and the exit mark is in $\mathcal E$.

The slope bounds in the table hold for every secant of $\chi$. The graph is smooth, with one-sided restrictions at the ends. The two fixed marks give distinct periodic orbits $\mathcal A,\mathcal S$ with one mark per least period. Their identities at the overlap with the [lower](../fold-threshold/TWO_CYCLES.md) and [upper](../right-recovery/PAIR.md) counts follow from those whole-space counts. The roots here are simple and continue across the indicated connected ranges.

An orbit leaving the rectangle could in principle make a distant excursion. Section 5 gives the additional hypotheses needed for a global count. No such excursion is discarded solely because its orbit leaves the chart.

## 2. Fixed points from first derivatives

Set
$$
 A=P_h,\quad B=P_v,\quad C=V_h,\quad D=V_v,\quad
 J=(A-1)(1-D)+BC,\quad G=P-h-\eta(V-v).
$$
The finite tests in §6 give the following strict bounds on the whole input rectangle.

| Chart | $A$ | $B$ | $\lvert C\rvert$ below | $D$ | $\eta$ |
|---|---|---|---:|---|---:|
| Lower | $(.908,1.091)$ | $(-3.32,-2.70)$ | $.00063$ | $(.214,.247)$ | $3.9$ |
| Upper | $(.84,1.16)$ | $(-1.22,-.90)$ | $.003$ | $(.013,.017)$ | $1.07$ |

Throughout,
$$
 -.18<P<M,\qquad |V|<.00022<w,\qquad P-h>.0025\quad\text{at }h=\pm.18.
$$
Thus every first exit belongs to $\mathcal E$. For each $h$ the map $v\mapsto V(h,v)$ contracts $[-w,w]$ into its interior. Write $\psi(h)$ for its unique fixed point, smooth by the implicit function theorem. Holding $t$ fixed, set
$$
 f(h)=P(h,\psi(h))-h.
$$
On the graph $v=\psi(h)$,
$$
 G=f(h),\qquad f'(h)=J/(1-D)
$$
since $\psi'=C/(1-D)$. The numerical sign test is the following disjunction **on this graph**.
$$
   G<0\quad\text{or}\quad hJ>0 .
$$
In particular $f(0)<0$. The face bounds give $f(\pm.18)>0$. There is at least one zero on each side, and all zeros on the left have negative derivative while all on the right have positive derivative. There can be no more. Indeed the zeros are isolated and cannot accumulate on the compact interval. Two successive zeros on one side would require conflicting signs between them.

The bracket tests give $f(\pm.14)>0$ and $f(\pm.007)<0$ throughout. In the lower chart $f(\pm.10)<0$ for $.015\le t\le.016$. In the upper chart $f(-.09)<0$ and $f(.11)<0$ for $.049\le t\le.05$. This proves the stated separations.

The derivative table gives $0<AD-BC<1$, $A+D>0$ and $(A-D)^2+4BC>0$. Thus both eigenvalues are positive and real at a fixed mark. The characteristic polynomial has value $-J$ at $1$. At the left root this is positive, so both eigenvalues are below one by the product bound. At the right root one lies above one and the other below one. The first-mark property and transversality identify these as the nontrivial multipliers. A shorter positive period would produce an earlier mark. The two orbits cannot be the same because each fixed mark is the only mark on its circuit.

## 3. Differences between two returns

Use $s=.17$ in the lower chart and $s=.5$ in the upper. Let $\kappa=.251,.023$, respectively. For any pair of inputs write $(u,z)$ for the difference and $(u_+,z_+)$ for the returned difference. The matrix of averaged derivatives on the chord has the same bounds as in §2. Denote its entries again by $A,B,C,D$. In either chart
$$
 D+|C|/s<\kappa<A-s|B| .
$$
For a nonzero difference in the cone $|z|\le s|u|$, the returned horizontal difference has the sign of $u$ and magnitude at least $(A-s|B|)|u|$. The returned vertical difference has magnitude below $\kappa s|u|$. This preserves the cone strictly. Outside the cone,
$$
               |z_+|\le\kappa |z|.
$$
Only preservation of horizontal order is needed. The horizontal difference may shrink.

Every forward sequence staying in $\mathcal R$ converges to a fixed point. Apply the inequalities to successive points of the same sequence. If they ever coincide, the sequence is fixed thereafter. If a nonzero difference enters the cone, the abscissae subsequently move monotonically. Boundedness implies summability of their absolute increments, hence also of the vertical increments by the cone bound. If the difference never enters, the vertical increments shrink geometrically and dominate the horizontal increments in absolute value times $s$. In all cases the sequence converges, and continuity makes the limit fixed.

Two distinct points whose forward sequences stay in $\mathcal R$ and converge to $s_*$ cannot have a difference in the cone. Indeed, the stable eigenvalue at $s_*$ is smaller than the determinant, which is below the uniform lower bound for $A-s|B|$. Thus its eigendirection misses the cone. A left unstable eigenvector $\ell$ has kernel this stable line, so $|\ell d|\ge c\|d\|$ for some $c>0$ on the cone. For two inputs close enough to $s_*$ with difference $d$ in that cone, subtract the linearization at $s_*$ from their averaged derivative. If $\Lambda>1$ is the unstable eigenvalue, the resulting estimate is
$$
                 |\ell d_+|\ge (1+\Lambda)|\ell d|/2.
$$
Indeed one can make the error in the left projection at most $c(\Lambda-1)\|d\|/2$. A cone difference persists, stays nonzero and would force unbounded growth of this projection near $s_*$. This contradicts convergence. In particular every two sequences converging to $s_*$ within the rectangle have the vertical contraction asserted in §1.

## 4. The separating graph

For each fixed $v$, the set of $h$ staying in the rectangle at all forward returns is closed by continuity and the closed box constraints. It is an initial interval. If the larger of two abscissae stays, the smaller stays by the forward order of their cone difference, the lower bound $P>-.18$ and the vertical image bound.

The saddle mark has vertical coordinate of magnitude below $.00022$. Since $w+.00022<.006s$, comparison with the saddle mark is in the cone for $h\le0$ and for $h\ge.146$. In the first case the point stays below $s_*$ at all returns and cannot converge to it by §3, so it approaches $a_*$. In the second case staying would preclude either limit, so an exit occurs.

Let $\chi(v)$ be the largest abscissa staying at this ordinate. The point there must approach $s_*$. Otherwise it would enter an attracting neighborhood of $a_*$ in the interior. Every previous positive return lies strictly inside the rectangle, since equality at $P=.18$ forces an exit on the next step. By continuity a slightly larger initial abscissa would still reach that neighborhood within the rectangle. This contradicts maximality. It follows that $0<\chi(v)<.146$. Any smaller staying abscissa approaches $a_*$ by the comparison of two points with the same ordinate.

Here are details on the slopes. Denote the uniform derivative bounds by
$$
 a_0<A<a_1,\quad b_0<-B<b_1,\quad |C|<c_1,\quad d_0<D<d_1 .
$$
For a chord between distinct graph points put $m_0=\Delta h/\Delta v$ and let $m_1$ be the corresponding slope after the return. The averaged derivative is invertible because the determinant bounds hold for every matrix in the table. The image points are distinct graph points, and both slopes have magnitude below $1/s$ by §3. Therefore
$$
             m_0=\frac{-B+Dm_1}{A-Cm_1}>0
$$
by $b_0>d_1/s$ and $a_0>c_1/s$. If $L,U$ are the infimum and supremum of all graph chord slopes, then
$$
 L\ge \frac{b_0+d_0 L}{a_1+c_1 L},
 \qquad U\le \frac{b_1+d_1 U}{a_0-c_1 U}.
$$
For the lower bound use the increasing function $(b_0+d_0 x)/(a_1+c_1 x)$, whose derivative has positive numerator $a_1d_0-b_0c_1$ by the determinant margin. The upper function is also increasing. Thus
$$
 c_1L^2+(a_1-d_0)L-b_0\ge0,\qquad
 (a_0-d_1)U-c_1U^2-b_1\le0.
$$
Both polynomials increase on $[0,1/s]$. Evaluating the first at $3$ below and $.78$ above gives a negative value, and evaluating the second at $5.1$ below and $1.5$ above gives a positive value. These are the advertised strict slope bounds.

Finally the smooth local stable manifold of the hyperbolic saddle has tangent outside the horizontal cone near the saddle. Following a graph point to this local curve takes finitely many returns. At that iterate a horizontal tangent to the input is still in the cone, so the implicit function theorem gives a smooth graph near the starting point by pulling back the local curve. All intervening positive marks are interior. Points on this nearby graph approach $s_*$ in the rectangle and therefore agree with $\chi$, including one-sided restrictions at the endpoints.

## 5. What would suffice for the global classification

Fix one parameter in §1. Suppose **every** nonempty compact invariant set $\mathcal K$ in the positive octant disjoint from the equilibrium and $\mathcal A$ has at least one mark in $\mathcal R$ and no mark in $\mathcal E$. Invariance means that each trajectory stays in the set for every positive and negative time. Then every such $\mathcal K$ is $\mathcal S$.

Indeed every mark of $\mathcal K$ in the rectangle stays there, and cannot tend to $a_*$ because the set is closed and misses $\mathcal A$. It lies on the graph of $\chi$. Its successive vertical distances to the saddle mark are at most $2w\kappa^n$, and the horizontal distances are at most $2w\kappa^n/s$.

For any $b\in\mathcal K$ apply these facts to its alpha-limit. This is itself a nonempty compact invariant set satisfying the hypotheses. It contains $s_*$ by taking the limit of a sequence of returns. The actual orbit through $b$ has marks in $\mathcal R$ at arbitrarily early times, by transversality at the interior mark $s_*$. Iterate from each such visit to the last mark at or before the time of $b$. The number of steps tends to infinity because return times are uniformly bounded above and below by positive constants. These last marks tend to $s_*$ by the uniform estimate. The remaining time to $b$ is bounded. Taking a convergent subsequence of those times gives $b\in\mathcal S$. This proves the assertion, including exclusion of nonperiodic excursions and homoclinic loops.

By [forward confinement and local equilibrium stability](../right-recovery/ROBUSTNESS.md#1-confinement), the same hypotheses imply that every positive omega-limit is the equilibrium, $\mathcal A$ or $\mathcal S$, and that these are the only periodic or stationary possibilities. The two global hypotheses themselves require separate evidence. In particular the exit statement alone does not decide the final destination of an arbitrary departing orbit.

## 6. Interval verification

The [checker](bridge.cpp) uses the [exact flow and variational arithmetic](../periodic-fold/PROOF.md), [three-variable Taylor models](../first-loss/passage/CHECKS.md) and [section helpers](../right-recovery/section.hpp). Its first-return test follows the [witness charts](../witness-count/CHARTS.md), with a curved change of coordinates, a new signed time predictor and a new algebraic sign test.

**Coverage.** In each chart split $[-.18,.18]$ into six consecutive closed intervals of radius $.03$. Each uses the full vertical and parameter widths. The model variables $\xi,\zeta,\omega\in[-1,1]$ parametrize $h=h_c+.03\xi$, $v=w\zeta$, $t=t_c+t_r\omega$, with midpoint $t_c$ and radius $t_r$ of the indicated $t$ interval. The derivative directions for $h,v$ in state order $(x,H,y)$ initially are $(0,1,Y_h(h,t))$ and $(0,0,1)$. The parameter is fixed in these two variations.

**Time panels.** The initial time proposal $L$ in the source is a polynomial in $h,v,t$. For each input use $204$ positive panels of length $L/204$. These scalar lengths are held constant in the derivative slots, so the columns enclose fixed-time derivatives. Strict Picard inclusion on each panel gives a tube for the state and both derivative columns. Taylor terms through degree 21 are evaluated at the initial model, with the degree-22 remainder on the tube. The tubes have $-32<x<4,\ |H|<12,\ -30<y<0$, guaranteeing positive original states. Initial panels with $H<0$ have strictly decreasing $x$. Once this initial run ends, all panels exclude $x=-1,H\le0$ until a possible final descent. From the first such possible hit to the end all panels must have $H<0$.

**Final bracket.** Write $\mathcal F$ for the extended field including the two variational columns. A strict inclusion starting at time $L$ encloses the whole symmetric slab of radius $\epsilon=.002$, shorter than one panel. On it $H<0$ and $x'<0$. Choose the coefficients of a time correction polynomial $\tau_0$ from one approximate Newton step in $x$. These coefficients specify an exact proposed time. We do not assume that it is a Newton step or a root enclosure. After checking $|\tau_0|<\epsilon$, independently evaluate the flow at $L+\tau_0$ with degree 8 in this signed step and a degree-9 remainder on the certified slab. If $b$ is the slab lower bound on $-x'$ and $a$ bounds $|x(L+\tau_0)+1|$, check
$$
                  \sup|\tau_0|+a/b<\epsilon .
$$
The first marked crossing is on this descent within $a/b$ of the new time. Adding $[-a/b,a/b]\mathcal F$ on the slab encloses the state and columns there. Set the value $x=-1$ and retain the fixed-time derivatives. If $Z$ is a derivative column and $F_0$ the state velocity there, the section derivative is $Z-F_0 Z_x/(F_0)_x$. Its $H$ entry gives the derivative of $P$, and its $y$ entry minus $Y_h(P,t)$ times the $H$ entry gives the derivative of $V$.

**Signs.** All models have total degree at most four on the unit cube and a uniform error. The function trim evaluates the stored monomials by interval arithmetic on smaller input cells, adding the full stored error. Split the horizontal and parameter unit intervals into 64 equal closed pieces each. For each pair restrict the vertical input twice, starting with $Z=[-1,1]$ and replacing it by
$$
        Z\cap V(\xi,Z,\omega)/w .
$$
Every solution to $V=v$ persists in these restrictions. On each of the $12\cdot64^2=49152$ resulting cells require either a strictly negative upper bound on $G$ or a strictly signed bound on $J$ corresponding to the sign of $h$. Cells touching $h=0$ must certify $G<0$. The additional abscissa brackets use 64 subintervals on the parameter range of each assertion and the same two vertical restrictions. Face bounds use all ordinates. All comparisons are checked before decimal formatting.

## 7. Reproduction

From this directory, with Python 3.9 or newer, C++20, 64-bit long, signed 128-bit integers, GMP and GMPXX, run

~~~sh
python3 -I -B verify.py
~~~

Set CXX and GMP_PREFIX if needed. The [driver](verify.py) checks the parameter endpoints and scalar cone, slope and determinant inequalities as rationals. It verifies [six pinned inputs](inputs.sha256), builds in a temporary directory and requires byte agreement with the [interval transcript](bridge.txt). This is a computer-assisted mathematical argument. No Lean certificate, experimental interpretation or external peer review is claimed.
