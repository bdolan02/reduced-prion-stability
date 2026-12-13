# Passage below the fold

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematical research with OpenAI Codex (GPT-6)

Use the positive autonomous limiting equations of [Gabriel](https://doi.org/10.3934/mbe.2015.12.789) with [Taprooted's parameters and coordinates](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). Fix $\lambda=\mu=M_p=1$, $\delta=1/16384$, $\tau=1/8192$, $\omega=512$ and $p=0$. Write $m=1/128$, $\sigma=mt$, $x=\log(2W^{1/\gamma}Q)$, $y=\log(2Q)$ and $H=(\tau V-1)/m+me^x$. In scaled time $\sigma$ the field is
$$
 F=\left(\frac{H-me^x-K}{1+mK},\ 1-mH-(1-m^2)e^x,\ 128(e^{\gamma(x-y)}-1)\right),\qquad K=32768e^y.
$$
Use $r=6400\gamma$ and the marked section $x=-1,\ H<0$. This note uses the [fold proof](https://github.com/bdolan02/reduced-prion-stability/blob/d750b0317a883c956d8ae0bf24f4056f0b7e71f8/periodic-fold/PROOF.md) and [validated continuation](https://github.com/bdolan02/reduced-prion-stability/blob/d750b0317a883c956d8ae0bf24f4056f0b7e71f8/periodic-fold/CONTINUATION.md) by bdolan02. They give a graph of **fixed points** of the marked first return on
$$
 I=[-4.08,-4.02],\qquad y=Y(H),\quad r=R(H).
$$
Its minimum is $(H_f,r_f)$ with $-4.045<H_f<-4.044$, $5.3041<r_f<5.3042$. Write $\gamma_f=r_f/6400$.

## Result

Define $\ell(H)=-9.502495+.52(H+4.05)$, and extend $Y$ to either side of $I$ by lines of slope $.52$ through its endpoints. This extension serves only to measure the position of returns landing outside $I$. On the section put
$$
 v=y-Y(H),\qquad
 \mathcal B=\{(H,y)\mid H\in I,\ |v|\le .008\},\qquad
 z=H-H_f-4v-|v|,\qquad \Delta=r_f-r.
$$
The box contains the explicit parallelogram $H\in I,\ |y-\ell(H)|\le .00792$.

**Local drift.** For every $0<r\le r_f$ and every point in $\mathcal B$, the next marked intersection exists after a scaled time in $(12,15)$. Write a subscript $+$ for that intersection. Then
$$
 \boxed{\quad z_+-z\ \ge\ .25|v|+.04\Delta+.03(H-H_f)^2
       \ \ge\ .025(\Delta+z^2).\quad} \tag{1}
$$

* Below the fold, every orbit starting in $\mathcal B$ exits in fewer than $130/\sqrt\Delta$ returns. In particular, a periodic orbit of **any** return period with a marked intersection cannot have all its marked intersections here. At $r=r_f$, the fold point is the only complete two-sided return orbit staying in the box.
* For $0<r\le5.2$, including $\gamma=1/1280$, the next marked intersection already has $v_+<-.008$. At $r=5$ the stronger bound $v_+<-.03192$ holds.
* If $0<\Delta\le .02$ and the initial $z\ge-.015$, the first exit satisfies $-4.02<H_+<-3.995$ and $|y_+-\ell(H_+)|<.006$. Thus even with very long delays there is a fixed outgoing region to test in a global return argument.
* For $0<\Delta\le10^{-4}$, start anywhere in $-.015\le z\le-.014$, $|v|\le.0013$. Write $N$ for the first index with $z_N\ge.015$. All intersections through this index are in $\mathcal B$. As $\Delta\downarrow0$,
$$
 \sqrt{\Delta}\,N\ \longrightarrow\ C_*,\qquad
 14.4778<C_*<14.4779.
$$
The limit is uniform for these starting points. Multiplying by the fold period in original time gives the corresponding limit for elapsed original time times $\sqrt{\Delta}$.

**Scope.** A trajectory may exit and re-enter. Neither a global section for all possible invariant sets nor $\gamma_*=\gamma_f$ follows. All statements concern the reduced ODE. They rely on the earlier computer-assisted graph result and the additional reproducible interval enclosures below.

## 1. Bounds on the graph

Use $G(q)=Z(L)-Z(0)$ for $Z=(x,H,y)$, $q=(H_0,y_0,L,r)$ and $Z(0)=(-1,H_0,y_0)$. Denote the columns of $G'$ by $a,b,c,d$. Put $D=\det[a,b,c]$, $B_0=\det[b,c,d]$ and $J=\det (G,D)'$. Here $H$ on the section means $H_0$.

The three central graph rows give the following enclosures in [the checker output](passage.txt). The [verification note](CHECKS.md) describes the arithmetic.
$$
 |Y-\ell|<.00008,\quad 5.30<R<5.306,\quad
 -.96<B_0<-.91,\quad 1.41<J<3.13,\quad .509<Y'<.531.
$$
For the last estimate use $Y'=-\det[a,c,d]/B_0$, subtracting $.52$ before taking the final interval quotient. The bounds on $Y-\ell$ continue outside $I$. Every secant slope of the extension belongs to $[.509,.531]$.

Along the graph, Cramer's rule and replacement of the first column of $(G,D)'$ by its product with the graph tangent give $R'=-D/B_0$, $D'=-J/B_0$. Since $D(H_f)=0$, integration twice gives
$$
 .75(H-H_f)^2\le R(H)-r_f\le 1.9(H-H_f)^2. \tag{2}
$$
Indeed the two constants may be taken as $1.41/(2\cdot.96^2)$ and $3.13/(2\cdot.91^2)$ before weakening outwards. No second derivative bound away from the fold is assumed.

## 2. Finite differences off the graph

Write $(P,Q)$ for the returned $(H_+,y_+)$ as functions of $(H,y,r)$. The use of $Q$ here is local to the map. The verified first return covers $H\in I$, $|y-\ell(H)|\le.0081$ and $0\le r\le5.31$. The lower endpoint $r=0$ is used only in the scaled field.

For $5\le r\le r_f$ compare the initial point with $(H,Y(H),R(H))$ in two pieces.

1. Vary $y$ from $Y(H)$ to $Y(H)+v$ at $r=R(H)$.
2. Keep this new $y$ fixed and decrease $r$ from $R(H)$ by $d_0=R(H)-r\ge0$.

The full path is covered since $.008+.00008<.0081$. Choose $k$ to be the secant slope of $Y$ between $H$ and $H_+$, using $Y'(H)$ if equal and $H$ is interior to $I$, and $.52$ if equal at an endpoint. Define the following averages with this same $k$ held fixed.
$$
 A=\langle P_y\rangle_1,\quad C=\langle Q_y-kP_y\rangle_1,
 \qquad B=\langle-P_r\rangle_2,\quad E=\langle-Q_r+kP_r\rangle_2 .
$$
For zero length take the integrand at the endpoint. The fixed point on the graph gives the **exact** relations
$$
 H_+-H=Av+Bd_0,\qquad v_+=Cv+Ed_0. \tag{3}
$$
Thus the full nonlinear errors are retained in bounded coefficients. The checker verifies the following inequalities on the integrands for every such $k$, so they pass to the averages.

| Quantity | Bound | Parameter range needed |
|---|---:|---|
| $C$ | $(.13,.31)$ | $[5.25,5.31]$ |
| $A-3C$ | $(-4,-3.30)$ | $[5.25,5.31]$ |
| $A-5C$ | $(-4.60,-3.30)$ | $[5.25,5.31]$ |
| $E$ | $(-.14,-.11)$ | $[5,5.31]$ |
| $B-3E$, $B-5E$ | $>.04$ | $[5,5.31]$ |
| $A$, $B$, $B-3E$ | $(-3.1,-2.8)$, $(-.30,-.26)$, $(.04,.14)$ | $[5.25,5.31]$ |

The first segment always lies in the top interval. The final row is used when the second segment does too.

Now $z=\min_{s=3,5}(H-H_f-sv)$. For either output branch its displacement from the input $z$ is
$$
 (A-sC+s_{\rm in})v+(B-sE)d_0,\qquad
 s_{\rm in}=5\text{ if }v\ge0,\quad s_{\rm in}=3\text{ if }v<0.
$$
The first term is at least $.30|v|$ and the second is at least $.04d_0$. This proves the first inequality in (1) for $r\ge5$ by (2).

For $r\le5$ put $t=y-\ell(H)$, $t_+=y_+-\ell(H_+)$. Direct enclosures prove
$$
 t_+<-.032,\qquad H_+-H-3(t_+-t)>.04(5.306-r)+.00248.
$$
Hence $v_+<-.03192$, and the output branch has $s=3$. The input $z$ is at most $H-H_f-3v$. Replacing both $t$ values by $v$ costs at most $6\cdot.00008=.00048$. The remaining $.002$ covers $.25|v|$. Since $R(H)<5.306$, the same conclusion follows.

Finally $z^2\le1.2(H-H_f)^2+6(5v)^2$ by the elementary weighted square inequality. Since $|v|\le.008$, multiplication by $.025$ proves the second inequality in (1).

## 3. Exit and recurrence

For $5\le r\le5.2$, (3) gives $v_+\le.31\cdot.008-.11\cdot.10<-.008$. The smaller parameters were handled directly. For $5.2<r<r_f$ put $q=\Delta+z^2$. In $\mathcal B$, $|z|<.076$, so $\sqrt q<.56$. Each step covers at least $[z,z+.025q]$. Its integral of $dx/(\Delta+x^2)$ is at least $.025/(1+.025\cdot.56)^2$ by the triangle inequality for $(\sqrt\Delta,x)$. These intervals have disjoint interiors. The integral over the whole real line is $\pi/\sqrt\Delta$, giving the stated exit bound including the exit step. The one-step case satisfies the bound as well.

When $0<\Delta\le.02$, (2) gives $d_0\le.02+1.9\cdot.036^2<.0225$. Therefore $|v_+|\le.31\cdot.008+.14\cdot.0225<.0057$. By monotonicity, $z_+\ge-.015$ throughout the specified passage. For $v_+\ge0$ we have $H_+\ge H_f+z_+$, and for $v_+<0$ the lower bound loses at most $3\cdot.0057$. Both give $H_+>-4.08$. Exit thus requires $H_+>-4.02$. Since $B<0$, (3) gives $H_+\le-4.02+3.1\cdot.008<-3.995$. The affine ordinate estimate follows.

At $\Delta=0$, the sum of (1) on either tail of a full orbit in the compact box forces $v\to0$ and $H\to H_f$ on both tails. The nondecreasing $z$ then has both limits zero, so (1) forces the fold point at every time.

For a flow version, take the union of the trajectories from $\mathcal B$ for $0\le\sigma<T(H,y,r)$, with $T$ the next marked time. Its marked section is exactly $\mathcal B$. A forward trajectory staying in this union must have infinitely many successive intersections in the box, which (1) excludes below the fold. For $r$ close to $r_f$ these unions contain a common open neighborhood of the fold orbit. Indeed each nonsection point on that orbit has a transverse previous crossing in the interior of $\mathcal B$ and lies strictly between successive crossings. These facts persist locally in state and parameter by the flow and transversality. At the section itself use the two adjacent arcs, with the current crossing included on the outgoing side. Both the previous and current crossings lie in the interior at the fold. Compactness gives a common neighborhood. This local argument makes no assertion about trajectories that leave the union.

## 4. The slow passage and its leading constant

We show that a strip of positive area enters a region where the transverse distance is at most half $\Delta+z^2$. Start with
$$
 0<\Delta\le10^{-4},\qquad -.015\le z\le-.014,\qquad |v|\le.0013.
$$
For estimates during the passage assume the current point lies in $\mathcal B$ and $|z|\le.015$, put $q=\Delta+z^2\le.000325$, and suppose $|v|\le c q$. Then $|H-H_f|\le |z|+5c q$. By (2),
$$
 d_0\le L(c)q,\qquad
 L(c)=1.9+19\cdot.015c+47.5\cdot.000325c^2 .
$$
Both path segments lie in $[5.25,5.31]$. Using output branch $s=3$ for an upper bound on the minimum defining $z_+$ gives
$$
 .025q\le z_+-z\le 1.7|v|+.14d_0\le M(c)q,\quad
 M(c)=1.7c+.14L(c),\qquad
 |v_+|\le(.31c+.14L(c))q.
$$
The factor $1.7$ uses $A-3C+5<1.7$ for $v\ge0$ and $A-3C+3>-1$ for $v<0$. By the triangle inequality for $(\sqrt\Delta,z)$ we obtain
$$
 \frac{|v_+|}{\Delta+z_+^2}\le
 \frac{.31c+.14L(c)}{(1-.0181M(c))^2}
$$
whenever the factor before squaring is positive, since $\sqrt q<.0181$.

Initially $|v|\le7q$. The [checker](passage.cpp) verifies that the displayed ratio bound maps each level strictly below the next one in
$$
 7,\ 5,\ 3.1,\ 1.8,\ 1.1,\ .75,\ .57,\ .5,\ .5.
$$
The sum of $.000325M(c)$ over the first seven input levels is less than $.012$. Thus $z$ stays in $[-.015,-.002]$ for the first seven steps. All these points satisfy $|v|\le7\cdot.000325$ and $H_f-.015-5\cdot7\cdot.000325\le H\le H_f+5\cdot7\cdot.000325$, inside $\mathcal B$. These estimates justify induction from the initial strip.

Thereafter $|v|\le q/2$ persists while $|z|\le.015$. We have $M(.5)<1.14$ and $(1-.0181M(.5))^2>.95$. The terminal overshoot beyond $.015$ is at most $1.14\cdot.000325$, and even this last point lies in $\mathcal B$ by $|H-H_f|\le|z|+2.5(\Delta+z^2)$. The lower increment gives a finite passage. Each step after the seventh has integral of $dx/(\Delta+x^2)$ at most $1.14/.95$, using the lower bound on the denominator throughout the step. Consequently
$$
 \frac{.95}{1.14\sqrt\Delta}
 \left(\arctan\!\frac{.002}{\sqrt\Delta}+\arctan\!\frac{.015}{\sqrt\Delta}\right)
 \ \le\ N\ <\ \frac{130}{\sqrt\Delta}.
$$

For a sharper limit, use a subscript $f$ on (3) for the derivatives at the fold with $k=Y'(H_f)$. The initial coordinate change $(H,y)\mapsto (H,v)$ puts the derivative at fixed $r_f$ into the form
$$
 \begin{pmatrix}1&A_f\\0&C_f\end{pmatrix}.
$$
The first column follows by differentiating the graph identity and using $R'(H_f)=0$. Thus $C_f=\lambda_s$ is the other transverse multiplier. Put
$$
 s_*=\frac{-A_f}{1-C_f},\qquad
 X=H-H_f-s_*v,\qquad
 \beta=B_f-s_*E_f,\qquad
 \kappa=\frac{R''(H_f)}2=\frac{J_f}{2B_{0,f}^2}.
$$
The last formula follows by differentiating $R'=-D/B_0$ at the fold. The bounds for $A-3C$ and $A-5C$ give $3<s_*<5$. To evaluate $\beta$, eliminate the time column of $B_{0,f}=\det[b,c,d]_f$ using $c_x=F_x<0$ (the first component of $F$). The two remaining columns in the $(H,v)$ rows of the return residual are $(A_f,C_f-1)$ and $(-B_f,-E_f)$. Expansion along the time column gives
$$
 B_{0,f}=c_x(1-C_f)\beta .
$$
The [point enclosures](https://github.com/bdolan02/reduced-prion-stability/blob/d750b0317a883c956d8ae0bf24f4056f0b7e71f8/periodic-fold/point.txt) give $.18961<\beta<.18963$ and $1.3095<\kappa<1.3096$.

In the region $|v|\le q/2$ we have $0\le X-z\le2|v|\le q$ by the minimum defining $z$. Smoothness of the first return and of the graph near the fold implies that the averaged coefficients in (3) converge to their fold values as $(z,\Delta)\to(0,0)$, uniformly for $|v|\le q/2$. The coefficient of $v$ in $X_+-X$ vanishes at the fold. Since $H-H_f=X+O(q)$, Taylor expansion of $R$ now gives
$$
 X_+-X=\beta(\Delta+\kappa X^2)+o(q).
$$
Here $\Delta+\kappa X^2$ is comparable to $q$. The change of $\Delta+\kappa x^2$ along such a step is $O(q^{3/2})$. Integration, or the mean value theorem, therefore gives
$$
 \arctan(\sqrt{\kappa/\Delta}\,X_+)-
 \arctan(\sqrt{\kappa/\Delta}\,X)
 =\sqrt{\kappa\Delta}\,(\beta+o(1)).
$$

To sum rigorously, fix $0<\eta<.001$ and take $\Delta<\eta^2$. There are $O_\eta(1)$ steps starting outside $[-\eta,\eta]$ in $z$, by (1). The first step entering this interval occurs after step seven and has endpoint $z\le-.965\eta$, since at the preceding negative point the increment is at most $2.28z^2\le.0342|z|$. Hence $X\le-.965\eta+2\eta^2$ at entry. At the first $z\ge\eta$ we have $X\ge\eta$. The sum of the arctangent changes over this middle portion tends to $\pi$ for fixed $\eta$. The uniform error in the individual normalized changes tends to zero as $\eta\downarrow0$ with $\Delta<\eta^2$. Taking these limits in order proves
$$
 C_*=\lim_{\Delta\downarrow0}\sqrt\Delta\,N
 =\frac{\pi}{\beta\sqrt\kappa}
 =\pi |c_x|(1-\lambda_s)\sqrt{\frac2{J_f}} .
$$
The [arithmetic check](passage.cpp) bounds its square in $(14.4778^2,14.4779^2)$. The scaled return time is continuous at the fold and bounded above by $15$ elsewhere in the passage. The same split into middle and outer portions gives the asserted original-time limit, with factor $128L_f$.

At $\Delta=0$ the same region on the negative side gives a one-sided approach law. If $-.015\le z_0<0$ and $|v_0|\le z_0^2/2$, the estimate $z_+\le z+1.14z^2<0$ prevents crossing. Monotonicity and (1) give $z_n\to0$. The expansion for $X$ then implies $-n z_n\to1/(\beta\kappa)$ by subtracting successive reciprocals, using $X_n/z_n\to1$.
