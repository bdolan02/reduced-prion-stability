# The two folds lie on one curve

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

For [Gabriel's autonomous reduced equations](https://doi.org/10.3934/mbe.2015.12.789), the two previously certified folds are part of **one connected family of periodic orbits**. The incidence exponent at the fold first rises, reaches a unique maximum, then falls. It has already started falling at the earlier endpoint $\gamma=1/640$. Continuing in the same direction reaches a second fold at $p=0$.

![The fold curve and a magnification showing the two crossings at the earlier incidence level](folds.svg)

The plot uses [the certified polynomial centers](curve.txt), their [continuation](descending.txt) and the [point enclosures](anchors.out). It illustrates the proof. See the [reproduction instructions](VERIFICATION.md).

## Theorem

Choose the rates of [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453),

$$
 \lambda=\mu=M_p=1,\qquad \delta=1/16384,\qquad
 \tau=1/8192,\qquad \omega=512.
$$

Here $R_0=\lambda\tau/(\delta\mu)=2$ and $\delta<\mu$, so these parameters meet the [admissibility condition](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/40df138ebc9826807c54e5fa3d291dab0bddc7f5/Statements/prion-general-incidence-global-stability.lean). Vary $\gamma>0$ and $p\ge0$. There is a smooth curve of positive periodic orbits parametrized by $\gamma_-\le\gamma\le\gamma_+$, with $p=p_f(\gamma)$. Each member is a nondegenerate fold for variation in $p$ at fixed $\gamma$. For $p$ just below the curve there is locally one attracting and one saddle cycle. For $p$ just above there are none locally. At $p=0$ the two-sided description uses a smooth extension of the equations. Only nonnegative $p$ belong to the stated parameter region.

The following values are rounded. Strict enclosures follow below.

| Point on this curve | $\gamma$ | $p$ | Least period |
|---|---:|---:|---:|
| Earlier first loss at $p=0$ | 0.000828765891438 | 0 | 1547.9617 |
| First crossing of the earlier incidence level | 0.001534994405949 | 0.007064756608281 | 1739.6453 |
| Unique maximum | 0.001548767387720 | 0.007068506363499 | 1743.0155 |
| Earlier fold at $\gamma=1/640$ | 0.0015625 | 0.007064756608281 | 1746.3751 |
| Second zero of $p_f$ | 0.002130445601290 | 0 | 1888.1438 |

In the earlier notation $\gamma_-=\gamma_f$ and $p_f(1/640)=p_c$. Write $\gamma_m$ for the location of the maximum and $p_m=p_f(\gamma_m)$. Then $p_f'>0$ to its left, $p_f'<0$ to its right and $p_f''(\gamma_m)<0$. The least period is strictly increasing over the entire arc. The two transverse multipliers at a fold are $1$ and a number strictly between $0$ and $1$.

**Inside the fold curve**, the [solution surface](surface/README.md) is a disk. For each fixed $0\le p<p_m$ its section is a closed loop. An attracting cycle and a saddle cycle join at the two folds. The attracting cycle has the [longer least period](QUANTITATIVE.md). For example, both cycles coexist with the locally attracting equilibrium throughout the closed rectangle $0.001\le\gamma\le0.002$, $0\le p\le0.002$. The [period range and loop diagram](periods/README.md) show that the shortest and longest cycles in the disk are unique up to time shift. Both occur at $p=0$, at different $\gamma$ values strictly between the two folds. The count of two is exact within the disk. The [boundary argument](BOUNDARY.md) distinguishes the last failure on a parameter line from the last fold on this component.

The [persistence proof](ROBUSTNESS.md) shows which features survive small changes of the fixed parameters. The [first 48 segments](curve.out) alone connect the earlier [$p=0$ fold](../periodic-fold/PROOF.md) and [incidence fold](../fold-threshold/incidence/README.md). The [37 additional segments](descending.out) extend the curve to $\gamma_+$. A [fixed-power corollary](POWER.md) locates the unique maximum of $p/\gamma$ near $4.75376736$ and gives both fold crossings for each integer power from one to four. Neither a global enumeration of periodic orbits nor global attraction beyond this family follows from these arguments.

### Point enclosures

The following bounds are strict. The original [lower endpoint](../periodic-fold/seeds/fold.txt) and the new [right endpoint](right.out) satisfy

$$
\begin{aligned}
0.000828765891437608503154&<\gamma_-<0.000828765891437608503155,\\
0.002130445601290245481065&<\gamma_+<0.002130445601290245481067 .
\end{aligned}
$$

With $p_0=p_f(1/640)$ and $\gamma_a<\gamma_m$ the other point where $p_f(\gamma_a)=p_0$, the [joint point checks](anchors.out) give

$$
\begin{aligned}
0.007064756608281289420875&<p_0<0.007064756608281289420876,\\
0.001534994405949383373158&<\gamma_a<0.001534994405949383373160,\\
0.001548767387720402904747&<\gamma_m<0.001548767387720402904748,\\
0.007068506363498599397623&<p_m<0.007068506363498599397624,\\
0.000003749755217309976748&<p_m-p_0<0.000003749755217309976749.
\end{aligned}
$$

The check at $\gamma_a$ is uniform over the enclosure of the actual $p_0$. Using a rounded value in place of that unknown would not establish equality of levels.

## 1. The marked equations

Use $k=1/\gamma$, $f(I)=\tau/(1+512 I)$ and $I=W^{kp}Q$. The autonomous equations at these rates are

$$
 \dot V=1-\delta V-f(I)VW^kQ,\qquad
 \dot W=\gamma W(f(I)V-W),\qquad
 \dot Q=Q(W-1).
$$

Extend the earlier [shooting coordinates](../periodic-fold/PROOF.md) to both free parameters. Put

$$
\begin{gathered}
 m=1/128,\quad \sigma=mt,\quad r=6400\gamma,\quad s=640p,\\
 x=\log(2W^kQ),\quad y=\log(2Q),\quad H=(\tau V-1)/m+m e^x,\\
 E=e^x,\qquad W=e^{r(x-y)/6400},\qquad K=32768e^{y+s(x-y)/640}.
\end{gathered}
$$

Then $Q=e^y/2$, $\tau V=1+mH-m^2E$ and $512I=mK$. Differentiating $x$ in the original time cancels $W$. Adding the derivative of $mE$ to that of $(\tau V-1)/m$ cancels the incidence term in the $H$ equation. The resulting field in $\sigma$ is

$$
 x'=\frac{H-mE-K}{1+mK},\qquad H'=1-mH-(1-m^2)E,\qquad y'=128(W-1).
$$

These are invertible state coordinates wherever $1+mH-m^2 E>0$ and $r>0$. The same formulas transform solutions back. In the auxiliary calculation $s$ can be negative. The denominator stays positive for all real $s$.

Write $z=(x,H,y)$ and start at $z_0=(-1,H_0,y_0)$, with $H_0<0$. For $L>0$ set

$$
 G(H_0,y_0,L,s,r)=z(L)-z_0,\qquad
 (a,b,c,d,e)=(G_H,G_y,G_L,G_s,G_r).
$$

Here and below $H,y$ as subscripts on a shooting map mean initial coordinates. In particular $c$ equals the final field, and $a,b$ include the derivatives of the subtracted starting state. Define

$$
 D=\det[a,b,c],\quad B_s=\det[b,c,d],\quad B_r=\det[b,c,e],
 \quad R=(G,D),\quad J=\det R_{(H,y,L,s)}.
$$

The [arithmetic proof](ARITHMETIC.md) verifies that every shot used lies in $-32<x<4$, $|H|<12$, $-30<y<0$ throughout. This gives $1+mH-m^2E>0$. Each closed shot has exactly one mark $x=-1,H<0$ per circuit. Thus its original least period is $128L$. The strictly negative crossing speed rules out a constant trajectory. Periodic extension gives a solution for all real time.

## 2. Detecting and orienting a fold

On $G=0$ with $B_s>0$ solve for $y_0,L,s$ in terms of $H_0,r$, writing $s=S(H_0,r)$. Cramer's rule gives $S_H=-D/B_s$ and $S_r=-B_r/B_s$. In the determinant $J$, replace the first column by the derivative along this graph at fixed $r$. Its first three entries are zero, so the derivative of $D$ along the graph is $-J/B_s$. At a zero of $D$,

$$
 S_{HH}=J/B_s^2.
$$

The verified sign $J<0$ makes this a nondegenerate maximum of $S$ at fixed $r$. In particular $[a,b,c]$ has rank two, $d$ is transverse to its image, and the second derivative along its kernel has nonzero normal component. For the last statement differentiate $G=0$ twice along the graph and apply $\ell(w)=\det[b,c,w]$. These tests are invariant under eliminating $L$ by the transverse section equation. Hence the ordinary two-dimensional return map has a quadratic fixed-point fold for the parameter $s$.

Indeed let $P$ be the derivative of first return in the marked section. The return-time adjustment sends each time-$L$ initial-data column $u$ to $u-c u_x/c_x$ and keeps the last two components. With $u=z_{H_0}(L)$, $v=z_{y_0}(L)$ this gives

$$
 \det P=\det[u,v,c]/c_x,\qquad
 \chi(1)=\det(I-P)=D/c_x,\qquad \chi(t)=\det(tI-P).
$$

The checks give $c_x<0$ and $0<\det P<1$. At the fold the unit multiplier is simple. For nearby roots on the smaller-$H_0$ side $D<0$, so $\chi(1)>0$. The multiplier near one moves below one and the other remains inside the unit circle. The cycle attracts. On the larger-$H_0$ side $D>0$ and $\chi(1)<0$, giving a saddle. These local statements hold uniformly for sufficiently small changes in height along the compact fold arc by the implicit function theorem and compactness. The equilibrium remains locally exponentially stable throughout, as shown below.

## 3. Continuation, joins and uniqueness in the verified neighborhoods

Fix $r$ and let $q=(H_0,y_0,L,s)$. The data prescribe a degree-six predictor $\bar q$ in the affine coordinate on each closed $r$ interval. On the first 48 intervals the free cube has radius $8\cdot10^{-11}$. On the next 37 it has radius $4\cdot10^{-10}$. The [interval program](curve.cpp) proves the following for every parameter in the segment.

* For every mean derivative $A$ of $R$ on a chord of the free cube, $\det A<0$ and $\|A^{-1}R(\bar q,r)\|_\infty$ is strictly below the radius.
* Throughout the cube, $-3<J<-1$ and $0.3<B_s<0.8$. At the resulting fold the speed and multiplier tests of §2 hold. The derivatives along the fold satisfy $-0.6<H_0'(r)<-0.15$ and $0.27<L'(r)<0.46$.

Here is the existence argument, also used in [the surface calculation](surface/README.md). For $0\le t\le1$ solve $R(q,r)=tR(\bar q,r)$. At $t=1$ there is a solution at the center. For any solution, integrating the derivative on the chord from the center gives $q-\bar q=(t-1)A^{-1}R(\bar q,r)$. This excludes a boundary solution, even at $t=0$. The set of solvable $t$ is closed by compactness and relatively open by the implicit function theorem. Existence follows. Any two solutions for the same $t$ coincide by invertibility of their mean derivative. This argument uses bounds for the mean matrices themselves. Pointwise invertibility alone would not suffice.

The same theorem and strict inclusion give local smooth dependence on $r$. At the 84 internal faces the predictors agree as exact rational vectors. At $r=10$ the smaller cube lies in the larger one. Everywhere else the cubes agree. The roots must coincide at each join, so the local graphs agree there and in neighborhoods by local uniqueness. The [rational face checks](joins.py) also place the full two previous endpoint boxes, including uncertainty in the first $r$, inside the free cubes. The new [point checks](anchors.cpp) independently certify zeros in smaller boxes in the same neighborhoods. This identifies the two earlier folds without equating decimal approximations.

## 4. The projected maximum

Along the fold write $s_f(r)=640p_f(r/6400)$. Since $S_H=0$ there,

$$
 s_f'=-B_r/B_s.
$$

For a curvature test using only second derivatives, put $\ell(w)=\det[b,c,w]$, and write $C(U,V)=\ell(G''[U,V])$. The vectors in five-dimensional shooting space below are ordered as $(H_0,y_0,L,s,r)$. They are $B_s$ times the lifts to $G=0$ of the two directions $(1,0)$ and $(-1/5,1)$ in $(H_0,r)$, evaluated at $D=0$. With $t=e-a/5$ they are

$$
\begin{aligned}
 U&=(B_s,-\det[a,c,d],-\det[b,a,d],0,0),\\
 V&=(-B_s/5,-\det[t,c,d],-\det[b,t,d],-B_r,B_s).
\end{aligned}
$$

Indeed the first derivatives of $G$ annihilate these two vectors by Cramer's rule. Differentiating $G=0$ twice on the graph shows that the Hessian of $S$ in this sheared basis is $-C/B_s^3$ on these lifts. Since $S_{HH}<0$, $C(U,U)>0$. Differentiating $S_H(H_f(r),r)=0$ eliminates $H_f'$, giving the Schur complement

$$
 s_f''=-\frac{C(V,V)-C(U,V)^2/C(U,U)}{B_s^3}.
$$

The shear keeps the interval error small. It does not affect the complement. For $H_0',L'$ the verifier instead solves $R_q q'=-R_r$ by minors.

The first 48 rows give $s_f'>0$ through $r=9.90$, $-0.70<s_f''<-0.57$ from $9.80$ to $10$, and $s_f'<0$ from $9.95$ to $10$. Thus there is exactly one critical point. The next 37 rows give $s_f'<0$ up to $13.7$. The [peak check](peak.txt) imposes $B_r=0$ together with $R=0$ in a five-variable cube. The [second crossing](other.txt) imposes the earlier height in place of $B_r=0$. The [right endpoint](right.txt) imposes $s=0$. The [inclusion checks](extended.out) put all three boxes on the unique curve. Consequently $s_f\ge0$ exactly between its two zeros on this verified interval.

Where $s_f'\ne0$, $B_r\ne0$ and variation in $r$ also unfolds a quadratic fold. At the maximum the tangent horizontal slice is special. The Hessian of $S$ is negative definite because $S_{HH}<0$ and the above Schur complement is negative. This is a Morse maximum on the solution surface. The fixed-$r$ fold in $s$ is still nondegenerate.

## 5. Coexistence and limits

The equilibrium is $(V_*,1,Q_*)=(4202496/257,1,1/514)$. For $a_0=\delta/\mu$, $b_0=Q_*/V_*$ and $\beta=512Q_* /(1+512Q_*)$, the normalized variables $V/V_*,W^{1/\gamma}Q/Q_*,Q/Q_*$ have linearization at $(1,1,1)$

$$
 \begin{pmatrix}
 -a_0-b_0 &-b_0(1-p\beta)&b_0\beta(1-p)\\
 1&-p\beta&-\beta(1-p)\\
 0&\gamma&-\gamma
 \end{pmatrix}.
$$

The characteristic coefficients after the leading one are $a_0+b_0+\gamma+p\beta$, $(a_0+b_0)\gamma+a_0p\beta+b_0+\beta\gamma$, and $\gamma(a_0\beta+b_0)$. All are positive and the product of the first two strictly exceeds the third, giving local exponential stability. Thus the oscillations found here coexist with a stable equilibrium. Every nonconstant periodic orbit rules out global attraction by recurrence of at least two different states.

The [earlier first-loss proof](../fold-threshold/THEOREM.md) supplies a global conclusion below $\gamma_-$ at $p=0$. This continuation does not establish restoration of global attraction above $\gamma_+$ or beyond $p_m$. The conclusion concerns the autonomous ODE. It gives no experimental result, clinical prediction or statement about the full evolution equation.

The model and original stability questions are due to [Pierre Gabriel](https://arxiv.org/abs/1406.1807). [Taprooted](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) provided the earlier periodic counterexample, fixed example and scaled coordinates. We also credit [147as001's numerical return work](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453#issuecomment-7670454282). Our contribution is the certified two-parameter continuation, the component and its geometry, the supporting calculations and the deductions about the boundary of global attraction. The original disjunction already has a periodic witness. These are computer-assisted arguments with AI-assisted review. No new Lean proof or peer review is claimed.
