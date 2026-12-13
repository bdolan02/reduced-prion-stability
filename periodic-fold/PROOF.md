# Two cycles and a fold in the reduced model

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematics with OpenAI Codex (GPT-6)

Use the positive autonomous limiting ODE of [Pierre Gabriel](https://arxiv.org/abs/1406.1807) at the parameters of [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453), varying only $\gamma$.

$$
 \lambda=\mu=M_p=1,\quad \delta=1/16384,\quad \tau=1/8192,\quad
 \omega=512,\quad p=0,\quad \gamma>0.
$$

**Theorem.** At each of $\gamma=1/800$ and $1/640$ there are at least two positive periodic orbits, one attracting and one of saddle type. There is also a nondegenerate local fold of positive periodic orbits at a value $\gamma_f$ satisfying
$$
 0.000828765891437608503154 < \gamma_f < 0.000828765891437608503155.
$$
Two nearby cycles, one attracting and one of saddle type, exist just above $\gamma_f$. The fold cycle itself suffices to give $\gamma_*\le\gamma_f$ for the [first failure of global attraction](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/witness-line/TRANSITION.md). The positive equilibrium remains locally asymptotically stable throughout.

| Parameter | Type | Least period in original time, within $10^{-8}$ | Seed |
|---|---|---:|---|
| $1/640$ | attracting | 1839.867154668 | [start](seeds/start.txt) |
| $1/640$ | saddle | 1587.244755240 | [return](seeds/return.txt) |
| $1/800$ | attracting | 1762.156989517 | [stable](seeds/stable.txt) |
| $1/800$ | saddle | 1509.153094880 | [saddle](seeds/saddle.txt) |
| $\gamma_f$ | fold | 1547.961741635 | [fold](seeds/fold.txt) |

These are computer-assisted proofs. The [first verifier](verify.cpp) uses real Taylor remainders. A [separate implementation](DISK.md) uses complex-time disks. See [verification](VERIFICATION.md) for instructions. The proof here concerns local statements at the listed parameters. The [continuation proof](CONTINUATION.md) connects the solutions between parameter values. There is no assertion of a global count of cycles or of $\gamma_*=\gamma_f$.

Taprooted [first exhibited the periodic example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/386#issuecomment-7657971705) at $1/640$ and supplied the scaled coordinates. [147as001](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453#issuecomment-7670454282) reported a numerical section, return time and stability estimates. We credit that prior work. We compute the returns in the table, test for a second orbit, and solve a four-variable singularity problem. An [exact chart inclusion](ROW00.md) identifies the attracting solution at $1/640$ with the earlier uniform-tube solution. The equilibrium calculation is in [STABILITY.md](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/witness-line/STABILITY.md).

## 1. Shooting equations

Use $m=1/128$, $\sigma=mt$, $x=\log(2W^{1/\gamma}Q)$, $H=(\tau V-1)/m+m e^x$, $y=\log(2Q)$. Thus $Q=e^y/2$, $W=e^{\gamma(x-y)}$, $V=(1+mH-m^2 e^x)/\tau$. With $E=e^x$, $K=32768e^y$ and $z=(x,H,y)$ the scaled equation is
$$
 z'=F(z,\gamma)=\left((H-mE-K)/(1+mK),\ 1-mH-(1-m^2)E,\ 128(W-1)\right).
$$
This follows from $\dot x=\tau V/(1+512Q)-1$, $512Q=mK$ and cancellation of the incidence terms in $H'$.

Let $q=(H_0,y_0,L,r)$, $r=6400\gamma$, and start at $z_0=(-1,H_0,y_0)$. We integrate for a **fixed** scaled time $L$ and put
$$
 G(q)=z(L)-z_0,\qquad
 (a,b,c,d)=(G_{H_0},G_{y_0},G_L,G_r),\qquad D=\det[a,b,c].
$$
For the four regular cycles keep $r$ fixed and solve $G=0$. For the fold solve $R=(G,D)=0$ with all four variables free. Use the four finite decimals of each seed, in the order of $q$, as exact centers. All free coordinates have radius $\rho=10^{-22}$. A zero in the box gives a genuine positive periodic orbit by Section 2. Its period is $128L$.

## 2. Validated flow

[interval.hpp](interval.hpp) uses closed intervals with integer endpoints scaled by $2^{-224}$. Operations round lower bounds down and upper bounds up. Reciprocals exclude zero. Exponentials use monotonicity on the argument interval. At either endpoint $v$, check $|v|\le32$, evaluate through degree 60 at $v/64$, add a symmetric unit of rounding, and square six times. The Taylor tail before squaring is bounded by $2(1/2)^{61}/61!<2^{-256}$.

[flow.hpp](flow.hpp) carries values and first derivatives in $H_0,y_0$ at fixed time. On the fold box it additionally carries first derivatives in $r$ and all six second partial derivatives in these three inputs. Product, reciprocal and exponential rules act on these entries using true derivatives, including both cross terms. The derivative of $\gamma$ in $r$ is $1/6400$. Time derivatives are taken at the endpoint. In particular $c=F$, $\partial_L a$ and $\partial_L b$ are the corresponding first derivatives of $F$ along the flow, and $\partial_L c=F_z F$. Differentiate $D$ by summing the three determinants with one column differentiated. These computations suffice for the full Jacobian of $R$. At the fold **center**, $D$ alone needs only the two initial-data derivatives.

Partition $[0,L]$ into 288 panels with length $h=L/288$. For each panel let $U$ be the incoming enclosure including the derivative entries. With $\mathcal F$ the extended field, the test
$$
 U+[0,\sup h]\,\mathcal F(B,\gamma)\ \subset\ \operatorname{int}B
$$
holds for a computed box $B$. This is an existence bound by first exit and smooth continuation. The iteration for finding $B$ has no evidentiary role until strict inclusion holds. Time scaling by $h$ in a panel is done after differentiating at fixed physical time.

Write $s$ for time from panel start divided by $h$. Use power series in $s$, with coefficients indexed by $i$ and with $X=x_s$, $Y=y_s$. Given starting data, determine successive coefficients from
$$
\begin{aligned}
 (1+mK_0)X_i&=h(H_i-mE_i-K_i)-m\sum_{j=1}^i K_j X_{i-j},\\
 Y_i&=128h(W_i-\mathbf1_{i=0}),\\
 (i+1)H_{i+1}&=h(\mathbf1_{i=0}-mH_i-(1-m^2)E_i),\\
 (i+1)(x_{i+1},y_{i+1})&=(X_i,Y_i),\\
 E_s&=EX,\qquad K_s=KY,\qquad W_s=W\gamma(X-Y).
\end{aligned}
$$
Here the subscript zero on $K$ refers to this panel. Exponentials are initialized anew at each start. The same recurrences apply to the derivatives. Sum the coefficients through order 39 at $U$ and add the **order 40 coefficient evaluated at $B$**. The latter encloses the Lagrange remainder for each component, because it bounds $h^{40}$ times the fortieth time derivative divided by $40!$ at every intermediate point. Iteration encloses the true flow, including all rounding and truncation errors.

Each panel satisfies $-32<x<4$, $|H|<12$, $-30<y<0$, so $V>0$ using $e^4<81$, and $W,Q>0$. A marked crossing is $x=-1$, $H<0$. The initial and final runs of panels have $H<0$ throughout, so $x$ decreases strictly there. Every intervening panel excludes $x=-1$ or has $H>0$. For a solution returning to its starting point there is just one marked crossing per circuit, counting the identified endpoints once. A shorter period would repeat that crossing. This also proves nonconstancy.

## 3. Existence and stability checks

Let $f$ be $G$ or $R$ as appropriate, $q_c$ the center in free coordinates, $J$ an interval enclosure of $f'$ on the cube, and $C$ the inverse of the rounded midpoint matrix of $J$. Enclose $C$ by interval row operations, with nonzero pivots checked. For every row $i$ verify
$$
 |(Cf(q_c))_i|/\rho+\sum_j |(I-CJ)_{ij}|<1.
$$
Then $q\mapsto q-Cf(q)$ contracts the closed cube into its interior in the maximum norm. The norm test makes $Cf'$ invertible, so the fixed point is the unique zero there. The [output](point.txt) gives outward bounds on the row tests, periods and parameter. In particular the fold lies strictly between the stated bounds since its zero is interior.

At a zero of $G$ the scaled normal speed $c_x$ is negative. The implicit return time correction to each initial-data derivative $u$ of $z(L)$ gives the two transverse components of $u-c u_x/c_x$. These columns form the return derivative $P$. A small local section gives a first return by transversality and the crossing check above. Its eigenvalues are the two nontrivial Floquet multipliers. Column elimination gives
$$
 D=c_x \det(P-I)=c_x(1-\operatorname{tr}P+\det P).
$$
For each regular cycle the checks give $0<\det P<1$, positive trace and positive discriminant. Thus both multipliers are positive. Positive $\det(P-I)$ with trace below two puts both below one, while negative $\det(P-I)$ puts one on either side. This gives orbital asymptotic stability or saddle type, respectively. Distinct least periods at the same parameter prove distinctness.

## 4. Nondegeneracy and direction

At the fold $D=0$ and $0.22983<\det P<0.22985$, hence the multipliers are a simple $+1$ and one strictly contracting multiplier. The interval tests also give
$$
 -.932<B_0=\det[b,c,d]<-.931,\qquad
 2.272<\det R'<2.273 .
$$
By the implicit function theorem all nearby zeros of $G$ form a smooth curve parametrized by $H_0$. Along it Cramer's rule gives $r'=-D/B_0$, where the prime now denotes differentiation along the curve. Replace the first column of $R'$ by the linear combination of its columns given by the tangent $(1,y_0',L',r')$. The determinant is unchanged and that column becomes $(0,0,0,D')^\top$. Thus $\det R'=-B_0D'$ and at the fold
$$
 \gamma'=0,\qquad \gamma''=\frac{\det R'}{6400B_0^2}\in(0.00040923,0.00040925).
$$
This proves a strict quadratic minimum and excludes a higher order contact. Since $D'>0$ at the fold and $c_x<0$, the smaller-$H_0$ side is attracting and the larger-$H_0$ side is a saddle by continuity of the simple multipliers. The two solutions are distinct by the unique marked crossing. This describes nearby one-circuit solutions only.

The periodic solution at the fold cannot converge to the equilibrium. Applying the earlier first-loss theorem now gives the upper bound. Other invariant sets could destroy global attraction earlier. All conclusions concern the autonomous limiting equations. No conclusion about the full partial differential equation or experimental oscillations follows.
