# First returns near the two cycles at the interior level

[bdolan02](https://github.com/bdolan02) · Computer-assisted mathematics with OpenAI Codex (GPT-6)

These are local section estimates for [Pierre Gabriel's limiting equations](https://doi.org/10.3934/mbe.2015.12.789). We use the fixed line and chart of [Taprooted's periodic example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). [147as001](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453#issuecomment-7670454282) reported numerical section and stability estimates. Both central cycles were previously proved in the [two point tests](../periodic-fold/PROOF.md). Here we bound the return on entire neighborhoods and control every orbit that remains there.

## 1. Two closed rectangles

Fix $\lambda=\mu=M_p=1,\ \delta=1/16384,\ \tau=1/8192,\ \omega=512,\ p=0$. Throughout this note
$$
 q=40000\gamma,\qquad
 |q-125/2|\le1/512,\qquad r=6400\gamma,\quad |r-10|\le1/3200.
$$
The two interval descriptions are equivalent. Each orbit uses one fixed parameter. In forward time $\sigma=t_{\rm original}/128$, use
$$
 x=\log(2W^{1/\gamma}Q),\quad y=\log(2Q),\quad
 m=1/128,\quad E=e^x,\quad H=128(\tau V-1)+mE,\quad K=32768e^y .
$$
The field $F$ in order $(x,H,y)$ is
$$
 x'=\frac{H-mE-K}{1+mK},\qquad H'=1-mH-(1-m^2)E,\qquad
 y'=128(e^{(r/6400)(x-y)}-1).
$$
A **mark** means $x=-1,\ H<0$. On this section use $u=H-H_c,\ v=y-y_c-ku$ with the following exact finite decimals.

| Box | $H_c$ | $y_c$ | $k$ | $\lvert u\rvert$ at most | $\lvert v\rvert$ at most |
|---|---:|---:|---:|---:|---:|
| A | $-5.929316478$ | $-10.088796993$ | $1.308$ | $.24$ | $.03$ |
| S | $-4.304472026$ | $-8.944704379$ | $.403$ | $.04$ | $.004$ |

For each box, let $T$ denote the first positive time to another mark, and $(P,V)$ the new coordinates in the **same** chart, even if outside the box. Here $V$ in the pair denotes a section coordinate. The physical state called $V$ in the ODE occurs only in the coordinate change above.

**Return bounds.** For every point of A and S the first marked return exists and is transverse. The derivative entries are with respect to $u,v$ at fixed $\gamma$. All displayed inequalities are strict.

| Box | Time $T$ | Bound for $\lvert P\rvert$ | Bound for $\lvert V\rvert$ | $P_u$ | Bound for $\lvert P_v\rvert$ | Bound for $\lvert V_u\rvert$ | Bound for $\lvert V_v\rvert$ |
|---|---|---:|---:|---|---:|---:|---:|
| A | $(14.09,14.67)$ | $.15$ | $.012$ | $\lvert P_u\rvert<.59$ | $.98$ | $.1$ | $.26$ |
| S | $(12.34,12.46)$ | $.09$ | $.002$ | $P_u>1.67$ | $2.88$ | $.027$ | $.084$ |

On S we also have $|P-1.704u|<.013$. The [interval transcript](charts.txt) proves these bounds by the procedure in §3. Multiply times by 128 for the original clock.

## 2. Trapping, exit and convergence

Use the norm $\|(u,v)\|=\max(|u|,6|v|)$ in either chart. The rectangular domains are convex. Bounds on first derivatives apply along the segment between any two points in the same box.

**A.** Its return map has image in its interior and contracts distances by a factor below $.87$, since
$$
 \max(.59+.98/6,\ 6\cdot .1+.26)<.87 .
$$
Thus it has one fixed point in A. Every orbit marked in A approaches its attracting cycle.

**S.** At $u=\pm.04$ the return has the same sign in the first coordinate and magnitude greater than $1.704\cdot .04-.013>.04$. For each $|v|\le.004$, $P(u,v)-u$ increases strictly from a negative value to a positive one. Its unique root $u(v)$ is continuous by the implicit function theorem. The continuous scalar function $V(u(v),v)-v$ has opposite signs at the two endpoints, so there is a fixed point in the interior of S.

For two points in S write $(d,e)$ for their difference and $(d_1,e_1)$ for their returned difference. If $|d|\ge6|e|$ and the points differ, then
$$
 |d_1|\ge (1.67-2.88/6)|d|>1.18|d| .
$$
For arbitrary differences,
$$
 6|e_1|\le(6\cdot.027+.084)\|(d,e)\| <\tfrac14\|(d,e)\|
$$
when the points differ. Hence the horizontal cone maps strictly into itself with expansion. Two distinct orbits staying in S at all forward returns cannot have a nonzero difference in that cone at any iterate, since the expanding first coordinate would become unbounded. At each return their difference is therefore zero or its norm is six times the absolute second coordinate. For any two such sequences,
$$
 \|z_n-\tilde z_n\|\le 4^{-n}\|z_0-\tilde z_0\|,\qquad n\ge0.
$$
This proves uniqueness of the fixed point and uniform convergence of every forward-confined sequence to it. For a bi-infinite sequence in S compare to the fixed point starting $n$ steps in the past. Boundedness of S and the same inequality force agreement at every index. This last argument applies to sequences fully contained in S. An excursion outside S requires separate control.

At the fixed point the characteristic polynomial of the return derivative has value
$(1-P_u)(1-V_v)-P_vV_u<0$ at $1$ and value $(1+P_u)(1+V_v)-P_vV_u>0$ at $-1$, because $.67(1-.084)>2.88\cdot.027$. One root is in $(-1,1)$ and the other exceeds $1$, giving a hyperbolic saddle. Any first exit from S at a mark satisfies
$$
                   .04<|P|<.09,\qquad |V|<.002 .
$$

The positive lower bounds on return times preclude accumulation of returns in finite time. Compactness and continuous dependence of the flow on the bounded return segments imply that convergence of the marks to a fixed point gives convergence in distance to the cycle between marks too. The fixed points are nonstationary by transversality. The first-mark property makes each return time the least period of its cycle. The disjoint periods distinguish the two cycles. At $r=10$, the earlier radius $10^{-22}$ cubes centered at [start](../periodic-fold/seeds/start.txt) and [return](../periodic-fold/seeds/return.txt) have $|u|,|v|<10^{-9}$ and their previous point proofs give one mark per period. Their cycles therefore agree with the ones here by uniqueness.

## 3. Verification of the return bounds

The [checker](charts.cpp) uses the arithmetic in [the original flow proof](../periodic-fold/PROOF.md) and [three-variable passage proof](../first-loss/passage/CHECKS.md), with state and interval helpers from [the upper return calculation](../right-recovery/section.hpp). Its code for these rectangles carries the two fixed-time derivative directions
$$
                (0,1,k),\qquad (0,0,1).
$$
The coefficient models depend on three independent unit variables for $u,v,r$. In A, four closed $u$ intervals have centers $.06j$ for $j=-3,-1,1,3$ and radius $.06$. In S there is just one interval of radius $.04$ about zero. Each uses the full indicated $v$ interval and the full $r$ interval. This covers both rectangles, including shared faces.

For each input let $L$ be the quadratic time predictor in the source. Divide $L$ into 220 equal positive panels. For each fixed input this panel length is a scalar in the variational equations. The derivative slots do not differentiate the predictor. A panel starts at the current models. The interval hull of their nine entries gives starting bounds. Strict Picard inclusion over the full interval of panel times encloses the field and variational solution throughout the panel. The Taylor recurrence sums through degree 21 at the start and adds the degree 22 coefficient evaluated on this tube to enclose the remainder. Arithmetic is on the inherited grids of $2^{-80}$ for the total-degree-four models with uniform error and $2^{-224}$ for interval bounds. The [arithmetic note](../first-loss/passage/CHECKS.md#three-variable-bounds) gives the product, reciprocal, rounding and size checks.

On every panel $-32<x<4,\ |H|<12,\ -30<y<0$, ensuring positivity in the original variables. An initial run with $H<0$ has strictly decreasing $x$. Once this run ends, a panel that could contain $x=-1,H\le0$ starts a final run on which $H<0$ is required throughout. The intervening panels exclude the mark. The last bracket below is on the same descent if this final run has begun.

Let $\epsilon=.00035$ for A and $.000004$ for S. At time $L$ let $U$ be the hull of the nine entries and $\mathcal F$ the extended field including the variational equations. A further strict inclusion
$$
 U+[-\epsilon,\epsilon]\mathcal F(B)\subset \operatorname{int} B
$$
bounds all entries on the symmetric slab by first exit in both directions. It obeys the same state bounds, $H<0$ and $F_x<0$, where $F_x$ denotes the velocity component. Its radius is less than one panel. The positive lower endpoint of the reported margin verifies
$$
           \epsilon\inf_B(-F_x)>\sup_U |x+1|.
$$
This brackets the first marked return strictly within $L\pm\epsilon$. The panel exclusions and transversality give smooth dependence of this return, including across adjacent tiles.

Adding the interval displacement $[-\epsilon,\epsilon]\mathcal F(B)$ to the models gives enclosures at the actual return time. We set the value of $x$ there to $-1$ and retain both fixed-time derivative columns. For each such column $b$ the return derivative in the three state coordinates is
$$
                    b-F b_x/F_x ,
$$
by implicit differentiation of the section condition. Its $H$ entry is the derivative of $P$. Subtract $k$ times that entry from its $y$ entry to obtain the derivative of $V$. The code tests model ranges with outward endpoints before decimal formatting.

## 4. Reproduction and scope

Use Python 3.9 or newer, C++20 with 64-bit long and signed 128-bit integers, GMP and GMPXX. In this directory run

~~~sh
python3 -I -B charts.py
~~~

Set CXX and GMP_PREFIX if needed. The [driver](charts.py) validates [eight pinned inputs](charts.sha256), compiles in a temporary directory, requires byte agreement with [the transcript](charts.txt), and checks the elementary cone and contraction margins by rational arithmetic. The earlier point theorem is used only for identification at the central parameter. These estimates alone do not exclude cycles or other compact invariant sets outside the two boxes. This is a computer-assisted argument without a Lean certificate or an experimental claim.
