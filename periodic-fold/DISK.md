# Separate arithmetic check by complex time estimates

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematics with OpenAI Codex (GPT-6)

[Source](disk.cpp) · [Outward-rounded output](disk.txt)

The checker takes the shooting guesses as input constants. Their accuracy is immaterial to the proof. It computes fresh enclosures of the solutions and derivatives in each box. This verification uses the same differential equations and shooting problem as the main calculation. A separate Codex agent implemented it directly from those equations and the supplied guesses. Its Taylor remainder estimates use complex disks and Cauchy inequalities. The results are computer-assisted mathematical proofs subject to review of the code and analysis.

With a C++17 compiler and GMP including its C++ interface, run

```sh
c++ -std=c++17 -O3 disk.cpp -lgmpxx -lgmp -o disk
./disk
```

Add include and library search paths if needed. A successful run ends with `ALL CHECKS PASSED` and returns zero. All inputs are in the file.

## The shooting problem

Set $r=6400\gamma$, $E=e^x$, $K=32768 e^y$, $W=\exp(r(x-y)/6400)$ and write $z=(x,H,y)$. The scaled time is $\sigma=t/128$. The field is
$$
 F(z,r)=\left(\frac{128H-E-128K}{128+K},
 1-\frac{128H+16383E}{16384},\ 128(W-1)\right).
$$
Start at $z_0=(-1,H_0,y_0)$ and put
$$
 G(H_0,y_0,L,r)=z(L)-z_0,\qquad
 D=\det[G_{H_0},G_{y_0},G_L].
$$
Two tests at $r=8$ and two at $r=10$ solve $G=0$ in three variables. The corresponding values of $\gamma$ are $1/800$ and $1/640$, respectively. The fold test solves $(G,D)=0$ in four. The centers are the exact finite decimals in `main`. All free coordinates have radius $2^{-65}$.

The equations are the reduced autonomous system of [Pierre Gabriel](https://doi.org/10.3934/mbe.2015.12.789) in the coordinates used for [Taprooted’s example at γ = 1/640](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/386#issuecomment-7657971705). The attracting case at that parameter builds on [Taprooted’s prior work](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453).

The table gives widened enclosures. The fold parameter satisfies $5.30410170520069442016 \le r_f \le 5.30410170520069442022$.

| $r$ | Orbit | Least period in $t$ | Smaller multiplier | Larger multiplier |
|---|---|---|---|---|
| 8 | Attracting | $(1762.156,1762.157)$ | $(0.261,0.262)$ | $(0.341,0.342)$ |
| 8 | Saddle | $(1509.153,1509.154)$ | $(0.076,0.077)$ | $(1.648,1.649)$ |
| 10 | Attracting | $(1839.867,1839.868)$ | $(0.105,0.106)$ | $(0.425,0.426)$ |
| 10 | Saddle | $(1587.244,1587.245)$ | $(0.040,0.041)$ | $(1.703,1.704)$ |
| $r_f$ | Fold | $(1547.961,1547.962)$ | $(0.229,0.230)$ | $1$ |

## Arithmetic and flow derivatives

Each stored interval has endpoints in $2^{-192}\mathbb Z$. Products and quotients round outwards. For a scalar exponential, the two endpoints $a$ are treated separately by monotonicity. The code tests $|a|\le64$, uses the exponential series through degree 99 at $a/256$ with a symmetric error $2^{-192}$, then squares eight times. The series tail is at most $2\cdot4^{-100}$. For positive square roots the code uses integer square root after rescaling, and adds a unit to the upper integer endpoint.

Use a local parameter $u$ with time increment $hu$, $0\le u\le1$. The full steps have $u=1$ and $h$ an integer multiple of $2^{-16}$. The final $u$ accounts for the whole remaining time interval. Each chosen grid is fixed throughout its shooting box. Values and partial derivatives through the needed order with respect to $H_0,y_0,r$ are propagated at fixed time. On each step the three velocity series $a,b,c$ come from
$$
 (128+K)a=128H-E-128K,\quad
 b=1-(128H+16383E)/16384,\quad c=128(W-1).
$$
Integrate $z_u=h(a,b,c)$ and
$$
 E_u=h a E,\qquad K_u=h c K,\qquad W_u=h(r/6400)(a-c)W
$$
coefficient by coefficient, retaining terms of $z$ through degree 40. Products, quotients and exponentials carry ordinary partial derivatives by the chain rule. The code obtains time derivatives from $G_L=F(z(L),r)$, differentiating this identity for mixed partials and using $G_{LL}=F_z F$. The derivative of $D$ is the sum of determinants with one column differentiated.

### Complex remainder bound

Fix any real shooting point under consideration. At the start of a step write $z_*$ for its exact current state, enclosed by the stored intervals. Replace the starting state as a function of small parameter increments $v$ by its Taylor polynomial $P(v)$ at that point through the order required, at most two. The constant term is $z_*$. Use $r+v_r$ when differentiating in $r$. The resulting local solution has exactly the required parameter derivatives at $v=0$, by the chain rule for the flow. Only this local polynomial needs extension in the increments.

Take $|v_i|\le A=2^{-14}$ and let $R=(R_x,4,1)$ with $1\le R_x\le8$ an integer. The code bounds $|P_j(v)-z_{*,j}|$ by $D_j$, summing absolute derivative bounds times $A$ at first order and $A^2$ for every stored second derivative, even the diagonal ones. On the complex polydisk $|z_j-z_{*,j}|\le R_j$ use
$$
 E_b=3^{R_x}e^{x_*},\quad K_b=3\cdot32768 e^{y_*},\quad
 B=|H_*|+4,\quad T=(|r|+A)(|x_*-y_*|+R_x+1)/6400.
$$
These inequalities use $e<3$. The tests $K_b<128$ and $T<1$ permit the field bounds
$$
 M=\left(\frac{128B+E_b+128K_b}{128-K_b},
 1+B/128+E_b,\frac{128T}{1-T}\right).
$$
Indeed $|e^w-1|\le T/(1-T)$ for $|w|\le T$. The grid count for $h$ rounds down with a strict margin, giving
$$
 D_j+8h M_j<R_j
$$
for every component. Thus Picard iteration on the complex disk $|u|\le8$ from $P(v)$ stays in the indicated polydisk. The field is holomorphic on a neighborhood of this compact domain. The iterates converge uniformly by the usual factorial estimate, obtained by bounding the field derivative on the convex polydisk and integrating successive differences along radial segments. Their limit is holomorphic in the interiors of the time and increment disks.

Apply Cauchy estimates to $z_j(u,v)-z_{*,j}$. The coefficient of $u^n v^\alpha$ has modulus at most $R_j 8^{-n} A^{-|\alpha|}$. The omitted tail at $|u|\le1$ after taking the partial derivative indexed by $\alpha$ at $v=0$ is bounded by
$$
 \alpha! R_j A^{-|\alpha|}\,8^{-40}/7 .
$$
The code uses the factor 2 for all second partials. For the entire real step at $v=0$, the displacement is at most $R_j/7$ by summing all terms with $n\ge1$.

## From the enclosures to the claims

Let $f$ be the shooting system under test, $q_c$ the center, $\rho=2^{-65}$ and $C$ the fixed dyadic approximate inverse computed by cofactors at the midpoint of the interval Jacobian. Two integrations give enclosures of $f(q_c)$ and $Df$ over the box. The test is
$$
 \sup\|I-C Df\|_\infty + \|C f(q_c)\|_\infty/\rho <1.
$$
Consequently $q\mapsto q-Cf(q)$ contracts the closed box into its interior. The norm inequality implies $C Df$ is invertible, hence so is $C$. Thus the unique fixed point is a zero of the exact system.

On every step the real displacement bound verifies $x<5$ and $H>-16$, giving $1+H/128-e^x/16384>0$. The inverse coordinates also give positive $Q,W$. The steps split into an initial run with $H<0$, a middle run missing $x=-1,H<0$, and a final run with $H<0$. In both end runs $x$ decreases strictly. A closed orbit therefore meets this section once per circuit and $128L$ is its least period in original time. For each of $r=8$ and $r=10$, the disjoint $H_0$ and period intervals distinguish the two cycles.

Write $F_x$ for the first **component** of the endpoint velocity, which is strictly negative. Eliminating the time derivative using the section condition gives the two-dimensional return derivative
$$
 P=I+G_{(H,y),(H_0,y_0)}-F_{(H,y)}G_{x,(H_0,y_0)}/F_x .
$$
Here subscripts before a comma denote rows. Row elimination gives $D=F_x\det(I-P)$. The code encloses both roots of the characteristic polynomial of $P$. At each of $r=8$ and $r=10$ both transverse multipliers lie in $(0,1)$ for the longer orbit, and the shorter orbit has one in $(0,1)$ and one greater than 1.

At the fold define
$$
 B_0=\det[G_{y_0},G_L,G_r],\qquad J=\det D_{(H_0,y_0,L,r)}(G,D).
$$
The checks give $B_0<0$ and $J>0$. Thus $G=0$ is locally a smooth curve over $H_0$ with $r=g(H_0)$. Cramer's rule yields $g'=-D/B_0$. Adding to the first column of the augmented Jacobian the other columns times the corresponding derivatives along the curve gives $J=-B_0\,dD/dH_0$. Hence at the certified zero
$$
 g'=0,\qquad g''=J/B_0^2>0.
$$
The identity $D=0$ forces one multiplier to equal 1 exactly. The other equals $\det P\in(0,1)$. For the simple critical multiplier $\lambda$ the derivative along the curve is
$$
 \frac{d\lambda}{dH_0}=\frac{B_0 g''}{F_x(1-\det P)}>0,
$$
by differentiating $D=F_x\det(I-P)$ at the fold. Write $H_f$ for the certified fold coordinate. The strict local minimum gives two nearby cycles for $r>g(H_f)$ sufficiently close and none nearby below that threshold. By continuity the smaller multiplier remains in $(0,1)$. The positive derivative of the critical multiplier gives attraction on the smaller $H_0$ branch and saddle behavior on the larger $H_0$ branch. Connections between these local branches and the cycles at $r=8$ and $r=10$, the global cycle count and the location of the first loss of global attraction remain outside this check.
