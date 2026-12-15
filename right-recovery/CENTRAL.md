# A strict first-return inequality at the right fold

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

Consider [Pierre Gabriel's autonomous equations](https://doi.org/10.3934/mbe.2015.12.789) at the rates and in the coordinates of [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). Fix $\lambda=\mu=M_p=1$, $\delta=1/16384$, $\tau=1/8192$, $\omega=512$, $p=0$. Use $m=1/128$, forward scaled time $\sigma=mt_{\rm phys}$, $r=6400\gamma$, and the [marked coordinates](../periodic-fold/PROOF.md)

$$
 x=\log(2W^{1/\gamma}Q),\qquad y=\log(2Q),\qquad H=(\tau V-1)/m+me^x.
$$

With $K=32768e^y$ the vector field is

$$
 f=\left(\frac{H-me^x-K}{1+mK},\quad 1-mH-(1-m^2)e^x,\quad
 128(e^{\gamma(x-y)}-1)\right).
$$

A mark is an intersection with $x=-1,\ H<0$. The right fold of §1 has mark $(H_f,y_f)$, scaled period $L_f$, parameter $r_f=6400\gamma_+$ and exact neutral slope $k$. Put

$$
 h=H-H_f,\qquad v=y-y_f-kh,\qquad w=r-r_f,\qquad
 Z=H-\max(3v/4,5v/4).
$$

**Local result.** For $|h|\le .06$, $|v|\le .016$ and $0\le w\le .07$ the first subsequent mark occurs at a scaled time in $(14.66,14.84)$. Write $+$ for that mark. Then

$$
 \boxed{ Z_+-Z\ \ge\ .24 h^2+.01|v|+.004w . } \tag{1}
$$

The inequality is strict in the sense $Z_+>Z$ except at the fold itself. It applies even if the next mark leaves the indicated rectangle. The return obeys

$$
 -6.094<H_+<-5.912,\qquad -.00262<v_+<.01786.
$$

In particular, if a backward calculation from a mark finds an earlier mark in this rectangle at elapsed scaled time in $(0,16.5)$, then the starting mark of the backward calculation is the first forward return of the earlier one. The conclusion requires the same parameter condition. This local result alone does not exclude invariant sets elsewhere.

## 1. Certifying the point and its tangent

For the solution $z=(x,H,y)$ starting at $z_0=(-1,H_0,y_0)$, put

$$
 \mathcal G(H_0,y_0,L,r)=z(L)-z_0,\qquad (a,b,c,d)=(\mathcal G_H,\mathcal G_y,\mathcal G_L,\mathcal G_r).
$$

Here $c=f(z(L))$. Define

$$
 D=\det[a,b,c],\qquad B_0=\det[b,c,d],\qquad
 J=\det\frac{\partial(\mathcal G,D)}{\partial(H_0,y_0,L,r)}.
$$

The [point calculation](section.hpp), called by [central.cpp](central.cpp), takes the [seed](right.txt) in order $H_0,y_0,L,640p,r$. It checks $640p=0$ exactly and uses a closed cube of radius $10^{-22}$ in the other four coordinates. The [output](central.txt) gives a unique zero of $\Phi=(\mathcal G,D)$ there, with

$$
\begin{aligned}
 -6.015576&<H_f<-6.015575,\quad -9.278202<y_f<-9.278201,\\
 14.7511&<L_f<14.7512,\quad
 13.6348518482575710<r_f<13.6348518482575711,\\
 .8319&<B_0<.8321,\qquad -5.95<J<-5.94.
\end{aligned}
$$

For the zero test the checker encloses every entry of $\Phi'$ over the cube. Each entry of a mean derivative along any chord belongs to the same interval. The determinant of every such matrix excludes zero. Replacing each column in turn by the center residual and dividing by the determinant bounds each Cramer correction by $.000017$ times the radius. To see existence, continue $\Phi(q)=t\Phi(q_c)$ from the center $q_c$ at $t=1$ to $t=0$. The chord from $q_c$ excludes all boundary solutions by the correction bound. The solvable values are relatively open by the implicit function theorem and closed by compactness. The chord between any two solutions for a fixed $t$ proves uniqueness. The panel checks certify a single mark per circuit, so $L_f$ is the least scaled period.

Since $B_0>0$, the nearby zeros of $\mathcal G$ are a graph of $y_0,L,r$ over $H_0$. Write $r=\mathcal R(H_0)$. Cramer's rule and substitution of the graph tangent in the first column of the augmented derivative give
$\mathcal R'=-D/B_0$ and $D'=-J/B_0$. Thus at the fold $\mathcal R'=0$ and $\mathcal R''=J/B_0^2<0$. Define

$$
 k=-\det[a,c,d]/B_0,\qquad .74636517957<k<.74636517961,
$$

evaluated at the fold. The derivative of the return at fixed $r_f$ preserves $(1,k)$ by differentiating the fixed-point graph there. Its other multiplier lies in $(.0142,.0143)$ by the determinant check, so this is a simple neutral direction. All the following comparisons use **the exact tangent line** through the fold.

## 2. Return coefficients

Write the returned mark as $(P,Q_1)$ in the coordinates $(H,y)$, and $V_1=Q_1-y_f-k(P-H_f)$. The following identities use bounded coefficients that may differ from point to point.

$$
 P-H=E h^2+A v+B w,\qquad V_1=G h^2+C v+F w. \tag{2}
$$

First vary $h$ on the line $v=w=0$. The derivative in $h$ of $(P,V_1)$ at the fold is $(1,0)$. Taylor's formula with integral remainder gives $E,G$ as averages of one half of $(P_{hh},(V_1)_{hh})$ along the line, with common weight $2(1-t)$ at $th$ for $0\le t\le1$. Next vary $v$ holding $h$ fixed and $w=0$. Take $A,C$ to be the averages of $P_y,(Q_1)_y-kP_y$ on this segment. Finally vary $w$ holding $h,v$ fixed. Take $B,F$ to be the averages of $P_r,(Q_1)_r-kP_r$. On a zero-length segment take the integrand at its endpoint. All three paths lie in the checked domain.

The interval calculation gives the following bounds on the integrands and hence on the averages.

$$
\begin{aligned}
 .074<E<.149,\quad &-.336<G<-.222,\\
 -1.131<A<-.99,\quad &-.036<C<.088,\\
 .298<B<.353,\quad &.175<F<.235.
\end{aligned}
$$

It checks the combinations below directly, for both $s=3/4$ and $s=5/4$.

$$
 E-sG>.24,\qquad -1.24<A-sC<-.94,\qquad B-sF>.004. \tag{3}
$$

Let $s_{\rm in}=5/4$ for $v\ge0$ and $3/4$ otherwise. Subtracting the input $Z$ from the output branch $P-sV_1$ gives

$$
 (E-sG)h^2+(A-sC+s_{\rm in})v+(B-sF)w.
$$

For $v\ge0$ the middle term is at least $.01|v|$. For $v<0$ it is at least $.19|v|$. Taking the smaller output branch proves (1). Substitution into (2) gives the stated output bounds, also checked by the program.

The same inequality holds if the scalar used on a larger window is

$$
 \widetilde Z=\min\{H-v/2+1/128,\ H-3v/4,\ H-5v/4,\ H-7v/4+1/64\}.
$$

Indeed $\widetilde Z=Z$ on $|v|\le1/32$, which contains both the input and the enclosed output.

To identify a first return from backward elapsed time, observe that two marks are both downward crossings of $x=-1$. Between them is a crossing with $x'\ge0$, hence $H\ge K+me^x>0$. On positive solutions $H>-128$ and $H'<2$. After the first return from the central rectangle it takes more than $5.912/2$ to reach this intervening level. Thus a second subsequent mark would occur after scaled time $14.66+5.912/2>17.61$.

## 3. How the return enclosures are obtained

The code uses the integer intervals and Taylor recurrences of [the earlier point proof](../periodic-fold/PROOF.md), the [one-variable polynomial models](../periodic-fold/CONTINUATION.md) and the [three-variable arithmetic and return-time test](../first-loss/passage/CHECKS.md). The [header hashes](central.sha256) pin the five reused source files. No sampling step is used to infer bounds between parameters.

| Test | Domain | Panels | Time order | Final time tolerance |
|---|---|---:|---:|---:|
| Fold | exact center, then full cube | 288 | 38 | fixed input $L$ |
| Tangent | $-.06\le h\le .06,\ v=w=0$ | 194 | 22 | $.0004$ |
| Each half | $h\in[-.06,0]$ or $h\in[0,.06]$, full $v,w$ ranges | 190 | 21 | $.0009$ |

The tangent test uses a degree-six polynomial in $h/.06$. In each half the three independent variables on $[-1,1]$ give $h=\pm.03+.03u_1$, $v=.016u_2$ and $w=.035+.035u_3$. These tests use total degree four in $u_1,u_2,u_3$. All models carry uniform error bounds. The fold coordinates have their full point cube uncertainty, and $k$ uses $.74636517959\pm2\cdot10^{-11}$. The proposed scaled return time is

$$
 L=L_f-1.342655275 h+.40349998v-.03293705w .
$$

The calculations differentiate the flow **at fixed time** with respect to initial data and $r$. Evaluating the resulting functions at a parameter-dependent time does not add any time derivative to those entries. For the tangent test jet slot 1 has initial value $(0,1,k)$ and slot 4 is its unmixed second derivative, initially zero. For each half the two first-order directions are initial $y$ and $r$, so the derivative of $\gamma$ in the latter direction is $1/6400$.

Each panel encloses the initial state and all carried derivative entries in intervals. For that enclosure $U$, an upper bound $d_+$ on the step and the extended field $\mathcal F$ including all the derivative equations, the required test is
$U+[0,d_+]\mathcal F(B)\subset\operatorname{int}B$.
It prevents a first exit by integration. For order $n$ the code sums the ordinary time series through degree $n-1$ and adds the degree-$n$ term evaluated over the entire panel box and step range. Autonomy makes this a Taylor remainder enclosure at the endpoint for every scalar entry. The state checks $-32<x<4$, $-12<H<12$, $-30<y<0$ give positive physical states since $\tau V=1+mH-m^2e^x$.

For a return test the final box uses $[-\epsilon,\epsilon]$ instead of $[0,d_+]$, starting at the predicted endpoint, with $\epsilon$ the tabulated tolerance. This encloses the flow and derivative entries both forward and backward. It requires $H<0,\ f_x<0$ on that box, and

$$
 \epsilon\inf(-f_x)>\sup |x(L)+1|.
$$

Thus there is a unique marked crossing in the final slab. Before the slab there is an initial descent with $H<0$. After that descent any panel that might contain $x=-1,H\le0$ must have $H<0$ and be followed only by panels with $H<0$. Hence any such panel belongs to the same final descent as the bracketed mark. The tolerance is shorter than the last panel. Together these checks exclude intervening marks. The fixed-time fold test makes the same descent checks through closure. The transverse crossing and the exclusions also give smooth dependence of the selected return on its inputs.

At the actual crossing the code sets only the state entry $x$ to $-1$. Write $U$ for the first derivative of $z$ in any one fixed-time direction, evaluated at the return. The time adjustment and the resulting derivative of the returned state are

$$
 T'=-U_x/f_x,\qquad U+fT'.
$$

In the tangent test let $U_2$ be the second fixed-time derivative. Since $r$ is fixed along this line, set

$$
 W=U_2+2(f_zU)T'+(f_zf)(T')^2 .
$$

Differentiating the section condition twice gives the second derivative of the returned state as $W-fW_x/f_x$. Thus half of its $H$ component is the integrand for $E$. Half of its $y$ component minus $k$ times the former quantity gives the integrand for $G$. The checker forms the combinations in (3) as polynomial models before bounding their ranges.

## 4. Normalization and comparison with rational coordinates

Use a subscript $f$ for the coefficients of (2) evaluated at the fold. The linear return on $(h,v)$ is triangular, with diagonal entries $1,C_f$ and upper right entry $A_f$. The left covector pairing to one with the neutral tangent has the form $(1,-\alpha)$ in these coordinates and $(1+\alpha k,-\alpha)$ in $(H,y)$, with

$$
 \alpha=-A_f/(1-C_f),\qquad
 \beta=B_f-\alpha F_f,\qquad \kappa=-J/(2B_0^2).
$$

Transversality extends the local return smoothly to both signs of $w$ near the fold. Formula (2) still holds there by Taylor expansion, without assuming the bounds (3) for negative $w$. At the fixed points with $r=\mathcal R(H)$ one has $v=O(h^2)$ and $w=-\kappa h^2+o(h^2)$. Applying the left covector to the displacement in (2) gives $E_f-\alpha G_f=\beta\kappa$. The [point bounds](central.txt) give $\alpha\in(1.06634,1.06635)$, $\beta\in(.09516,.09518)$, $\kappa\in(4.2942,4.2943)$ and $.40868<\beta\kappa<.40869$. These values explain why the two slopes of $Z$ are useful. The finite inequality uses (3) directly.

For exact comparison with an auxiliary rational coordinate set

$$
 t=y+9.278201-.746365(H+6.015575).
$$

The program checks $|v-t|<5\cdot10^{-7}$ on $|H+6|\le2$, and $|v-t|<9\cdot10^{-8}$ on $|H+6.015575|\le.061$. For differences of any two marks,

$$
 \Delta v-\Delta t=(.746365-k)\Delta H,\qquad
 |.746365-k|<1.8\cdot10^{-7}.
$$

For example $-6.0755\le H\le-5.9556,\ |t|\le.01599$ implies $|h|<.06$ and $|v|<.016$. The proof uses the full uncertainty in all four fold coordinates.

A finer reference $y+9.278201084828217-.74636517959(H+6.015575206377941)$ differs from $v$ by less than $5\cdot10^{-11}$ on $|H+6|\le2$. The exact fold point is retained throughout (1).

## 5. Reproduction

From the repository root, use C++20, 64-bit long, signed 128-bit integers, GMP and its C++ bindings. Add the local GMP include and library search paths if required.

~~~sh
shasum -a 256 -c right-recovery/central.sha256
work=$(mktemp -d)
c++ -std=c++20 -O3 -Iperiodic-fold -Ifirst-loss/passage right-recovery/central.cpp -lgmpxx -lgmp -o "$work/return"
"$work/return" < right-recovery/right.txt > "$work/result"
cmp "$work/result" right-recovery/central.txt
~~~

This is a computer-assisted result for the reduced ODE. The earlier work by bdolan02 supplies the verified interval methods, based on Taprooted's coordinates. The present calculation certifies the right fold and the drift on its tangent rectangle. It makes no claim of Lean verification or external peer review.
