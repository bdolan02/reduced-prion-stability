# Reproducing the passage bounds

The [argument](PASSAGE.md) uses the point and graph theorems from [periodic-fold, commit d750b0317a883c956d8ae0bf24f4056f0b7e71f8](https://github.com/bdolan02/reduced-prion-stability/tree/d750b0317a883c956d8ae0bf24f4056f0b7e71f8/periodic-fold). The calculations here are additional bounds. The [script](replay.sh) checks the hashes of the relevant original headers, data and proof files, builds the [checker](passage.cpp), runs it, and compares all output with [passage.txt](passage.txt). Use C++20 with signed 128-bit integers, 64-bit long, GMP and its C++ binding. From this directory run

```sh
sh replay.sh
```

The optional first argument is the path to that original `periodic-fold` directory. No network access or installs are needed. Reproduction of the earlier theorems is documented separately in the [original verification note](https://github.com/bdolan02/reduced-prion-stability/blob/d750b0317a883c956d8ae0bf24f4056f0b7e71f8/periodic-fold/VERIFICATION.md).

## Inputs and domain

The central three rows of `segments.txt` have affine $H$ coordinates with centers $-4.07,-4.05,-4.03$ and radius $.01$. The code runs the original `family<10>` jet enclosure on each, with the original radius $10^{-8}$ in the other coordinates, 175 panels and time order 19. It checks the graph estimates in Section 1 of [PASSAGE.md](PASSAGE.md). In particular it retains the polynomial dependence in
$$
 Y'=.52+\frac{-\det[a,c,d]-.52B_0}{B_0}
$$
through the numerator. Graph existence and the fold's inclusion in this graph are inputs from the previous proofs.

For returns off the graph the three arguments of each Taylor model independently span $[-1,1]$. They give $h=H+4.05$ of radius $.03$, $t=y-\ell(H)$ of radius $.0081$, and a centered parameter deviation $w$.

* Lower rows cover $r\in[0,5]$. A row $(a,b,l,p,q,s)$ of the integer table in `passage.cpp` denotes $[a/100,b/100]$ with $r=(a+b)/200+w$, $|w|\le(b-a)/200$. The checker requires exact adjacent intervals with endpoints $0,5$. The proposed return time is $L=(l+ph+qt+sw)/10^5$. The coefficients are numerical predictors from the optional [Runge–Kutta calculation](predict.py). Their accuracy is checked by the crossing inequalities. No predictor-generation software is required. The final time tolerance $\epsilon$ is $.02,.012,.005,.003,.0015,.00075$ respectively when $a$ lies in $[0,50),[50,200),[200,300),[300,400),[400,480),[480,500)$.
* Upper rows cover $[5,5.31]$ by intervals centered at $5.03+.05j$, $j=0,\ldots,5$, with $|w|\le.03$. The final interval covers every graph comparison at $r=R(H)$. Here $\epsilon=.005$ and $L=12.089356-.9445(h-.01)+.387t-.0863(r-5.3041)$.

Output row labels give either endpoints or centers in **hundredths of $r$**. All displayed intervals are rounded outwards. Acceptance uses unformatted integer endpoints.

## Three-variable bounds

[model3.hpp](model3.hpp) extends the original one-dimensional Taylor models. Each scalar encloses
$$
 2^{-80}\left(\sum_{|\alpha|\le4}c_\alpha u^\alpha + [-e,e]\right),\qquad
 |u_i|\le1,\qquad e\ge0 .
$$
There are $N=35$ coefficients. The error can vary arbitrarily with the three inputs. Initial conversion uses the original outward-rounded `P` constructor. Moving the constant coefficient to a linear monomial retains the same absolute error because the variable has magnitude at most one. Ranges use the constant term plus or minus all other absolute coefficients and the error.

Addition and negation act directly. Division by a positive integer truncates each coefficient and the error quotient, adding $N+1$ units to the error. Write $N_a=\sum_\alpha|a_\alpha|$, and similarly for $b$. In a product the checker keeps every pair of total degree at most four, using the prior exact floor of $a_\alpha b_\beta/2^{80}$, and adds $N^2$ error units for these roundings. For each degree $d$ of the first factor the omitted pairs cost at most
$$
 2^{-80}\left(\sum_{|\alpha|=d}|a_\alpha|\right)
 \left(\sum_{|\beta|>4-d}|b_\beta|\right)
$$
in grid units. The running variable `tail` is the second sum before its update. The two inherited errors cost at most $2^{-80}[e_a(N_b+e_b)+N_a e_b]$. Every one of these nonnegative products is rounded down with one grid unit added.

Coefficients use ascending degree $d$, then first exponent $i$, then second exponent $j$. The third exponent is $d-i-j$. There are $\binom{d+2}3$ entries of smaller degree and $i(d+1)-i(i-1)/2+j$ preceding entries of degree $d$, giving the array index used for componentwise sums of exponents. The guard $N_a+e_a<2^{99}$ is the original one. **All** coefficient products together, in absolute value after scaling, are at most $2^{-80}N_aN_b+N^2$. Adding the omitted and retained products and inherited errors uses at most $2^{-80}(N_a+e_a)(N_b+e_b)+2N^2+7$ in absolute value, below $2^{119}$. Hence sums, the norm check and the prior split products fit signed 128-bit storage. The count and index calculations involve only degrees up to four.

Reciprocal uses the original constant approximation $t$ and checks $\|1-bt\|\le1/16$ including model error. The geometric tail after degree 20 costs at most $(1/16)^{21}(16/15)<2^{-80}$ before multiplication by $t$. Exponentials split off the constant, check variation at most $1/2$, and add one grid unit after degree 21 since $2(1/2)^{22}/22!<2^{-80}$. Constant enclosures use the original `interval.hpp` with $2^{-224}$ grid. These operations never sample a parameter to infer a bound on its neighbors.

## First marked return

The Taylor recurrences in the original `flow.hpp` and real Picard test in `validate.hpp` apply at every point of the parameter cube. Lower rows use 210 panels and scalar values through order 19 plus the order 20 Lagrange enclosure. Upper rows use 175 panels and order 18 plus order 19. They carry the two additional derivatives at fixed time in $y_0,r$ starting with $\partial y_0/\partial y_0=1$ and $\partial\gamma/\partial r=1/6400$. For each fixed input the panel length $L/n$ is used after forming the fixed-time sensitivity equations. There is no derivative of the predicted $L$ in these jets.

On each panel the strict Picard inclusion gives existence and bounds for the solution and the carried sensitivities. The state bounds $-32<x<4,\ |H|<12,\ -30<y<0$ imply positivity in the original variables for $\gamma>0$. The initial sequence of panels with $H<0$ has $x$ strictly decreasing. Once this sequence ends, any panel that might contain $x=-1,H\le0$ starts a final sequence with $H<0$ required throughout. Every other intervening panel excludes the mark.

Write $U$ for the enclosure at time $L$, and $\mathcal F$ for the field including any sensitivity entries. The checker encloses the solution in a box $B$ throughout the time slab $L\pm\epsilon$ by strict inclusion
$$
 U+[-\epsilon,\epsilon]\mathcal F(B)\ \subset\ {\rm int}\,B .
$$
This gives a simultaneous forward and backward bound by first exit. The slab lies within $(12,15)$, reaches back less than one panel, and has $H<0$ and $F_x<0$ throughout. The lower endpoint of the printed `bracket_margin` is a lower bound for
$$
 \epsilon\inf_B(-F_x)-\sup_U|x+1| .
$$
Its positivity brackets an actual marked crossing. Monotonicity through the final descent gives uniqueness and the earlier panel test makes this the first marked return. The endpoints' physical times in the proof are obtained by multiplying scaled times by 128.

Adding $[-\epsilon,\epsilon]\mathcal F(B)$ to the models at $L$ covers their values at the true return time. There $x=-1$ exactly. The two fixed-time sensitivity columns $u$ are still carried unchanged by this substitution. Transversality and implicit differentiation give the actual returned derivatives in the two tangential rows of $u-Fu_x/F_x$.

The upper checks form the combinations $g_s=A-sC,\ p_s=B-sE$ **before** taking ranges, allowing all secant slopes $k=.52+[-.011,.011]$ as model error. The lower checks use directly $t_+$ and the excess $H_+-H-3(t_+-t)-.04(5.306-r)-.00248$. The lower endpoint of every excess is positive.

The `entry()` test uses integer intervals for the eight ratio and denominator bounds in Section 4 and for the sum of the first seven displacement bounds.

Finally, `asymptotic()` performs integer interval calculations on the decimal enclosures of speed, determinant, $B_0$ and augmented determinant copied from the fold block of `point.txt`. For $\pi$ it uses $16\arctan(1/5)-4\arctan(1/239)$ with each alternating sum through degree 17 and its first omitted term as the other endpoint. This identity follows from the angle addition formulas, since $\tan(4\arctan(1/5))=120/119$ and subtracting $\arctan(1/239)$ gives tangent one in the first quadrant.

This is a computer-assisted proof using the earlier headers. The sanitizer and byte comparisons are same-author checks. Independent mathematical and software review remain useful. No Lean verification is claimed.
