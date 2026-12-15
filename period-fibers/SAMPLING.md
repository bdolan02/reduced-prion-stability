# Sampling a solution near a fold

[bdolan02](https://github.com/bdolan02) · Computer-assisted mathematics with OpenAI Codex (GPT-6)

Fix the [example rates and $p=0$](../interior-count/README.md) in [Gabriel's autonomous equations](https://doi.org/10.3934/mbe.2015.12.789). Use the time in the original equations, with $\mu=1$. [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) lies strictly between the two folds. We consider the mathematical flow alone.

**Continuous and discrete averages can have different behavior.** All continuous-time averages of continuous observables converge by the [classification](../interior-count/DYNAMICS.md). For any fixed observation interval $d>0$, ordinary empirical measures of $\Phi_{nd}(b)$ also converge for every $\gamma>0$ and every positive initial state $b$ with just the following exceptions.

* The exponent must be one of the two folds. The ratio $d/T$ to its least period must be rational.
* The initial state must be in the nonempty open basin of **algebraic** approach to that cycle. Points on the cycle and those approaching it exponentially have convergent sampled measures.

Both conditions together are necessary and sufficient for failure. In every such case the sampled states accumulate on the whole cycle. We give all limiting empirical measures, including their dependence on the rational denominator. Weighting sample $n$ by $1/n$ restores convergence. In particular a single set of observation intervals of full Lebesgue measure works for ordinary convergence at **all** exponents and initial states. The omitted intervals form the countable dense union of the positive rational multiples of the two fold periods.

A separate question asks which exponents admit a cycle sampled at a rational fraction of its period. Sections 5–7 count these exponents with a denominator bound. At $d=1700$ and denominator at most $1000$ we obtain **157,868 distinct exponents**. All are strictly between the folds, so these rational coincidences give convergent sampled averages.

## 1. Phase at late times

Use a parametrization $c(t)$ in flow time on a limiting cycle of least period $T$. For hyperbolic cycles, every convergent orbit approaches one translate exponentially. This follows on the local stable set of the fixed point of the first return by hyperbolicity, then by summing the exponentially small return-time errors. The same summation applies to exponential approach at either fold.

For algebraic approach write $D$ for the time drift of [the lower fold](../fold-threshold/DELAY.md) or [the upper fold](../right-recovery/DELAY.md). Its [lower](../fold-threshold/delay.txt) and [upper](../right-recovery/delay.txt) enclosures give, respectively,
$$
        486.83100140<D_-<486.83100142,\qquad
        420.52361495<D_+<420.52361496 .
$$
Here $D$ denotes a time coefficient, distinct from the determinant in the [period theorem](README.md). For all exponential approaches put $D=0$. In either case for some constant $\theta$,
$$
       \Phi_t(b)=c(t-D\log t+\theta)+O_b((\log t)/t).                  \tag{1}
$$
Indeed, on the slow side the successive late crossing times are $t_j=jT+D\log j+C_b+O_b((\log j)/j)$, with section distance $O(1/j)$. For $t_j\le t<t_{j+1}$ compare to $c(t-t_j)$ starting at the mark. Smooth dependence on each bounded return arc gives an error $O(1/j)$. Substitute $\log j=\log(t/T)+O((\log t)/t)$ to obtain (1).

## 2. All subsequential distributions

Allow more generally observations at
$$
             t(n)=nd+\ell\log n+c_0+o(1),\qquad d>0 ,
$$
ignoring any finite prefix before time zero. Define $E=D-\ell$. Let $\mu_N$ give mass $1/N$ to each of the first $N$ observations, counting multiplicities. A discarded finite prefix can be filled by arbitrary fixed trajectory points. For an orbit approaching equilibrium the limit is the point mass there. Otherwise (1) gives the phases
$$
             nd-E\log n+\beta+o(1)\pmod T,\qquad
             \beta=c_0+\theta-D\log d .                              \tag{2}
$$
Here and below the limiting measures on phases are pushed forward by $c$. Uniform measure on the phase circle means normalized time on the cycle.

* If $d/T$ is irrational, $\mu_N$ converges to uniform measure. For a nonzero Fourier index $k$, the partial sums of the geometric factor $\exp(2\pi i knd/T)$ are bounded. Summation by parts against $n^{-2\pi i k E/T}$ gives $O_k(1+\log N)$ before normalization. Equation (2) adds $o(1)$ after normalization. Trigonometric approximation proves the assertion.
* Suppose $d/T=m/q$ in lowest terms. Let $J$ be uniform on $\{0,\ldots,q-1\}$, independent of a standard exponential variable $Y$ with mean one. Write
$$
     \nu_\alpha=\operatorname{Law}\left(c(\alpha+TJ/q+EY)\right).
$$
For $E=0$, $\mu_N$ converges to $\nu_\beta$. For $E\ne0$, its limit set consists of all $\nu_\alpha$, parametrized without duplication by $\alpha$ modulo $T/q$. More precisely, for any continuous test $g$ on the state space,
$$
             \int g\,d(\mu_N-\nu_{\beta-E\log N})\longrightarrow0 .    \tag{3}
$$

To see (3), in each residue class modulo $q$ use $n/N$ as a Riemann variable on $[\epsilon,1]$. On this interval the test
$g(c(\alpha+TJ/q-E\log x))$ is uniformly continuous in both $x$ and the translation on the compact circle. Multiplication by $m$ permutes the classes. The fraction omitted is at most $\epsilon+O(1/N)$ and the tests are bounded on the compact trajectory closure and cycle. Let $\epsilon$ tend to zero. For uniform $X$ on $(0,1)$ the variable $-\log X$ has the required exponential distribution. This proves (3). The translating phase passes arbitrarily close to every residue modulo $T/q$ on subsequences because its increments tend to zero and its lift is unbounded and monotone when $E\ne0$.

The Fourier moments, in the convention using $\exp(2\pi i k t/T)$, vanish unless $q$ divides $k$. For those multiples they equal
$$
             \frac{\exp(2\pi i k\alpha/T)}{1-2\pi i k E/T}.
$$
The moment for $k=q$ proves distinctness, and the least-period parametrization embeds the circle. When $E\ne0$ each measure has full support on the cycle. For $E\ne0$, equation (3) shows that the ordinary average of an observable converges exactly when its average over $q$ equally spaced phases is independent of the starting phase. Indeed the exponential factor kills none of the surviving nonconstant Fourier modes. This is a version of the translated exponential phenomenon for logarithms modulo one, discussed for example by [Chuang Xu](https://arxiv.org/abs/1609.08207). The argument here uses the actual drift in the return time and allows both signs of $E$.

**One observation per period.** Take $d=T$, $\ell=0$ and a slow approach. Choose a smooth real observable equal to $\cos(2\pi t/T)$ on $c(t)$, extended by a tubular neighborhood and a cutoff. Its continuous-time average tends to zero. The sampled averages have the full interval $[-a,a]$ of subsequential limits, where
$$
     a=(1+(2\pi D/T)^2)^{-1/2}.
$$
The [rational checks](sampling.txt) give $.45153410<a<.45153412$ at the lower fold and $.58140908<a<.58140910$ at the upper fold.

## 3. Logarithmic averages

Normalize the weights $1/n$ by $H_N=\sum_{n\le N}1/n$. For $E\ne0$ these measures converge to uniform time on the cycle, for rational and irrational ratios alike. For $E=0$ they have the ordinary limits of §2 by summation by parts.

Here is a quantitative estimate for $E\ne0$. For real $z$ and real $\xi\ne0$,
$$
 \left|\sum_{n\le N}e^{2\pi inz}n^{-1-i\xi}\right|
             \le C\big(1+\log(2+|\xi|)+1/|\xi|\big)                  \tag{4}
$$
with an absolute constant. Write $R=1/\operatorname{dist}(z,\mathbb Z)$, taking $R=\infty$ at integers. Through $R$, replacing the exponential by 1 costs $O(1)$ in total. Sum trivially up to $1+|\xi|$ in this part. Above that threshold, comparison with the integral costs $O(1)$ by the integral of the absolute derivative, and the integral itself costs at most $2/|\xi|$. From $R$ to $(1+|\xi|)R$ use a harmonic sum, then use partial summation with the geometric sums bounded by $O(R)$. This proves (4), also if any part is empty.

Apply (4) with $z=kd/T$, $\xi=2\pi k E/T$ to each nonconstant Fourier term of a Lipschitz test on the cycle. These bounds sum absolutely after multiplication by the Fourier coefficients. Indeed their squares weighted by $k^2$ sum to a bounded multiple of the squared Lipschitz constant by the $L^2$ derivative bound. Use Cauchy–Schwarz and $\sum_{k\ge1}(\log(2+k))^2/k^2<\infty$. The error in (1) is summable with the additional weight $1/n$, and the $o(1)$ in the observation times contributes $o(H_N)$ before normalization.

Use the distance $W_1$ given by the supremum of differences of averages over real 1-Lipschitz tests with Euclidean distance on states. For $E\ne0$ and observations at $nd+\ell\log n+c_0+O((\log n)/n)$, the weighted error in $W_1$ is $O(1/\log N)$. In particular, on a slow approach with ordinary sampling this bound is uniform for $d$ in any compact subinterval of $(0,\infty)$. No arithmetic condition on $d/T$ is required. The order is sharp there. Use distance to the cycle as the test. The slow trajectory never lies on the cycle and even one fixed positive term gives a lower bound of this order. On a compact range of positive $d$ the first term has a positive minimum.

## 4. Sharp rates at a rational ratio

In this section use a slow approach to a fold and a rational $d/T=m/q$. Let
$$
       t(n)=nd+\ell\log n+c_0+\rho\,(\log n)/n+O(1/n).
$$
Let $J_t$ be the positive logarithmic coefficient in the [settling-time transition law](../right-recovery/TRANSITION.md) on the side of the fold where all trajectories go to equilibrium. The same coefficient controls a higher-order term *at* the fold. With $E=D-\ell$ and the phase constant of §2, the state at $t(n)$ differs by $O_b(1/n)$ from the point of phase
$$
       nd-E\log n+\beta+K\,(\log n)/n,\qquad
       K=\rho-\frac{D(2J_t+\ell)}d .                                 \tag{5}
$$

**Derivation.** Use the smooth local coordinates $(U,v)$ of [the transition proof](../right-recovery/TRANSITION.md#1-path-reduction), also constructed in [the lower profile argument](../fold-threshold/PROFILE.md). At zero parameter displacement its estimates give
$$
 \begin{aligned}
 U_{j+1}-U_j&=A U_j^2+A_3 U_j^3+O(U_j^4+|v_j|U_j^2),\\
 |v_{j+1}|&\le q_0|v_j|+C_0U_j^2,\quad 0<q_0<1,\\
 t_{j+1}-t_j&=T+P_u U_j+O(U_j^2+|v_j|).
 \end{aligned}
$$
Here $A>0$, $|U_j|\asymp1/j$ with $U_j<0$, $D=-P_u/A$ and
$$
             2J_t=T(1-A_3/A^2)-D.
$$
The normalization of the neutral direction is the same at both ends, with unit first component in the section. The stable estimate gives $v_j=O(j^{-2})$ by splitting the geometric sum at $j/2$. For $w_j=-1/U_j$,
$$
        w_{j+1}-w_j=A+(A^2-A_3)/w_j+O(j^{-2}).
$$
Sum first to obtain $w_j=Aj+O(\log j)$. Substitute this into the reciprocal term. The error $O((\log j)/j^2)$ is summable, so with $b_0=1-A_3/A^2$,
$$
         w_j=Aj+A b_0\log j+O(1),\qquad
         t_{j+1}-t_j=T+D/j-D b_0(\log j)/j^2+O(j^{-2}).
$$
Since $\sum_{k\ge j}(\log k)/k^2=(\log j)/j+O(1/j)$,
$$
           t_j=jT+D\log j+C_b+D b_0(\log j)/j+O(1/j).
$$
For $t_j\le t(n)<t_{j+1}$ one has $j=(nd-E\log n+O(1))/T$. Substitute in $t(n)-t_j+jT$ and use $Tb_0=2J_t+D$. The bounded-arc comparison from §1 proves (5).

**Drifting case.** If $E\ne0$, the approximation in (3) is sharp in order,
$$
                 W_1(\mu_N,\nu_{\beta-E\log N})
                         \asymp_b (\log N)/N .                       \tag{6}
$$
Constants here and in the next paragraph can depend on the observation schedule. For the upper bound normalize 1-Lipschitz tests to vanish at one cycle point, so they are uniformly bounded on the relevant compact set. Replace $-E\log n+K(\log n)/n$ by $-E\log\psi(n)$ with $\psi(x)=x-(K/E)\log x$ for large $x$. The difference is $O((\log n)^2/n^2)$. Together with (5) this costs $O(\log N)$ before normalization. In each class modulo $q$, compare the new sum to $1/q$ times the integral over a fixed late starting point through $N$. Variation on a class interval of length $q$ is $O(q/x)$, giving total error $O_q(\log N)$ over all classes. In each integral substitute $y=\psi(x)$. The inverse Jacobian is $1+O(1/y)$ on the late tail and the upper endpoint changes by $O(\log N)$. Returning to the range $(0,N]$ costs $O(\log N)$, including the bounded initial interval. Rescaling $y$ by $N$ now gives exactly the translated law in (3). For the lower bound use distance to the cycle. The distances of late sampled states are bounded below by a positive multiple of $1/n$, whereas every $\nu_\alpha$ is supported on the cycle.

**Corrected observations.** For $\ell=D$ the limit is the equal-weight grid $\nu_\beta$. If $K\ne0$ the $W_1$ error is of order $(\log N)^2/N$. If $K=0$ it is of order $(\log N)/N$. For the upper estimates compare each point to its grid point using (5) and allow a rounding error $O(q/N)$ for the weights. If $K\ne0$, distance to the finite set of grid points is at least a positive multiple of $(\log n)/n$ for all sufficiently large $n$. Indeed $c$ has nonzero velocity at each grid point and the $O(1/n)$ state error is smaller in order. If $K=0$ use the distance to the whole cycle as before. Thus the choice
$$
                  \ell=D,\qquad \rho=D(2J_t+D)/d
$$
removes both logarithmic phase terms. The remaining order is forced by transverse approach. Taking only the first correction $\ell=D$ and $\rho=0$ has the larger error since $J_t,D>0$.

More precisely for $E=0$,
$$
 W_1(\mu_N,\nu_\beta)
  = \frac{|K|}{2q}\sum_{j=0}^{q-1}|c'(\beta+jT/q)|\,
                      \frac{(\log N)^2}{N}+O_b((\log N)/N).
$$
For late observations with a given residue the designated grid point is the closest, since the grid is finite and its points are distinct. Taylor expansion gives the distance as $|K|\,|c'(\beta+nd)|(\log n)/n+O_b(1/n)$. The mean distance to the grid lower bounds $W_1$. Matching each late point to its designated point gives the upper bound with $O_b(1/N)$ cost for a finite prefix and the $O(q/N)$ imbalance in the residue weights. The periodic speed sequence minus its mean has bounded partial sums. Summation by parts against $(\log n)/n$ therefore gives bounded error before division by $N$.

## 5. Resonant cycles along the entire line

An exact resonance means $d/T=m/q$ with $m,q$ relatively prime positive integers. For fixed $d>0$ the exponents admitting a resonant cycle form a countable dense subset of the closed fold interval. Indeed the [inverse theorem](README.md) gives at most two exponents per ratio and strict monotonicity of each period arc on both sides of its sole extremum. Every open subinterval of exponents therefore includes a resonance. At interior exponents the sampled measures always converge. Failure requires the additional slow approach at a fold in the opening statement.

Count pairs $(\gamma,\text{cycle})$, with phase and repetition identified. Set $a=T_{\rm lo}(0), b=T_{\rm hi}(0)$, and let $n(t)$ be the [least-period count](README.md#1-the-period-on-each-loop). For $q\le Q$ the count is
$$
 \sum_{q=1}^{\lfloor Q\rfloor}
 \ \sum_{\substack{qd/b\le m\le qd/a\\ \gcd(m,q)=1}} n(qd/m)
       = \frac{6d}{\pi^2}(1/a-1/b)\,Q^2+O_d(Q\log(2Q)).
$$
A single exponent could contribute two different cycles. At most two fractions correspond to the two extremes, and all other admitted fractions give two pairs each. The number of integer pairs in the sector up to denominator $X$ without coprimality is $d(1/a-1/b)X^2/2+O_d(X)$ for $X\ge1$, by summation of interval lengths. Möbius inversion on the common divisor then gives the formula by $\sum_{j\ge1}\mu_{\rm ar}(j)/j^2=6/\pi^2$, where $\mu_{\rm ar}$ is the arithmetic Möbius function. The discarded tail costs $O_d(Q)$ and the summed rounding errors cost $O_d(Q\log(2Q))$. The same argument on any subinterval of $d/T$ gives uniform limiting distribution of that ratio within $[d/b,d/a]$ when pairs are counted this way.

For example $d=1700$ gives the following [exact finite counts](sampling.txt). The three central columns count reduced ratios, classified by the two orbit types in order of increasing exponent. There is no equality at a fold or period extremum for these denominator bounds.

| Maximum denominator | Two attracting | Attracting and saddle | Two saddles | Total pairs |
|---:|---:|---:|---:|---:|
| 1 | 0 | 1 | 0 | 2 |
| 10 | 2 | 1 | 4 | 14 |
| 100 | 43 | 603 | 144 | 1,580 |
| 1,000 | 4,367 | 60,184 | 14,383 | 157,868 |

The first row consists of the [two directly enclosed solutions](examples.txt) of least period 1700. The quadratic coefficient is strictly between $.1577495515$ and $.1577495516$.

**Reproduction.** Run `python3 -I -B period-fibers/sampling.py` from the root using Python 3.9 or newer. The [script](sampling.py) checks the hashes of the two drift inputs and the [fold](../fold-connection/periods/periods.csv) and [extremal](../fold-connection/periods/stationary.out) periods. It uses rational arithmetic and the alternating series with the next term for $\pi=16\arctan(1/5)-4\arctan(1/239)$. For all 1,000 denominators it places the four scaled reciprocal endpoints strictly between consecutive integers before counting by the Euclidean algorithm. The counts rely on the preceding periodic and global verifications. The sampling laws in §§1–4 for a slow approach use only the corresponding fold analysis, including the certified drift and cubic coefficients.

## 6. Counting distinct exponents

For every fixed $d>0$ the same asymptotic in §5, **including its error bound**, holds with each exponent counted just once. For any $\epsilon>0$ the excess of pairs over exponents is
$$
                O_\epsilon\big((1+Q\sqrt d)^{1/2+\epsilon}\big).
$$
The estimate is uniform for $Q\ge1$, $d>0$. It bounds collisions where both cycles give reduced ratios with denominator at most $Q$. It does not assert that there are none. The method is the classical real determinant argument of Bombieri and Pila, adapted to rational points as in [Beshenov, Bilu, Bilu and Rath, §§2–3](https://doi.org/10.4171/EMSS/10). We give the details because the two coordinates have separate denominators and we need a nondegeneracy test for this particular family.

**The two periods as analytic functions.** Use the [signed circle](../fold-connection/surface/README.md#4-global-coordinates-on-this-component) at zero height, with
$$
      (u,v)=\sqrt{s_m}(-\sin t,-\cos t).
$$
The period $P(t)$ is real analytic and $2\pi$-periodic. Indeed the vector field is real analytic on the positive domain, so the finite-time flow, the nonsingular shooting graphs and the fold graph have local analytic extensions. For each signed square root in the circle coordinates the radicand is an analytic function times the square of the transverse coordinate. The factor is positive at its zero section by the nondegenerate second derivative, as in the disk proof. Taking its positive square root and inverting the resulting analytic chart proves the assertion also at the joins. For $0<t<\pi$, $P(t)$ and $P(-t)$ are the attracting and saddle periods at the same exponent. This parametrizes the open exponent interval once since $v$ increases strictly. At $0,\pi$ the periods coincide and only one cycle is counted.

**A finite nondegeneracy test.** For
$$
                 X(t)=1/P(t),\qquad Y(t)=1/P(-t)
$$
there is no polynomial identity with degrees at most three in each variable except the zero polynomial. To prove this, first use the centered periods $x=(P(t)-1700)/200,\ y=(P(-t)-1700)/200$. The [exact script](sampling.py) tests the sixteen monomials $x^i y^j$, $0\le i,j\le3$, at sixteen angles. It uses [joint period enclosures](../fold-connection/periods/periods.csv) on the zero level. Row code $k$ for $0\le k<102$ takes the attracting entry first. Code $102+k$ reverses those two entries by using angle $-t$. The endpoint codes use the common fold value. This samples genuine pairs at common parameters.

Write $M$ for the evaluation matrix at the box centers and $M+R$ for any allowed values. A checked rational left inverse $B$ satisfies $BM=I$. A bound for the row sum of $|R|$ in a box of radii $\delta_x,\delta_y$ follows by summing
$$
 (|x|+\delta_x)^i(|y|+\delta_y)^j-|x|^i|y|^j
$$
at the center over the sixteen monomials, by the binomial theorem. Multiplication of this column of bounds by the entrywise $|B|$ gives $\|BR\|_\infty\le0.47733582<1$ by the [check](sampling.txt). Thus $M+R$ is invertible. Any identity on the open arc extends around the whole circle by analyticity. Inverting the periods, clearing the two cubed denominators and making invertible affine changes preserves nonzeroness and these degree bounds. This proves the claim for $X,Y$.

In fact the monomials $X^iY^j$ for $0\le i\le3,\ 0\le j\le m$ are independent for **every** positive integer $m$. If an identity existed, some nonconstant irreducible factor $F$ would vanish identically since real analytic functions on an interval have no zero divisors. Neither variable alone can have such a relation, since both are nonconstant. The reflected polynomial $F(Y,X)$ would also vanish, by $t\mapsto-t$. Two nonassociate irreducible plane polynomials depending on both variables cannot both vanish along this parametrized arc. Indeed they would be relatively prime over the field of rational functions in the first variable by Gauss's lemma. A Bézout identity in the second variable, after clearing denominators, would give a nonzero polynomial in $X$ vanishing identically. Hence the two polynomials are associates and $F$ has equal degrees in the two variables. Both degrees are at most three, already excluded.

**A short interval bound.** Fix $m\ge3$ and set $n=4(m+1)$. Any nonzero combination of the $n$ analytic monomials has a uniformly bounded number of distinct zeros on $[0,\pi]$. Normalize the coefficient vector to length one. At every angle some finite derivative, allowing order zero, is nonzero by independence and analyticity. It stays nonzero on a product of a coefficient neighborhood and an angle interval. Use finitely many such products by compactness. Rolle's theorem bounds the number of zeros in each applicable interval by its derivative order.

Take $n$ distinct angles of collisions in an interval of length $h$. The absolute determinant of the monomial evaluations in $X,Y$ is at most $C_m h^{n(n-1)/2}$. Indeed, order the angles and replace the rows by the successive divided differences on the first $1,\ldots,n$ nodes. The row operation divides the determinant by the Vandermonde product. The new entries are bounded by the derivative bounds through order $n-1$ divided by the corresponding factorials. At a collision $dX$ and $dY$ are rationals with denominators $q_1,q_2\le Q$. Multiplying the columns by $d^{i+j}$ and each row by its $q_1^3 q_2^m$ gives an integer matrix. Its determinant in absolute value is therefore at most
$$
           C_m h^{n(n-1)/2}(Q\sqrt d)^{n(m+3)}
$$
because the column exponents sum to $n(m+3)/2$. Choose
$$
 h=c_m(1+Q\sqrt d)^{-2(m+3)/(4m+3)}
$$
with $c_m$ sufficiently small. The resulting integer has magnitude below one. Thus all these determinants vanish. Even if the interval contains fewer than $n$ points, all its collision rows lie in a proper linear subspace. The preceding zero bound now gives $O_m(1)$ collisions per interval. Covering $[0,\pi]$ proves the estimate by taking $m$ large enough depending on $\epsilon$.

For fixed $d$ the limiting distribution of the distinct exponents is the equal mixture of the two images of the uniform distribution on $[d/b,d/a]$ by the smaller and larger inverse exponents at period $d/x$. Indeed the two inverse branches extend continuously to the endpoints by the [inverse formula](README.md). Apply the ratio distribution in §5 separately to each branch. Counting each exponent once removes a negligible fraction by the preceding bound.

**Which observation intervals allow collisions?** As the denominator bound varies, a collision can occur only where $P(t)/P(-t)$ is rational, and at such an interior exponent it occurs for exactly the positive rational multiples of $P(t)$. The ratio is analytic, equals one at the endpoints and is greater than one inside by the [strict period comparison](../fold-connection/QUANTITATIVE.md). Thus every fixed rational value has finitely many preimages on $[0,\pi]$, and the range contains an interval. The observation intervals admitting a collision therefore form a countable dense set. This gives no decision for a specified interval with unbounded denominators.

## 7. Exact separation in the finite example

**All 157,868 pairs in the last row of §5 have distinct exponents.** Thus the last column also gives the number of exponents for all four rows. This finite fact for $d=1700$ does not decide the unbounded denominator question.

Here is a certificate by strict crossings. It uses the [existing marked disk](../fold-connection/surface/README.md), so the lower bound is independent of both the global count and the inverse theorem. The upper bound on the disk uses the inverse count. To exclude additional exponents from any other cycles we use the [global theorem](../interior-count/README.md).

**Counting on disjoint open intervals.** Use the two continuous functions $T_A,T_S$ on the closed fold interval, assigning both the fold value at each end. Form the distinct rational levels $1700q/m$ with $q\le1000$ and $m,q$ coprime positive integers in the open period range $(1400,2000)$, which contains the entire possible range. The script searches $m\le 2q$, enough since $1700/1400<2$. On any open subinterval, let $a$ and $s$ count levels strictly separated by the endpoint enclosures on the respective branch. The intermediate value theorem gives at least $\max(a,s)$ distinct exponents inside this open interval. Indeed, even on one branch different levels require different exponents. This bound needs no monotonicity or assumption about rational coincidences.

We add this lower bound over a partition. The initial interior cuts are decimal approximations to the two period extrema. Only their order and certified period bounds at the actual cuts matter. We split an interval further when $a,s$ are both positive. We keep a split if the two counts add separately to their parent counts. The script rounds level locations down in units of $10^{-16}$ and sample bounds outward. It only counts a strict gap between integers at this scale, which implies a true strict gap. At the two folds use the period bounds in [the sample table](../fold-connection/periods/periods.csv). The first and last integer tags in the [transcript](separate.txt) are the inward bounds on their locations in $r=6400\gamma$ coordinates, in units of $10^{-18}$. The actual endpoint samples remain the two folds. All rational interior cuts are strictly between the tags.

**Common parameter samples.** At a fixed rational $r$ use the [surface polynomials](../fold-connection/surface/tiles.txt) in the normalized horizontal and vertical coordinates $u,v$ of a tile. The vertical coordinate increases with $H$. For each of the predicted scaled periods $L$ and heights $s$ the uniform error is at most $10^{-8}$ times the upper endpoint of the [printed correction ratio](../fold-connection/surface/tiles.out) on that tile. Indeed [the correction calculation](../fold-connection/surface/patch.hpp) bounds every component of the displacement divided by $10^{-8}$, and [the formatter](../periodic-fold/validate.hpp) rounds the upper bound up. This is the computed correction before it is compared with $1/2$ in the [disk proof](../fold-connection/surface/tiles.cpp).

The script specializes the polynomials by integer arithmetic. If $u=n/d_0$, with $d_0>0$, $v=j/V$, $V=2^{42}$, a monomial with stored integer coefficient $z$ at powers $(i,k)$ contributes
$$
      z n^i d_0^{8-i} j^k V^{8-k}
$$
in units of $1/(10^{17}d_0^8 V^8)$. This is the common denominator in the checks. For a printed upper endpoint $e/10^7$ the error in these units is $100e d_0^8 V^8$.

The fold predictor suggests a starting point only. Every accepted sample has two strictly ordered, disjoint brackets in $H$. Each is within one closed tile, with strict opposite signs for $s$ after including the entire error. The lower bracket contains the attracting root, the upper the saddle root, since there are exactly two on the disk. For the period use the predictor at the bracket midpoint rounded down on the $j$ grid. Add its full error and the maximum displacement in $j$ times the absolute derivative bound for the integer polynomial $\sum_k c_k j^k$,
$$
                  \sum_{k=1}^8 k|c_k|V^{k-1}.
$$
Multiply the scaled period interval by $128$. Lack of separation can only discard a cut or require further work.

**The two close pairs.** The general tile bounds alone did not settle two small intervals. The following strict comparisons at common cuts suffice there.

| $r$ | $T_A$ compared to its level | $T_S$ compared to its level |
|---:|---:|---:|
| $12.396550842$ | $<359125/188$ | $>71230/41$ |
| $13.63484168218$ | $>296480/157$ | $>62300/33$ |

At the second cut the two period graphs pass their respective levels in opposite directions. The crossing count uses the endpoint comparisons on **both** sides of each cut.

For these two cuts the [direct check](separate.cpp) at $s=0$ uses separate cubes in $(H,y,L)$ of radius $10^{-16}$ with the printed decimal centers in the code. The [two-direction enclosure](../fold-connection/enclose.hpp) uses 303 panels, order 34 and the unmodified [shooting jets](../fold-connection/jets.hpp). Mode zero gives the center residual. Mode two gives the two initial-value columns and the time column, enclosing every mean derivative on the cube. The determinant is separated from zero and the three Cramer corrections are strictly inside the radius. Existence and uniqueness follow by the [mean derivative argument](../fold-connection/README.md#3-continuation-joins-and-uniqueness-in-the-verified-neighborhoods). The test also places the cubes strictly inside their chart tiles and within the $10^{-8}$ predictor band, so the roots belong to the same surface. The respective one-based tile indices are $625,637,691,691$. The determinant signs and the full period enclosures are in the transcript.

**Reproduction.** Run the following with the [same dependencies](README.md) as the period theorem.

~~~sh
python3 -I -B period-fibers/separate.py
~~~

The [script](separate.py) needs no saved search tree. It reconstructs all the cuts, checks the four cubes and prints the [deterministic counts and checksum](separate.txt). The run uses 156,794 ordinary trial cuts with 52 discarded, in addition to the two special cuts and the initial partition. The maximum subdivision depth is 33. The final lower bound is 157,868, equal to the pair count. The optional flag `--guard` instruments the C++ check.
