# How the finite exclusions are certified

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

This note supplies the global computational steps in [the theorem](THEOREM.md). The [fold and first-return calculation](CENTRAL.md) uses separate integer interval arithmetic. Neither numerical integration of a representative trajectory nor agreement of two implementations would by itself certify a region. The proofs below use enclosures valid for **every** point of each closed box. See [the reproduction commands](README.md) and [the eight inherited headers](prior.sha256).

## 1. Domain and order of implication

Use the notation of [CONTACT.md](CONTACT.md). Both programs cover the following sets, including all endpoints, with a third coordinate $q=40000\gamma\in[10907/128,171/2]$.

| Surface | First two coordinates | State $(x,H,y)$ |
|---|---|---|
| Admissible contact | $[-143,-28]\times[-52,128]$ | $(A,B,-28)$ |
| Maximum | $[-.625,9]\times[-28,-5.5]$ | $(A,32768e^B+me^A,B)$ |
| Mark | $[-7,-4.5]\times[-2,.5]$ | $(-1,A,B-9.278201+.746365(A+6.015575))$ |

The contact proof is unconditional on any maximum or mark calculation. The maximum test takes $A=M$ and may exclude contact. It may only use the cap $M\le3.375$ when the upper edge of the current box implies it. After the maximum conclusion the marked test may use $M\le3.375$, $y\ge-28$ everywhere and the existence of a mark with $Z\le-5$.

In [cover.cpp](cover.cpp) the first seven outer roots split the maximum interval at $1,2,3,4,5,6$ and the last three split the contact height $B$ at $-8,9$. The ten marked roots split $H$ in quarters. [recheck.cpp](rescaled/recheck.cpp) uses the same outer grid and different internal marked boundaries, in sixteenths. Each box that fails a sufficient test is split in half on one axis, visiting both closed children. Both programs stop with an error on any unresolved box at depth 36. Budget stops and rejected steps cannot certify a leaf. The choice of dimension, duration, projection time or goal for a comparison can affect efficiency only.

All boundaries are on the $2^{-7}$ grid, so at depth 36 even the centers and half-widths lie on $2^{-44}\mathbb Z$. Since $2\cdot143\cdot 2^{44}<2^{53}$, the primary binary64 subdivisions and endpoint sums are exact. The other implementation uses signed integer endpoints scaled by $2^{44}$, exact equal splits, opposite child order and integer weight accounting. In either tree each leaf of depth $d$ contributes $2^{36-d}$ to the required mass $2^{36}$ per root. Counts fit in unsigned 64-bit integers. For the primary calculation [verify.py](verify.py) independently reconstructs the full binary tree over this integer grid, checking the codes, guards implied by the box, cardinalities, volume and SHA-256 of the tree. The second calculation checks its own full traversal and reports the leaf histogram, maximum depth, split and work counts. Its transcript contains summaries, with no claim that a saved tree proves a differential inequality. Both programs must be rerun to reproduce their conclusions. For each implementation the sum of the outer volumes in these coordinates is

$$
 (171/2-10907/128)\big[(77/8)(45/2)+115\cdot180\big]
 =12382605/2048.
$$

The marked volume is $(171/2-10907/128)(25/4)=925/512$. Overlaps on boundaries are harmless. The lower part of this box extends below the right fold. Only the predecessor, never the one-sided sign of the local drift, is claimed there.

## 2. Enclosure arithmetic

The primary implementation uses [peak.hpp](../first-loss/peak.hpp) and [exit_check.hpp](../first-loss/exit_check.hpp) with the [earlier arithmetic proof](../first-loss/ARITHMETIC.md). The [rescaled cubic arithmetic](../upper-strip/rescaled/cubic.hpp) uses a generated convolution and a different ordering of the 20 coefficients, as in [the earlier rescaled check](../upper-strip/rescaled/README.md). Here we give details and the changes of bounds. All three normalized inputs range over $[-1,1]$ and the same inputs are used throughout a leaf. A state is a cubic polynomial model in those inputs plus a uniform absolute error. For each degree $i$, let $A_i$ denote the sum of absolute coefficients of degree $i$ and $L(A)=\sum_i A_i+r_A$. Multiplication keeps terms of total degree at most three and adds at least

$$
 r_A L(B)+r_B L(A)+A_3(B_1+B_2+B_3)+A_2(B_2+B_3)+A_1B_3
$$

to the error before rounding charges. The error-error product is counted twice. The real inverse in the first implementation uses the actual stored scalar $d$ and $S=1-dA$ with $\|S\|<1/2$. Truncating $1+S+S^2+S^3$ costs at most $2\|S\|^4$, covered by $2.01\|S\|^4$ before multiplying by $d$. The other flow has no denominator to invert.

Both calculations assume IEEE binary64, nearest rounding and gradual underflow, without excess precision, algebraic reassociation, fast math or fused contraction. These assumptions include the platform, flags and compiler. With $u=2^{-53}$ use the standard basic-operation bound $u$ times the absolute exact result plus $2^{-1074}$. On primary sums the allowance $16u$ times the enlarged mass covers the coefficient and radius errors. For products, retained terms cost at most $10u L(A)L(B)$ in relative-scale absolute error and the nonnegative omitted expression loses at most $82u L(A)L(B)$, as in [the coefficient count](../first-loss/ARITHMETIC.md). The $128u$ allowance retains at least $126u$ before subnormal errors. The rescaled operations use $64u$ and $512u$ with the same degree counts. Nonnegative degree sums and radius estimates take fewer than 25 rounding factors per path. Error floors of $10^{-260}$ and $10^{-235}$ respectively cover absolute subnormal losses. In the primary code an inflation adds slack to the existing radius. The added analytic errors also have their own slack, including in the section projection below. Endpoints include outward charges. Scalar bounds in [dynamic.hpp](dynamic.hpp) use one neighboring float up or toward zero on positive quantities. In particular a downward subtraction is used as a positive lower bound only with the required sign. The alternative uses the model operations for these comparisons. Logarithms and square roots used to choose trial points never certify success without a separate enclosure test.

For the point exponential on $[-50,12)$ divide by 64, use degree 20 and square six times. The alternative on $[-48,12]$ divides by 128, uses degree 18 and squares seven times. With reduced absolute argument at most $d$ and degree $n$, the Taylor error is at most $e^d d^{n+1}/(n+1)!$. A term of order $j$ in the nested evaluation carries at most $3j+1$ rounding factors. Summing the absolute errors using $(1+u)^{3j+1}-1\le2u(3j+1)$ gives the bound $2u(1+3d)e^d$ plus $10^{-300}$ for subnormal losses. Dividing by $e^{-d}$ and propagating through the squarings gives relative errors below $3\cdot10^{-13}$ and $10^{-12}$, covered respectively by $4\cdot10^{-12}$ and $2\cdot10^{-12}$ times the computed value. Below the cutoffs use zero with absolute radii $2\cdot10^{-22}$ and $2\cdot10^{-21}$. For a nonconstant argument use either the upper endpoint at sufficiently negative values or expansion about its constant term. The cubic exponential remainder for mass $v<1$ costs at most $e v^4/24<.12v^4$. For $G=128(e^{\gamma(x-y)}-1)$ at the start require the entire argument norm below $1/4$. Direct series of degrees 12 and 14 then have absolute remainders below $4\cdot10^{-16}$ and $1.2\cdot10^{-19}$. [bounds.py](bounds.py) checks the margins by rational arithmetic, including the side conditions connecting the exact fold to the rational section.

## 3. Signed time steps

Use reverse scaled time $s=-t/128$ and $D=1+mK$. The two velocities, here written in the same order, are

$$
 \frac{d(x,H,y)}{ds}=\left(\frac{K-H+mE}{D},mH-1+lE,-G\right),
 \qquad \frac{d(x,H,y)}{d\xi}=D\frac{d(x,H,y)}{ds}.
$$

On every possible compact invariant set $1<D<1+365/128$, so a complete trajectory is available in either parameterization. A proposed duration is a polynomial in the three inputs. Fixing the inputs makes this a signed constant $h$ during a normalized step $0\le t'\le1$. Even a duration changing sign on the box is legitimate. A failed guard either shortens the proposal, drops this optional test or causes subdivision. A skipped tiny step is the identity.

Here is the tube argument for [advance.hpp](advance.hpp) and [dynamics.hpp](rescaled/dynamics.hpp). Use $r\ge |h|$ and initial bounds $K_0,G_0,H_0,N_0$ for $K,|G|,|H|,|K-H+mE|$. A proposed width $w$ of $x$ and width $.5$ of $y$ give a cap $F$ on $E$ and $|\Delta E|$ throughout the tube, either by multiplying the initial bound by $1.65$ or $1.66$, or from one of six separately checked rows at very negative $x$. Use $I=204\gamma_{\rm hi}(w+.5)$ or $205\gamma_{\rm hi}(w+.5)$ for the change of $G$. The needed derivative bounds are

$$
 128e^{.25+.00214\cdot84.5}<204,\qquad
 128e^{.25+.0025\cdot72.5}<205.
$$

Write $R$ for the proposed width of $H$ and set $D_*=1$ for the first clock, $1+1.66m K_0$ for the second. Up to first exit, the following bound the absolute normalized velocities and the change in $K$ in the displayed order,

$$
 C_0=r D_*(G_0+I),\quad
 K_*=\alpha_0 K_0 C_0,\quad
 A_0=r(N_0+K_*+R+mF),\quad
 B_0=rD_*(1+m(H_0+R)+F).
$$

Here $2(e^{.5}-1)<1.4\le\alpha_0$, and $\alpha_0$ is $1.4$ or $1.41$. This bounds $|\Delta K|$ by the exponential secant. In the primary field the denominator of the first component is at least one. The tests require $A_0<.99w$, $B_0<.99R$, $C_0<.49$, or stricter in the second field. Even after the rounding losses below, these inequalities exclude first exit by integration. The intermediate states are enclosed for the whole step.

Let $a,b,c$ now denote the normalized velocities of $x,H,y$. At any intermediate base point their Taylor series induce

$$
 E'=Ea,\qquad K'=Kc,\qquad G'=\gamma(128+G)(a-c).
$$

Thus auxiliary coefficient $j>0$ uses convolution index $j-1$ divided by $j$. The coefficient of $H$ there is $b_{j-1}/j$. In the first field solve $Da=h(K-H+mE)$ for each coefficient, moving the nonconstant $mK$ convolution to the right. In the second field multiply the last two velocities by $D$ using full convolutions. Integrate velocity indices 0 through 11 or 0 through 12, respectively, dividing index $j$ by $j+1$.

The missing index is bounded at all intermediate points by the nonnegative recurrences in the two programs. Start with $F,K_0+K_*,G_0+I$, use absolute inputs and plus signs, replace $l$ by 1, and in the first field drop the division by $D\ge1$ in this upper estimate. For the second field the new $G$ coefficients use $\gamma\le1/400$. These estimates divided by 13 or 14 bound the state remainders by Taylor's theorem. Signed times do not change this argument.

Each nonnegative block (initializer, auxiliary or velocity row) takes fewer than 250 rounding factors along any path, including literals and the accumulated convolution. With the row floors the exact block on its stored inputs is at most $1+10^{-11}$ times the stored upper calculation. In particular all unprotected subnormal losses before a row floor are smaller than $10^{-300}$ after allowing for the bounded scalar factors in that block. To propagate the factor, take maximum exponents for sums, add exponents for products and charge one more per block. The [explicit recurrences](bounds.py) give exponents 49 and 66, hence cumulative factors below $1.000001$. This leaves slack in the tube tests and in the final remainder factors $1.01,1.02$.

For size control the guarded row masses are below $10^{34}$ and $10^{35}$, with initial velocity inputs below $10^9$ and $10^8$. Intermediate convolutions before each row guard have at most 14 terms. Including the second field's extra product and the inverse series in the first, the earlier $10^{160}$ bound suffices inside the flow recurrences. For other tests take mass enlarged to at least one. A product costs at most three times the product of masses, a sum at most $1.001$ times their sum. Initial state checks and the exponential cutoff give mass of $X$ below $2\cdot10^{50}$ in the primary test and $2\cdot10^{42}$ in the second. The degree-five primary energy expressions stay below $10^{280}$, including the reciprocal at a contact with denominator greater than $1/2$. For the second degree-seven estimate, the mass of $mX$ is below $2\cdot10^{40}$, and $3^6(2\cdot10^{42})^2(2\cdot10^{40})^5<10^{290}$. The full sums stay below $10^{294}$. These estimates and the guarded argument ranges leave room below binary64 overflow.

## 4. Reaching a mark and keeping time

[mark.hpp](mark.hpp) and [extra.hpp](rescaled/extra.hpp) may propose polynomial times of either sign to bring a trajectory near the section. Discarding the remainder **only on the proposed duration** chooses that polynomial as the actual duration for each input. All state errors remain. After the signed steps let $d$ bound $|x+1|$. The primary requires $d<.0699$ with $-8<H<-4$, $-12.89<y<-7.11$. The rescaled tests are tighter in $d,y$. By [CONTACT §5](CONTACT.md) a true nearby crossing has reverse time error at most $d/3.93$ and coordinate changes of absolute sizes at most $d/3.93$ and $3.5d/3.93$. Charging $d$ to each of $H,y$ and elapsed time is conservative. The final $x$ is set to $-1$ only at this step. Strict binary comparisons against a rounded decimal threshold on a binary64 endpoint imply the corresponding strict comparison with the exact decimal, by the adjacent floats.

For an earlier central mark, the primary lower clock adds a lower bound on the chosen duration in reverse time and the upper clock adds its norm, including signed steps, rounding outward after each addition. Optional failed projections restore the clock for further marked tests. The second clock accumulates duration $h$ in $\xi$ as a model with error increased by $1.67m K_0\|h\|$ per step. Indeed $ds/d\xi=1+mK$ and $K\le e^{.5}K_0$. This bounds the difference from elapsed reverse time, even on signed steps. The two tests use the final certified interval inside $(0,16.5)$. For transfers to a mark from a maximum or for strict comparisons no direction or elapsed time inequality is needed.

For section comparisons let $t_0=y+9.278201-.746365(H+6.015575)$ and write $h,v,Z,\mathcal L$ as in [the theorem](THEOREM.md). The independent rational checks from the seed and the tangency bounds give

$$
 |v-t_0|<.0000005,\qquad
 \Delta v=\Delta t_0-(k-.746365)\Delta H,\qquad
 0<k-.746365<.00000018 .
$$

The primary uses radii $.000002$ for the first and $.0000002\|\Delta H\|$ for the difference correction. For transfer it suffices that one branch evaluated with $t_0$ has upper endpoint below $-5-.000004$, since the largest slope is $7/4$. The second uses $.000000501$ for the individual errors. For a comparison it can also use both endpoints of the indicated slope correction, sufficient by affinity for each fixed choice of input variables.

To prove that the found mark has smaller $Z$, take any possible minimizing input branch $(d,c)$. A competitor $(d',c')$ has input difference

$$
 I=(d-d')v+c'-c .
$$

Its value at the found mark minus the proposed input minimum is $\Delta H-d'\Delta v+I$. For every input branch the code exhibits a competitor with either $I<0$ or $\Delta H-d'\Delta v+I<0$. The first inequality precludes this branch from minimizing at the input. At any actual minimizer the second therefore gives a strict decrease, including at ties. For a central predecessor the primary requires $-6.0755<H<-5.9556$, $|t_0|<.01599$. The alternative uses $|H+6.015575|<.05999$ and the same bound on $t_0$. Each implies $|h|<.06$, $|v|<.016$ by [the rational checks](bounds.txt).

## 5. Interpreting the leaves

Every leaf has one code. In the primary tree the codes are letters A through N, with digits 0, 1, 2 for internal split axes. Code 7 is unused. See [the first implementation](cover.cpp) with [comparisons](dynamic.hpp) and [descent](descent.hpp), and [the second](rescaled/recheck.cpp) with [comparisons](rescaled/criteria.hpp) and [section tests](rescaled/extra.hpp). A dash means the code is unavailable.

| Code | Contact | Maximum | Mark |
|---:|---|---|---|
| 1 | — | maximum violates (2) or (4) of CONTACT or $H<128$ | every branch gives $Z>-5$ |
| 2 | negative $H$ energy contradiction | $x>M$ | $x>3.375$ |
| 3 | $H$ outside necessary bounds | same | same |
| 4 | $y\ge-4.5$ | same | same |
| 5 | direct speed test | same | same |
| 6 | flight followed by speed test | same | same |
| 8 | forced flight to $y\ge-4.5$ | same | same |
| 9 | $x>0$, $f(x)>Z_0$ | — | — |
| 10 | — | $M\le3.375$, $y<-28$ | $y<-28$ |
| 11 | — | $M\le3.375$ and transfer to $\mathcal W$ with $Z\le-5$ | earlier central mark with certified elapsed time |
| 12 | — | near-peak contradiction with $M\le3.375$ | strictly smaller mark in $\mathcal W$ |
| 13 | — | — | near-peak contradiction |
| 14 | — | $y<-28$ with energy forcing an admissible contact | — |

The following details connect the algebra to [CONTACT.md](CONTACT.md).

* At a contact let $u=B-me^A$, $P=1+mu>1/2$, and $U_0$ be the polynomial upper bound on $Z_0$ in §3 there. Start with $M\le8.53125$. The primary can lower its bound from $M_0$ to $z$ by checking $e^z>U_0+1+M_0$. The alternative checks $e^z-z-1>U_0$ at $z\ge2$. Both follow from $f(M)\le Z_0$. If a trial $H<0$, then $\Phi(H)\le\Phi(X)\le f(M)\le Z_0$. Code 2 contradicts this using the lower bound on $\Phi(H)-\Phi(u)$ there. The primary uses $(H-u)/P$ directly. With $w=H-u,\ z=-mw$ the alternative clears $P^5>0$ and tests positivity of
  $$
    (A+1-e^A+u/500)P^5+wuP^4+w^2(P^3/2+zP^2/3+z^2P/4+z^3/5).
  $$
* For code 14 the lower estimate on $\Phi(X)$ is $X^2\sum_{j=0}^{d}(-mX)^j/(j+2)$ with $d=3$ in the primary and $5$ in the alternative. The missing part divided by $X^2$ has the continuous expression $(mX)^{d+1}\int_0^1 t^{d+2}/(1+mXt)\,dt\ge0$. The respective costs $.26$ and $.257$ charged for the clamp exceed $128/500$. Hence the comparison forces an admissible preceding contact, already excluded. No absolute convergence of the infinite series is needed.
* For a bound $M_0\ge\max(2,M)$, the primary uses the full table for $X>-L$ in CONTACT §1. The second may take a smaller positive integer $L<76$ only after checking $L^2/2>\max(4,f(M_0))$ by an upper enclosure. This suffices since $\Phi(-L)>L^2/2$ and $f$ is convex. In the marked stage $M_0=3.375$. For the flight test (7) the primary uses a trial upper logarithm only after certifying its exponential. Otherwise use $11/8$. The alternative can also use $\log(1+u)\le u(2+u)/(2+2u)$ for $u\ge0$, by integrating the chord bound for the convex reciprocal.
* The speed tests use $-28\le b<Y<-4.5$, $h_0\le126$ an upper bound on $H$, $k=32768 e^b>h_0$ and $R=(k-h_0)^2-2(1+mk)le^{M_0}>0$. Each program checks one of the two inequalities (8) by squaring the positive sides. The coefficient $1.39$ is enlarged to $1.3901$ or $89/64$. The upper bound $h_0$ persists through any preceding flight, as required. An unsuccessful proposal has no force.
* The near-peak comparison (9) requires $x>2$, $y<-10$, positive reverse speed and the cap. The alternative clears the positive factor $88D^2$. No lower bound on $y$ from the as yet unfinished maximum proof is used here.

Tests on a closed box use enclosing endpoints and sufficient inequalities only. The two implementations share the mathematical reductions, the local first-return theorem and the underlying floating-point assumptions. They give different traversals of the same domains. The [integer reconstruction](fixed/README.md) verifies the primary partition for both scalars using signed fixed-point enclosures. It treats all floating-point suggestions as untrusted. Its successful exclusion proof is independent of the accuracy of those suggestions. These checks provide no Lean certification.
