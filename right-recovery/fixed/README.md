# Checking the complete global calculation with integers

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

This is an additional proof route for the finite exclusions in [the recovery theorem](../THEOREM.md) and [the exact count on the other side](../PAIR.md). It adapts the [earlier integer check](../../fold-threshold/fixed/README.md). The geometry of the section, the contact and maximum arguments and the local returns are proved in the accompanying mathematical notes. No correctness assumption about a floating-point trajectory is needed for a successful integer check.

From the companion repository root with a C++20 compiler supporting signed 128-bit integers and Python 3.9 or later, run

~~~sh
python3 -I -B right-recovery/fixed/verify.py --jobs 2
~~~

To avoid generating the search trees twice, run the following pair of commands instead. The first creates a new directory. The second reads only the small trees there and verifies their identifiers before recomputing the actual enclosures. A platform difference in the proposal generator can prevent reproduction, even when all decisions of a given partition have an integer proof.

~~~sh
work=$(mktemp -d)
python3 -I -B right-recovery/verify.py --jobs 2 --save-trees "$work/trees"
python3 -I -B right-recovery/fixed/verify.py --jobs 2 --trees "$work/trees"
~~~

The first command using the main driver also requires GMP and GMPXX. See [the general guide](../README.md) for the include and library prefix and the additional joint-result checks.

## 1. The trusted computation

The [driver](verify.py) fixes 30 named roots. The [integer program](check.cpp) defines their exact endpoints in units $2^{-72}$.

| Names | Surface | $q=40000\gamma$ |
|---|---|---|
| 00–06 | Maximum | $[10907/128,171/2]$ |
| 07–09 | Admissible contact | $[10907/128,171/2]$ |
| 10–19 | Mark, scalar $Z$ | $[10907/128,171/2]$ |
| 20–29 | Mark, scalar $Z_2$ | $[10907/128,2727/32]$ |

The other two coordinates are the primary closed rectangles of [VALIDATION §1](../VALIDATION.md). Each starting coordinate is an affine polynomial on a normalized closed cube, with constant equal to the exact midpoint and one nonconstant coefficient equal to the exact half-width. The three directions have coefficient numbers 1, 2 and 10. The physical state is reconstructed at the start of every leaf. The [reader](reader.hpp) divides the third coordinate by 40000 with an error bound and checks $.00213<\gamma<.00214$.

The proposed binary trees are split at complete subtrees with at most 4,096 terminal boxes per task. The path alphabet is a,b for the lower and upper half along the first axis, c,d for the second, e,f for the third. Starting from all paths of a root, the scheduler repeatedly requires two siblings from the same axis and replaces them by their parent until just the empty path remains. This proves that no part of any root can be skipped or counted twice in its interior. The integer program reconstructs the exact box from each path. Inside this box it checks its own entire proposed tree by recursion, enforcing integral bisections, lower and upper children, maximum total depth 36, legal codes, exact end of input, and mass $2^{36-d}$ at the root of a task of path length $d$, using leaf weight $2^{36-\mathrm{depth}}$. All parts must succeed. The [transcript](cover.txt) reports parent totals and depth, including the path prefix. The histograms are compared to those of the primary solver. Those counts and digests are consistency checks only.

[export.py](export.py) builds an instrumented copy of the search. [suggest.cpp](suggest.cpp) uses the split tree to visit only proposed leaves and passes the data through a bounded pipe. No rejected trial or intermediate state is evidence. A suggestion consists of

* an ASCII digit 0, 1 or 2 for an internal split, or a letter A through N for a terminal comparison,
* at a leaf, four signed 64-bit integers in units $2^{-44}$ for proposed $M_0,L,b,Y$, followed by a 32-bit unsigned move count,
* at each move a byte 0 for four coefficients (constant and linear) or 1 for all twenty coefficients, each signed 64-bit in units $2^{-59}$. Missing coefficients are zero.

The native byte order is used by both processes on the same machine. Each move is an exact proposed time polynomial, of either sign, in reverse scaled time. None of the flow radii, end states, event times or success flags are supplied. The checker and the proposal process must both exit successfully. Bad proposals can cost time or prevent acceptance.

## 2. Integer enclosure arithmetic

The lattice unit in [grid.hpp](grid.hpp) is $1/Q$, $Q=2^{72}$. For $B=2^{36}$, write $x=aB+c$ and $y=bB+d$, $0\le c,d<B$. The exact downward product in grid units is

$$
 \lfloor xy/Q\rfloor=ab+
 \left\lfloor(ad+bc+\lfloor cd/B\rfloor)/B\right\rfloor .
$$

The discarded fraction cannot change the final floor. Negating one argument and the answer rounds upwards. The code requires C++20 signed arithmetic shifts and a two's complement 128-bit extension. Divisors of signed grid numbers in the scalar floor and ceiling routines are positive.

A polynomial enclosure stores twenty signed coefficients through total degree three and an absolute error. Its radius is the sum of nonconstant absolute coefficients plus the error. Its norm adds the constant magnitude. Compile-time enumeration verifies the monomials and the 84 retained ordered products. Let $A_i,B_i$ be the sums of absolute coefficients at degree $i$ and $r,s$ the two input errors. The retained coefficients receive downward products. The new error is bounded by the sum of

$$
 r(\textstyle\sum B_i+s)+s\textstyle\sum A_i
 +A_1 B_3+A_2(B_2+B_3)+A_3(B_1+B_2+B_3)
$$

and 89 grid units, one for each retained product and each of the five displayed terms. The sum covers inherited errors and all discarded degrees. Multiplication by a fixed grid scalar and division by a positive integer charge 21 units, one per coefficient and one for the error, on top of the propagated error. Addition is exact on the grid, with errors added also for differences.

For a reciprocal select a positive grid value $b$, compute $t=1-bA$ and require $d=\|t\|<1/2$. The enclosure $b(1+t+t^2+t^3)$ includes a tail error $2d^4$ before multiplication by $b$. The residual test justifies inversion for any such choice of $b$.

For $x<-50$ use $e^x<1/Q$. Otherwise require $x<12$ and evaluate the degree-25 Taylor polynomial at $x/64$ by interval Horner steps with reversed endpoints for negative $x$. The remainder is less than one unit by $3(50/64)^{26}/26!<1/Q$. Add the unit and square six times outwards, starting from positive endpoints. The exponential of a model uses either an upper endpoint in the far negative range or the point exponential times a cubic in the nonconstant part and error, of norm $r<1$. Its remainder is at most $r^4/8$ since $e<3$. For $128(e^z-1)$ require norm less than $1/4$ and use degree 12 with 2,000,000 grid units for the remainder. [bounds.py](bounds.py) proves the margins by rational arithmetic.

## 3. The signed flow

For a proposed time $h$ of norm $\rho\le4$ integrate in normalized time from zero to one. The hypothetical trajectory lies on a compact invariant set, so it exists throughout every such move. Put $m=1/128,\ l=1-m^2,\ E=e^x,\ K=32768e^y,\ G=128(e^{\gamma(x-y)}-1)$ as in [CONTACT.md](../CONTACT.md). The normalized velocities $a,b,c$ of $x,H,y$ satisfy

$$
 (1+mK)a=h(K-H+mE),\quad b=h(mH-1+lE),\quad c=-hG,
$$

$$
 E'=Ea,\qquad K'=Kc,\qquad G'=\gamma(128+G)(a-c).
$$

[flow.hpp](flow.hpp) uses coefficient comparison through velocity degree 11 and integrates to state degree 12. For instance, for $i\ge1$ use $H_i=b_{i-1}/i$ and
$$
 a_i=\left(h(K_i-H_i+mE_i)-m\sum_{j=0}^{i-1}a_jK_{i-j}\right)/(1+mK_0).
$$

For a rigorous remainder take initial upper norms $E_0,K_0,G_0,H_0,D_0$ where $D_0$ bounds $|K-H+mE|$. Let $g$ bound $\gamma$ above. Use the first applicable row.

| Initial upper $x$ at most | Width $w$ in $x$ | Upper estimate $P$ for $E$ throughout |
|---|---:|---:|
| $-166$ | 84 | $1/Q$ |
| $-94$ | 38 | $1/Q$ |
| $-50$ | 17 | $23611833/Q$ |
| $-27$ | 9 | $2/10^8$ |
| $-15$ | 5 | $5/10^5$ |
| $-7$ | 3 | $.019$ |
| otherwise | $1/2$ | $1.65 E_0$ |

Round upper bounds upwards. $P$ also bounds the absolute change of $E$. Take $R=1.06\rho(1+mH_0+P)$ rounded up. Until a first exit from widths $w,R,1/2$, the initial force argument bound gives $128\exp(.25+.00214\cdot84.5)<204$. Hence
$$
 U=G_0+204g(w+1/2),\qquad C=\rho U,\qquad \Delta K=1.4 K_0 C
$$
bound the force, the absolute change in $y$ and the absolute change in $K$ when $C<1/2$, since $2(e^{1/2}-1)<1.4$. Require that strict condition and
$$
 \rho(D_0+\Delta K+R+mP)<w,\qquad \rho(1+m(H_0+R)+P)<R .
$$
These rule out first exit. For the remainder, at any intermediate time use the positive majorants for the three velocities just given and the starting bounds $P,K_0+\Delta K,U$. Repeat coefficient comparison to velocity degree 12 with absolute values, $l\le1$ and denominator replaced by its lower bound 1. The degree-12 velocity coefficient divided by 13 is an upper bound for each state remainder at normalized time one. Error, width or size test failure can trigger one retry using two exact half durations from the untouched state. Each half must pass independently. All duration coefficients must divide exactly. The terminal time interval sums the original signed time endpoints.

## 4. Terminal tests

The [dispatcher](rules.hpp) implements [the decision table](../VALIDATION.md) with the following details. Each proposed scalar is tested before any use that supplies a proof. Code 7 always fails.

* At a contact the upper energy and the gain are evaluated with the polynomial bounds in [CONTACT §§2–3](../CONTACT.md). The gain requires $H<0$. For a proposed cap $2\le M_0<273/32$ require the lower bound for $e^{M_0}-1-M_0$ to exceed the upper bound for the contact energy. The universal cap needs no witness. A maximum uses a bound at least its upper input or the universal cap, whichever is smaller. A mark may use the already proved bound $27/8$. For $X>-L$, require integer $1\le L\le76$ and round the positive partial sum $16384\sum_{i=2}^{64}(L/128)^i/i$ downwards. It must exceed $\min(5028,\max(4,e^{M_0}-1-M_0))$ with an upper enclosure on the right.
* In (7) of CONTACT a proposed level $Y\le-4.5$ may have been reached already. Otherwise evaluate the gain downwards and costs upwards. A logarithm upper bound $h$ satisfies $e^h>1+256e^Y$ by direct interval comparison after bisection. If needed and $256e^{y_L}\le2$, retain a lower primitive correction using $\log(1+256e^{y_L})\ge85 e^{y_L}$. This follows from $\log(1+x)\ge x/(1+x)$. With the full correction the cost decreases with $y_L$, since its derivative is $-z-(1-z)256e^{y_L}/(1+256e^{y_L})<0$ for $z=L/128$. Initial heights already above the target are allowed.
* For the two tests (8) require $-28\le b<Y<-4.5$, $H\le h_0\le126$, $k=32768e^b>h_0$ and $R=(k-h_0)^2-(1+mk)2le^{M_0}>0$. Test either squared inequality with $140\gamma$ rounded upwards and $1.39>2\log 2$. Code 6 requires both the arrival and speed conditions. The upper bound on $H$ persists until arrival. Either speed witness can be replaced by $(b+t,Y)$ or $(b+t,Y+2t)$ for $t=2^{-24},\ldots,2^{-6}$, with **all** inequalities retested.
* A peak test uses $x>2,\ y<-10$, positive reverse velocity and divisor 88 in (9). A mark must project from $|x+1|\le d<.07$, $-8<H<-4,\ -12.89<y<-7.11$. Add $d$ to both coordinate radii and both sides of the elapsed time uncertainty, by CONTACT §5. Recompute $t_0=y+9.278201-.746365(H+6.015575)$ and require the open interior of the window for a projected mark. A central predecessor requires $0<t<16.5$, $-6.0755\le H\le-5.9556$ and $|t_0|\le.01599$, even when using the shifted scalar in [PAIR.md](../PAIR.md).
* On the window $v$ is within $.0000005$ of $t_0$ and its difference correction is bounded by $.00000018|\Delta H|$. For $Z_2$ use $t_0+.0008$ with absolute error $.0008005$ and difference correction $.04600018|\Delta H|$. The respective unshifted second positive slopes are $5/4$ and $11/8$. At transfer from a maximum the weaker $Z\le-5$ suffices since $Z_2\le Z$. A smaller projected mark must beat every possibly active input branch. A branch can be skipped only when the new slope and offset already beat it at the input, making that input branch inactive.
* The test with code 14 is available only at a maximum with upper edge above $27/8$ and a state below $y=-28$. It uses (5) of CONTACT with the lower polynomial and subtraction of $26/100$. No contact can use a maximum exclusion, a mark or the cap $27/8$ without establishing a sufficient contact bound. The stages are combined in the mathematical order of [the theorem](../THEOREM.md), regardless of the order of the computations.

## 5. Size and trust assumptions

The following bounds refer to raw signed integers unless specified. The signed product bound of [the earlier implementation](../../fold-threshold/fixed/README.md) applies unchanged.

* For input norm below $2^{97}$, splitting at $2^{36}$ gives high parts of magnitude at most $2^{61}$ and low parts below $2^{36}$. Products widen before multiplication. The leading part has magnitude at most $2^{122}$, the inner sum less than $2^{99}$. All partial sums in a polynomial product, including absolute discarded terms and inherited errors, are bounded by the product of the full norms divided by $Q$, plus fewer than 200 units, hence below $2^{123}$. Multiplication by a bounded integer has multiplier at most 32768. The largest explicit integer constant in the mark expression is 9278201, below $2^{25}$.
* In a positive Taylor recurrence at most 12 products, each at most $2^{122}$, enter a convolution sum. Guarded products check the inputs before multiplication. The denominator correction divides by 128 before addition. Initial $R$ uses $\rho\le4$ before multiplying by 106. The force increment uses $g<.00214$ and $w\le84$. The $K$ increment uses $C<1/2$. These bounds keep the operations in range even for rejected steps.
* Scalar suggestions have magnitude at most $2^{91}$ and time coefficients at most $2^{76}$. Their initial norms fit before guarding. The length limit 12,000 and $\rho\le4$ give absolute total accumulated time below $2^{89}$. The counter for the two half-step option is bounded by $24000\cdot2^{36}<2^{53}$. Depth and mass are checked before shifts and every task uses unsigned 64-bit counts. In the scalar comparisons $M_0\le273/32$, $L\le76$, $-28\le b<Y<-4.5$ whenever that pair is used, and shifts of proposed levels are bounded by $2^{-5}$ in real units. All other products use the checked grid arithmetic. In particular the slope-difference charge multiplies a norm below $2^{97}$ by an integer below $2^{23}$.
* The verification assumes correct compilation and execution, Python integer and rational arithmetic, the signed 128-bit extension, the checked reader and scheduler, and the implications proved in the accompanying notes. This is a reproducible computer-assisted calculation. It is not a formal proof in a proof assistant.
