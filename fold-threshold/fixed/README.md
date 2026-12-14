# Integer verification of the new interval and the fold threshold

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

Run from the repository root with a Python 3.9+ interpreter and a C++20 compiler supporting signed 128-bit integers.

~~~sh
python3 -I -B fold-threshold/fixed/verify.py --jobs 2
~~~

**What is checked.** The [driver](verify.py) builds two search programs to supply candidate partitions, durations and comparison parameters. A separate [checker](check.cpp) reconstructs all states, times, boxes, inequalities and decisions from the starting domains. It uses integers throughout. Every byte of a suggestion may be treated as untrusted. The search still uses floating arithmetic. A poor suggestion can prevent reproduction but cannot justify an accepted leaf. The mathematics to which the checks apply is in [the upper strip](../../upper-strip/EXTENSION.md) and [the threshold proof](../THEOREM.md). For the older parameter intervals there is a [further integer check](../earlier/README.md) with different roots and the same arithmetic.

| Group | Domain | Terminal boxes | Propagations | Greatest depth |
|---|---|---:|---:|---:|
| 00 | $32\le40000\gamma\le32.5$, original two surfaces | 20,036 | 1,663,244 | 24 |
| 10 | $32.5\le40000\gamma\le33.15625$, original two surfaces | 22,183 | 1,864,401 | 27 |
| 11 | Same outer parameter box, marks | 5,109 | 655,376 | 37 |
| Total | 30 roots | 47,328 | 4,183,021 | 37 |

The **theorem** in the last two groups assumes $\gamma\le\gamma_f$. Only the mathematical comparisons in that theorem give strict exclusion below it and the equality case at it. In particular the extra upper sliver of a computational box is not a stability extension.

## 1. Reading a proposed partition

[The exporter](export.py) instruments copies in temporary storage with [the proposal writer](hints.hpp). For each root it checks the resulting tree hash against the original search transcript. The proposal has a simple native-endian format within this local run.

* A byte from 0 to 2 in ASCII digits means split that axis at its exact midpoint, followed by the low and high child descriptions. Otherwise a letter A through N selects a test numbered 1 through 14.
* A leaf gives four signed 64-bit integers in units of $2^{-44}$ for the proposed $M_0,L,b,Y$, followed by an unsigned 32-bit move count. The reader tests any scalar it needs before using the proposed relation. Some tests require no scalar.
* Each move begins with a byte 0 or 1, followed respectively by four or twenty signed 64-bit integers in units of $2^{-59}$. The short form gives just the constant and the three linear coefficients. Other coefficients are zero. There is no supplied state or error bound.

[The reader](reader.hpp) constructs the three affine initial coordinates on $[-1,1]^3$ by exact bisection. The common exponent input is $q=40000\gamma$. In the outer stage the other two inputs are the peak and ordinate or the contact abscissa and $H$. In the marked stage they are $H,t_0$, with $y=\ell(H)+t_0$. The starting formula for a maximum uses $H=32768e^y+me^x$. See [the outer roots](../../upper-strip/VALIDATION.md) and [the marked roots](../VALIDATION.md). Each root must have mass $2^{38}$, with a leaf of depth $d$ accounting for $2^{38-d}$. Bisections must have integral grid midpoints, interiors disjoint and common faces included. The check also requires a valid job number, complete tree, valid step count, valid decisions, and exact end of file. The [transcript](cover.txt) counts moves on terminal paths, including accepted section corrections. Rejected candidates do not enter these totals.

## 2. Cubic arithmetic

The unit in [grid.hpp](grid.hpp) is $1/Q$, $Q=2^{72}$. The C++20 implementation uses signed arithmetic right shifts and two's-complement low bits. To multiply two grid integers, write $x=aB+c$, $y=bB+d$ with $B=2^{36}$, $0\le c,d<B$. Then
$$
 \left\lfloor\frac{xy}Q\right\rfloor
 =ab+\left\lfloor\frac{ad+bc+\lfloor cd/B\rfloor}{B}\right\rfloor.
$$
The inner fractional part dropped is less than one, so it cannot change the outer integer floor. Negating a factor and the result gives upward rounding. Signed divisions use positive divisors.

A model encloses the value of a polynomial of total degree at most three in the three cube variables plus an absolute error. The range is bounded by the constant coefficient plus or minus the sum of all other absolute coefficients and the error. The norm also takes the absolute value of the constant. Compile-time checks enumerate the 20 monomials and all 84 ordered retained products. Let $A_i,B_i$ be the sums of absolute coefficients at degree $i$, and $r,s$ the errors, in real units. The error in multiplication is bounded by
$$
 r(B_0+B_1+B_2+B_3+s)+(A_0+A_1+A_2+A_3)s+
 A_1B_3+A_2(B_2+B_3)+A_3(B_1+B_2+B_3)
$$
plus 89 grid units. The five positive terms cover the input errors and every discarded degree. Each of the five and each of the 84 retained products costs at most one unit of rounding error. Addition is exact on the grid. The errors add even for subtraction. Scalar grid multiplication and division by a positive integer need at most 21 units for twenty coefficients and one error.

To invert a model $A$, choose an exact positive grid scalar $b$. Form $t=1-bA$ and check $d=\lVert t\rVert<1/2$. Use $b(1+t+t^2+t^3)$ with error $2d^4$ added before scaling by $b$. This uses the checked residual, independently of how $b$ was chosen.

The [rational checks](bounds.py) and [their output](bounds.txt) include the following margins.

* For $x<-50$, $e^x<1/Q$. On $[-50,12)$ use interval Horner evaluation through degree 25 at $x/64$, reversing the endpoints when multiplying by a negative number. Add one unit since $3(50/64)^{26}/26!<1/Q$. Require a positive lower endpoint, then square six times outwards.
* For $e^{x_0+v}$ with $\lVert v\rVert=r<1$ the third-degree Taylor approximation to $e^v$ costs at most $r^4/8$ since $e<3$. Alternatively bound by the exponential of the upper endpoint in the deep negative range.
* For $128(e^z-1)$ require $\lVert z\rVert<1/4$. The degree-12 polynomial costs fewer than 2,000,000 units for its remainder, by $128(13/10)4^{-13}/13!$.

## 3. Flow enclosure for arbitrary signed moves

Use [flow.hpp](flow.hpp). In each move, for every fixed input point, the supplied polynomial $h$ is an exact duration in reverse scaled time. It can have either sign. It is constant during normalized time $0\le t\le1$ and its norm $\rho$ must be at most 4. The candidate orbit is entire. Set $m=1/128$, $l=1-m^2$, $E=e^x$, $K=32768 e^y$, $G=128(e^{\gamma(x-y)}-1)$. With $a=x_t$, $b=H_t$, $c=y_t$ the identities are
$$
 (1+mK)a=h(K-H+mE),\qquad b=h(mH-1+lE),\qquad c=-hG,
$$
$$
 E_t=Ea,\qquad K_t=Kc,\qquad G_t=\gamma(128+G)(a-c).
$$
For example, the coefficient $a_i$ has numerator $h(K_i-H_i+mE_i)-m\sum_{j=0}^{i-1}a_jK_{i-j}$ and denominator $1+mK_0$. For $i\ge1$, $H_i=b_{i-1}/i$. The program uses signed products for these recurrences through velocity degree 11. Integrating gives state terms through degree 12.

**Bounds over the whole step.** The following estimates refer to the actual solution at every point up to first exit. Use initial upper norms $E_0,K_0,G_0,H_0,D_0$ where $D_0$ here bounds $|K-H+mE|$ and $g$ bounds $\gamma$ above. Choose widths $w,R,1/2$ for $x,H,y$. For $w=1/2$ let $P=1.65 E_0$ rounded up. Otherwise the first qualifying row gives the following cap $P$, covering $E$ and its absolute change.

| Initial upper $x$ at most | $w$ | Upper bound $P$ |
|---:|---:|---:|
| $-166$ | 84 | $1/Q$ |
| $-94$ | 38 | $1/Q$ |
| $-50$ | 17 | $23611833/Q$ |
| $-27$ | 9 | $2\cdot 10^{-8}$ rounded up |
| $-15$ | 5 | $5\cdot10^{-5}$ rounded up |
| $-7$ | 3 | $.019$ rounded up |

These follow from the [exponential tests](../../upper-strip/bounds.py) and the grid margins. The chosen $R$ is the upward-rounded version of $1.06\rho(1+mH_0+P)$. Since the initial force argument is bounded by $1/4$ and $128e^{.25+.000829\cdot84.5}<180$, put
$$
 U=G_0+180g(w+1/2),\quad C=\rho U,\quad \delta K=1.4K_0 C .
$$
Require $C<1/2$. The change in $K$ is bounded by $\delta K$ since $2(e^{1/2}-1)<1.4$. The other two strict tests are
$$
 \rho(D_0+\delta K+R+mP)<w,\qquad
 \rho(1+m(H_0+R)+P)<R .
$$
All these nonnegative operations round upward. The strict inequalities preclude first exit. For the higher coefficients apply the same recurrences at any intermediate point with positive upper bounds replacing all absolute values, all signs replaced by plus, $l\le1$, and denominator bounded below by 1. The starting exponential and force majorants are $P,K_0+\delta K,U$. Thus velocity coefficient 12 divided by 13 bounds the Taylor remainder for each component at time 1. This explains the separate positive recurrence even for a signed duration. No empirical tolerance controls the enclosure.

## 4. Decisions

[The tests](rules.hpp) implement [the two surfaces](../../upper-strip/EXTENSION.md#4-finite-proof-on-the-requested-strip) and [the marked comparisons](../VALIDATION.md). The following details are specific to the integer implementation.

* For a contact the energy upper polynomial and the fourth-order lower comparison come from [the integral identity](../../lower-gap/EXTENSION.md#5-the-finite-exclusion). The negative test requires $H<0$. To use $M_0<273/32$ at a contact, require a lower bound on $f(M_0)$ strictly above the initial energy upper bound. At a maximum use the given upper peak or the universal cap, whichever is less. The negative height bound $X>-L$ requires an integer $1\le L\le76$ and a downward partial sum for $\Phi(-L)$ through degree 64 greater than $\min(5028,\max(4,f(M_0)))$, using an upper enclosure on the right.
* For (4) of the upper-strip proof, the lower comparison rounds down and the cost up. The logarithm witness $h$ must satisfy $e^h>1+256e^Y$ by strict interval comparison after bisection. For (5), the proposed $b,Y$ must pass the domain and sign guards and both squared comparisons. In particular $139/100>2\log 2$ and $128e^{30\cdot.000829}<132$. An integrated gain followed by a speed test uses the persistent bound $H\le126$. If the integer lower bound on $y$ already reaches the proposed $Y$, the additional time is zero. Code 6 still requires the full speed test at $Y$. For code 8 either (4) implies the ceiling is reached or it has already been reached.
* Two refinements help with some of the earlier parameters. When needed, retain the lower limit of the primitive in (4). For $y_L<Y$ and $256e^{y_L}\le2$ this adds at least $(1-z)85e^{y_L}$ to the left side, since $\log(1+x)\ge x/(1+x)$ for $x\ge0$. This also holds if the initial height is greater than $y_L$, since the primitive of $1/D$ is increasing and the integrated cost has derivative $-z-(1-z)256e^{y_L}/(1+256e^{y_L})<0$ with respect to its lower limit. Also the suggested levels $(b,Y)$ in (5) may be replaced by $(b+t,Y)$ or $(b+t,Y+2t)$ for $t=2^{-24},2^{-23},\ldots,2^{-6}$. The same complete inequalities, domain checks and arrival test apply to the replacement. No numerical margin is waived.
* The integer projection allows $-12.9<y<-7.1$, $-6<H<-2$, $|x+1|\le d<.07$. The [padded box](../VALIDATION.md#2-signed-time-and-crossing-enclosure) still applies. The displacement of $H$ and $y$ is below $.8d/1.8$ and $1.4d/1.8$ for positive $d$, within $.032$ and $.055$ respectively. Add $d$ to both radii and to both sides of the elapsed-time uncertainty. The elapsed time itself is enclosed by summing signed lower and upper endpoints.
* Compute $t_0=y-\ell(H)$ with charged divisions. The graph offset has norm at most $.00008$ and a change bounded by $\min(.00016,.011|\Delta H|)$, or exactly zero on a common linear tail. The two penalty branches and both possible active slopes are treated as in [the comparison proof](../VALIDATION.md#4-direct-scalar-comparisons). A central predecessor must lie in the closed central box with $q\ge525/16$ and time strictly between 0 and 13.75. Only a marked start can use the upper filter $q>33.15065$.
* The checker's stage flags enforce the proof order. A contact cannot rely on the maximum exclusion. Code 10 uses the contact exclusion at a maximum under the small-peak guard or at a marked start with the previously established bound $M\le95/32$. Only the threshold phase can use a marked predecessor or transfer to the window. No test accepts code 7.

## 5. Integer size and assumptions

All raw grid numbers below refer to stored integers. The implementation requires the two's-complement 128-bit extension, C++20 arithmetic right shift and correctly compiled integer operations. Machine memory, file input, the compiler and the written implication from the checks remain part of the trust assumptions. This is a reproducible computer-assisted argument without a proof assistant.

* A proposed time coefficient has magnitude at most $2^{76}$, a scalar at most $2^{91}$. Twenty raw time coefficients fit before checking the norm. Starting coordinates are bounded by $1368Q$ even for the earlier panels. Accumulated times are bounded by $12000\cdot4Q<2^{89}$. If a flow step fails an enclosure test, discard the entire trial. One retry uses two successive half durations from the intact starting state. Every time coefficient must be even before division and both new steps must pass. This is exact coefficient division and the total duration is unchanged. The counter includes both accepted halves. There are at most $2^{38}$ leaves and $24000\cdot2^{38}<2^{53}$ accepted steps per root. The counters are unsigned 64-bit integers.
* The strict norm guard on a model is $N=2^{97}$. Thus $|a|,|b|\le2^{61}$ and $0\le c,d<2^{36}$ in the product split. The four parts fit signed 64-bit integers. Products and sums widen to signed 128-bit before multiplication. The leading product is at most $2^{122}$ in magnitude, and the inner expression is less than $2^{99}$ in magnitude. Absolute partial sums in a polynomial product, including the omitted terms and inherited errors, are bounded by the product of complete norms divided by $Q$ plus fewer than 200 grid units, hence below $2^{123}$. The integer multiplier bound 32768 gives at most $2^{112}$ before checking the output norm.
* Positive convolutions use at most 12 products each at most $2^{122}$, so their sums stay below $2^{126}$. The checks precede further multiplications. The denominator convolution is divided by 128 before addition to the other velocity term. In the initial width $R$ the factor $\rho\le4$ bounds the first product by $2^{100}$ before multiplying by 106. The $K$ increment uses $C<1/2$. The force increment uses $g<.000829$ and $w\le84$. Thus the majorant estimates also fit along rejected paths.
* In the comparisons the height series has 63 terms with $0<L/128<1$, and the speed proposal must have $-20\le b<Y<-79/16$, $M_0\le273/32$. The penalty crossing a change of sign uses a square times 64. On both the initial marked domain and the required projected window, $|t_0|\le.75$ and the graph offset costs at most $.00008+1/Q$. After subtracting $1/64$ the argument has magnitude below 1. This domain restriction is used in the size estimate.

The [reproduction guide](../VERIFICATION.md) explains how this calculation joins the exact fold, return-map and small-exponent results.
