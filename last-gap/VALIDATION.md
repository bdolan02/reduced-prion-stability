# Integer proof of exclusion on eight closed rectangles

[bdolan02](https://github.com/bdolan02) · Verification with OpenAI Codex (GPT-6)

The [inequalities for complete trajectories](ESTIMATES.md), [bounds on the marked point](SHARPER.md) and [four traps](TRAPS.md) give the mathematical implications used here. They concern the autonomous ODE of [Gabriel](https://doi.org/10.3934/mbe.2015.12.789) in [Taprooted's chart](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). All comparisons below assume a hypothetical complete trajectory in the compact set through such a mark. A Taylor bound conditional on the trajectory staying in that set suffices.

## 1. Reproduction

From the companion repository root, use Python 3.9 or later and a C++20 compiler with signed 128-bit integers.

~~~sh
shasum -a 256 -c last-gap/inputs.sha256
python3 -I -B last-gap/bounds.py
python3 -I -B last-gap/traps.py
python3 -I -B last-gap/verify.py --jobs 2
~~~

The two [rational](bounds.txt) [transcripts](traps.txt) cover the scalar comparisons. The first script uses positive Taylor terms through degree 60 followed by a geometric tail starting with term 61, and reciprocals for negative arguments. The second uses degree 42 similarly. The [full transcript](cover.txt) lists the two halves of the four bands. The driver creates a temporary build and runs a complete subdivision and replay. By default there is one worker. Each worker also uses a proposal process. In particular a worker count is not a strict bound on processor utilization.

## 2. Separation of search and checking

[build.py](build.py) copies the [pinned integer grid](../right-recovery/fixed/grid.hpp), the [verification code](check.cpp) and the [two](bounds.hpp) [headers](flow.hpp) used by that code into a fresh directory, along with the [search](suggest.cpp) and its own headers. They are built as two separate programs. Only the search uses floating-point arithmetic. It proposes a tree and, on request, candidate values at its leaves. No time series coefficients, terminal enclosures or flags asserting validity are accepted from this search. The tree and its digest can be compiler dependent. The numerical evidence for an exclusion is its complete integer check.

The geometry is as in the [previous integer exclusion](../longer-recovery/VALIDATION.md). The first letter of a root is N for $h\in[-28,0]$ or P for $h\in[0,128]$. All have $x\in[-110,0]$. The second character specifies the parameter band in (respectively) $[100,200]$, $[200,400]$, $[400,800]$ or $[800,2000]$ for $q=40000\gamma$. The parameters $x,h,q$ are affine polynomials in three independent variables on $[-1,1]$, with direction indices 1, 2, 10. The initial $\gamma$ is obtained by enclosed division by 40,000. The exact root and its closed descendants justify using the corresponding row even at shared faces.

In preorder an ASCII digit 0, 1, 2 splits respectively $x,h,q$ into two closed halves. A letter A through K declares a terminal test to attempt. [verify.py](verify.py) checks the entire tree, including its last byte. It divides the tree into complete subtrees of at most 2,048 leaves using paths with lower and upper pairs ab, cd and ef. It verifies prefix coverage separately by replacing sibling pairs on a common axis until all that remains at each root is the empty path. Each check reconstructs the prefix box from the specified root by exact dyadic bisection, requires both children at every internal vertex, and checks the maximum total depth of 56 and the corresponding volume with weights $2^{56-d}$ at depth $d$. It also requires exact end of input.

After the letter come nine signed 64-bit suggestions in units $2^{-44}$, the proposed $U_*$, optional peak for (5), upper bound on $s$, $z$, the level in (7), $M_0$, the center for the logarithm of $A/(32768B)$, and two levels for the speed test. There is then a 32-bit unsigned number of moves. For each move a byte zero and four signed 64-bit integers specify an exact affine duration in units $2^{-59}$. Only the constant coefficient and indices 1, 2, 10 are used. The two programs use the same native byte order. The integer checker rejects a different duration format. Durations may have either sign. The only issue is whether exclusion is certified at **some** point on the same complete trajectory.

Both processes must succeed. The count, depth and histogram are checked against the tree. The final table must match the reference transcript byte for byte. These checks also detect missing tasks or mistaken input files. Even if a proposal stream were different from its original tree, the checker must cover the entire assigned prefix box.

## 3. Terminal comparisons

Let $C$ denote the energy at the candidate mark. Its polynomial is evaluated with the same variables as the trajectory. This retains correlations when comparing energy differences. At any true mark $A,B>0$ by [ESTIMATES (3)](ESTIMATES.md). For the height calculation the verifier requires both lower bounds to be strictly positive. It uses a cubic expansion for the logarithm of a ratio exactly as in [the earlier calculation](../longer-recovery/VALIDATION.md). The division-free comparisons are valid at possible marks even when some other points of a box would violate positivity.

| Test | Reason for exclusion |
|---|---|
| A | $C\le79/8$, or an upper bound for $M$ from (5) forces $128l(1-e^M)>U_*$. |
| B | $B\le0$, $130B<A$, or the computed height lies outside $[-15.5,-5.52]$. |
| C | The initial state passes the sharper trapping test. |
| D | The final expression in (3) is strictly positive at the mark. |
| E | A bound in §4 below fails at the mark. |
| F, H | A bound in §4 fails after propagation. These codes distinguish two proposal paths. |
| G | The energy after propagation strictly exceeds $C$. |
| I | A propagated point passes the sharper trapping test. |
| J | A propagated point has $y+C<-1.001$. |
| K | Even a lower bound for the curvature expression after clearing denominators is positive. |

Only F through J allow moves, between 1 and 2,000 each. For K use $d=B+mA$, $t'=E(A-XB)/d$ and multiply (3) by $Bd>0$. At an actual candidate $G\ge128\gamma(x-y)\ge128\gamma(x+5.52)$ at this point. Thus a necessary inequality is
$$
 128\gamma A B d(x+5.52)+(AB_t-BA_t)E(A-XB)+(AB_h-BA_h)(lt-mh)d\le0.
$$
This step uses the height **at the mark**. Only the four global ceilings apply elsewhere.

For C and I, the entry test uses (A) with both replacements (B) in [TRAPS](TRAPS.md). A lower bound for $w$ is rounded down and capped at 1. The absolute values of $q_0$ and $j$ are bounded above. All positive denominators are rounded down, all numerator bounds up, and the final level test is strict. In particular the factor $1+Q$ in (B) is calculated at the same upper bound $Q$ used for the chords.

## 4. Bounds at the initial and propagated points

Use the numbering of [ESTIMATES](ESTIMATES.md).

1. The checker requires $U_*>m$, $(U_*-m)^2\ge2C$ and $e^{\gamma a}>1+mU_*$ for the proposed lag cap $a$. For (5) it uses $32768e^{M_0-a}>U_*$ as one possible test of a peak cap. Alternatives are $M_0=8.53125$ or $f(M_0)>C$, in either case for $2\le M_0\le8.53125$. Here and below an upper bound on $C$ suffices on the right sides. For the special exclusion A, (5) also applies to a proposed negative peak cap.
2. In (7) take $u=\min(1,U_*/128)$ rounded up and a verified lower bound $X>-128z$ from (1) or (4). For $0\le v\le76$ the first 64 powers in $16384\sum_{n\ge2}(v/128)^n/n$ give a lower bound on $\Phi(-v)$. The program uses this with downward rounding to verify $z$ or to exclude points with $H<0$. On $x<0$ it also tests the lower bound for $-X$ at the ensuing reverse crossing of $x=0$. For $x\ge0$ it may use the additional $f(x)$ term in (4).
3. The direct inequalities are (1), $x\le M_0$, (5), $H>-128z$ and the corresponding $y<c$. For (7) the verifier requires $b<0$ with $256e^b>u$ and uses the lower bound for $y$ on the right. On the left it uses the closest to zero in the interval for $s$ obtained by subtracting the coordinate intervals. When using (7), either $s<0$ throughout or $y\ge b$ throughout. For the logarithms use $\log(1+e^{-y}/256)=\log D(y)-y-\log256$ and $\log256>5.545177444$. Bisection supplies upper and lower bounds for $\log D(y)$ for negative $y$. All nonzero endpoints used for a lower bound are checked by exponentiating, and zero is a valid lower bound. Each upper bound passes an independent strict exponential test.
4. The flight test uses the lower bound on $\gamma$, the upper bound for $x$ and the lower bound for $y$. Its sufficient condition is stated in ESTIMATES §3. The speed test uses the upper bound on $\gamma$, with the correct row of the secant table. All root and sign conditions in [CONTACT (8)](../right-recovery/CONTACT.md) are verified before squaring. If a preceding flight is needed the target level must be at most $-4.5$. Alternative suggested levels go through exactly the same comparisons.

## 5. Exact enclosures in time

We retain [the grid and time-series argument](../right-recovery/fixed/README.md) with scale $2^{72}$. Each polynomial has 20 coefficients through degree three and a symmetric error, and time is expanded through degree 12 with a remainder controlled at degree 13. The changes for the wider $\gamma$ interval are as follows.

**Force.** For $Z=\gamma(x-y)$ the initial model is required to have norm below 8. The program halves it with enclosure until the norm is below $1/4$. It uses the degree-12 series for $128(e^Z-1)$ there with tail below $2000000\cdot2^{-72}$, then undoes each halving by the exact identity $G(2Z)=G(Z)(2+G(Z)/128)$. A failed check rejects that trial. In particular the earlier constant 204 for the growth of the force inside a tube is not used. With an $x$ half-width $w$ and a $y$ half-width $1/2$ the change of the argument is at most $\delta=\gamma_{\rm hi}(w+1/2)$. If the initial magnitude is bounded by $g_0$, then
$$
 |G|\le\min(128,\ g_0+(128+g_0)(e^\delta-1)).
$$
Indeed $128+G$ evolves multiplicatively with the exponential, and the limit 128 on the magnitude follows from (5) and positivity everywhere on the hypothetical orbit. One can cap $g_0$ at 128 too. Only a scalar majorant is capped. Polynomial errors in the Taylor recurrence are preserved. The largest $\delta$ including grid rounding is less than 4.226.

**Denominator.** Throughout the tube, $K$ is at least $3K_{\rm lo}/5$, using $\exp(-1/2)>3/5$ and a nonnegative lower bound at the start. Thus the earlier majorant for the $x$ velocity and each higher $x$ coefficient after the convolution with $K$ can be multiplied by an upper bound for $1/(1+3mK_{\rm lo}/5)$. With denominator lower bound $d$ in grid units the inverse is rounded up as $\lceil2^{120}/d\rceil2^{-48}$. The polynomial recurrence itself still uses the verified polynomial reciprocal. The same first-exit argument applies, requiring strict bounds on all three displacements. The tests defining the six large spans at negative $x$ are unchanged. The [rational checks](bounds.py) include the exponential ceilings at all span endpoints.

**Time subdivision.** Each proposed move has grid norm at most 4. If a step check fails, the state from that attempt is discarded. The verifier may split the duration into two equal parts and repeat up to four levels. The four starting coefficients are exact multiples of $2^{13}$ in grid units. Each halving must be exact. The two halves thus sum to the proposed duration for every value of the three normalized variables. The first half must succeed, then the second starts from its enclosed endpoint. Exhausting this option without a proof rejects the candidate. The step column counts proposals and the halves column counts binary splits, so their sum counts accepted Taylor steps.

## 6. Size and rounding controls

All arguments of grid multiplication must have magnitude below $2^{97}$ in stored units. The [grid safety analysis](../right-recovery/fixed/README.md) applies unchanged, including the number of terms in each convolution. For the additions particular to this check the following bounds suffice.

* Signed scalar hints have magnitude at most $2^{91}$ after rescaling, and each duration coefficient at most $2^{76}$. All reduced products pass the grid checks. Multiplying by a small integer for a comparison or forming a difference of these hints stays within the signed 128-bit range. The integer exponents of two are formed by positive shifts.
* The nonnegative ratio used by the entry test computes $\lceil2^{44}a/b\rceil2^{-44}$ for stored $0\le a<2^{82}$, $0<b<2^{97}$. The signed division for $B_\gamma$ shifts the absolute numerator below $2^{97}$ by 28 bits and rounds in the requested direction before restoring the sign. The upward correction is less than $2^{97}$. Both outputs are tested before rescaling. The denominator for the inverse above is at least $2^{72}$ and at most $2^{72}+2^{97}$.
* In the growth correction $0\le g_0\le128$ and $\exp(\delta)<70$. Every term passed to a grid product in the majorant is checked. The convolution sums have at most 12 summands bounded by $2^{122}$ in stored units. The additional multiplication by the inverse is guarded as well.
* Depth is bounded by 56, with at most five million leaves per task, 2,000 proposed moves per leaf and 15 splits per move. Volume sums are positive and bounded by $2^{56}$. Counts fit in 64 bits.

All proofs remain conditional on the correctness of the written estimates, programs and build environment. The verification uses no assertion of exactness for a floating-point orbit. It is a computer-assisted proof outside Lean.
