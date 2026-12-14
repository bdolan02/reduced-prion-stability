# Recomputing the full gap in another time variable

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

This second calculation covers the same 90 closed domains as [the first one](../VALIDATION.md) with its own subdivision. It uses the analytical reduction in [EXTENSION.md](../EXTENSION.md). It takes no accepted boxes, time steps, cutoff table or speed targets from the first program. Both methods assume standard IEEE binary64 arithmetic and depend on the stated mathematical reduction.

From this directory, with Python 3.9 or later and a C++20 compiler, run

~~~sh
python3 -I -B verify.py --jobs 3
~~~

Omit the jobs option for one process. The [verifier](verify.py) checks constants by rational arithmetic, builds [recheck.cpp](recheck.cpp) in a fresh directory, requires all 90 computations to pass, validates their counts and compares the ordered bytes with [cover.txt](cover.txt). It rejects disabled assertions.

## 1. Rescaled flow

As in [the preceding rescaled proof](../../ten-thousand/rescaled/README.md), put $ds/d\xi=D=1+mK$ for reverse scaled time $s$. On a putative minimal set, $1<D<1+162m$. Thus the new equations trace the same orbits with increasing time. Over a normalized step $0\le\theta\le1$, put $d\xi/d\theta=h>0$, holding the affine binary step fixed pointwise. Write $a,b,c$ for the derivatives of $x,H,y$ in $\theta$, and $v=mH-1+lE$. Then
$$
 a=h(K-H+mE),\qquad b=h(v+mKv),\qquad c=-h(G+mKG),
$$
$$
 E_\theta=Ea,\qquad K_\theta=Kc,\qquad G_\theta=\gamma(128+G)(a-c).
$$
There is no denominator in the recurrence. The [step code](dynamics.hpp) forms the ordinary power coefficients of each velocity through index 12, multiplying by convolution. For index $i\ge1$, the state coefficient is the velocity coefficient of index $i-1$ divided by $i$. This gives a state of degree 13 with remainder bounded by the absolute velocity coefficient of index 13 anywhere in the step divided by 14.

## 2. Majorant

Use initial norm bounds $e,k,g,u,H_0$ for $E,K,G,K-H+mE,H$. Require their sum below $10^8$. The affine step satisfies $h>0$ and its norm $r$ lies strictly between $10^{-12}$ and 3.5. The proposed tube allows displacements $q,R,.5$ in $x,H,y$, with $R$ the stored positive value. Use the first applicable row.

| Upper endpoint of $x$ at most | $q$ | Bound $F$ on $E$ and its absolute change |
|---|---:|---:|
| $-151$ | 72 | $10^{-34}$ |
| $-91$ | 36 | $2\cdot10^{-24}$ |
| $-47$ | 16 | $4\cdot10^{-14}$ |
| $-25$ | 8 | $5\cdot10^{-8}$ |
| $-14$ | 4 | $5\cdot10^{-5}$ |
| $-7$ | 2.75 | $.015$ |
| Otherwise | $.5$ | $1.66 e$ |

In the last row $e$ is the initial norm. In all other rows use the true exponential at the stated edge plus $q$. The force argument initially has magnitude below $.25$. Its change is at most $a_+(q+.5)$, with $a_+<.000102$ the model upper bound on $\gamma$. Thus $I=172(q+.5)a_+$ bounds the force increment. Before first exit $D\le D_*=1+1.66mk$. The bounds on $|c|,|a|,|b|$ are respectively
$$
 C_0=rD_*(g+I),\quad
 A_0=r(u+\Delta K+R+mF),\quad
 B_0=rD_*[1+m(H_0+R)+F],\qquad \Delta K=1.41k C_0.
$$
Here integration gives the $K$ change bound by $2(e^{1/2}-1)<1.41$, where the exponential is meant. Stored $C_0<.485$, $A_0<.98q$ and $B_0<.98R$ leave slack for rounding. These yield strict improvement over the tube, so there is no first exit. Halving the proposed step requires a new successful tube and remainder test.

Bound the auxiliary coefficients at any intermediate point by starting at $F,k+\Delta K,g+I$. For the positive recurrences replace differences by sums, use $1/9800>\gamma$, bound $l$ by 1 and replace $h$ by $r$. Use $1+m(H_0+R)+F$ for the initial bound on $v$ and $mB_{i-1}/i+E_i$ for its later coefficients, with $E_i$ the exponential majorant. Retain both full convolutions for $Kv$ and $KG$ through the current coefficient. These operations inductively bound the three velocities.

## 3. Arithmetic

The [cubic operations](cubic.hpp) are unchanged from the [preceding implementation](../../ten-thousand/rescaled/cubic.hpp), except for removal of a trailing blank line. The [arithmetic proof in Section 3](../../ten-thousand/rescaled/README.md) applies, including the generated pairs of monomials, omitted products, operation counts, exponential bounds and subnormal floors. Use nearest rounding with ties to even, gradual underflow, standard binary64 operations including square root, no contraction, no fast math, no excess precision and no reassociation. The degree-18 scalar exponential uses a factor of $1/128$ in the argument and seven squarings. The degree-14 force uses the norm guard $.25$. The [rational checks](verify.py) bound the corresponding errors.

Every positive scalar block uses fewer than 250 rounding factors on a path including literal conversions. With floors near $10^{-235}$ the one-block loss is bounded by $\lambda=1+10^{-11}$. In particular the initial product involving $D_*$ uses $D_*<2\cdot10^6$. Subnormal absolute losses occurring in the expressions before the first checks have ample slack under the floor even if multiplied by $10^{20}$. The actual chosen $R$ is used throughout. For subsequent convolutions the floor is added at each row before the next products. The exponents of $\lambda$ for the three auxiliary rows, the source term $v$ and the velocities, respectively, can start at $Q_0=V_0=P_0=1$ and satisfy
$$
 \begin{aligned}
 Q_i&=1+\max_{j<i}(Q_j+P_{i-1-j}),\\
 V_i&=1+\max(P_{i-1},Q_i),\\
 P_i&=1+\max\{P_{i-1},Q_i,V_i,\max_{j\le i}(Q_j+V_{i-j}),
                         \max_{j\le i}(Q_j+Q_{i-j})\}.
 \end{aligned}
$$
Thus $P_{13}=66$ and $\lambda^{66}<1.000001$. This suffices for the initial strict bounds and the remainder factor 1.02 with an additive $10^{-130}$.

Initial expressions have magnitudes below $10^{26}$ even before the tube guards. The nonconstant scalar rows have sum guarded below $10^{30}$ and the model rows below $10^{35}$. Each new auxiliary row contains at most 13 products of previous quantities, bounding its intermediate masses below $10^{75}$, including differences and the exponent multiplication. The source term stays below $10^{76}$. The subsequent products, sums and scaling by $h$ keep all entries below $10^{160}$. This uses the cubic product estimate of at most three times the product of masses enlarged to at least one. The incoming norm guard $10^{42}$ and the degree-five energy comparison below keep the comparison expressions far below overflow. Neither failed guards nor the step heuristic can certify a leaf.

## 4. Independent evaluation of the exclusion conditions

The [scalar comparisons](criteria.hpp) use the same cubic arithmetic on point models. For a contact use bisection with a dyadic trial $t$ between 2 and 8.53125. The upper bound for $M$ decreases only when a certified $f(t)$ exceeds the upper bound for $Z_0$. Monotonicity of $f$ on $[2,\infty)$ justifies this test. If a proposed integer $1\le L<76$ has $L^2/2>\max(4,f(M_0))$, then $\Phi(-L)>f(M)$ by the positive series and convexity. Otherwise take 76 by the independent bound $f(M)<5028$ and the positive series for $\Phi(-76)$. The rounding of the trial integer plays no role in accepting it. Its square-root input is below 10400, well within the range for conversion to an integer after rounding up.

This program uses the common ceiling $-5.3125$ throughout. To check (5) of [the main proof](../EXTENSION.md), set $u=256e^Y$. For $u\ge0$,
$$
 \log(1+u)\le u(2+u)/(2+2u).
$$
The difference vanishes at zero and has derivative $u^2/[2(1+u)^2]$. Multiply the sufficient inequality by $2+2u>0$ and require a strictly positive model lower endpoint. This avoids evaluation of a logarithm in the comparison. The floor and level for (6) are proposals. Require $k>h$, both ordering conditions on $b,Y$, and the two squared tests with the exact dyadic $89/64>1.39$ in place of 1.39. A failed check discards that proposal.

For the energy test at a contact use the denominator-cleared form of the [earlier comparison](../../ten-thousand/rescaled/README.md). With $w=H-u_0$, $z=-mw$, $d=1+mu_0>1/2$ and $W_0=A+1-e^A+u_0/500$, require $H<0$ and
$$
 W_0d^5+wu_0d^4+w^2(d^3/2+zd^2/3+z^2d/4+z^3/5)>0 .
$$
This is the lower bound for $\Phi(H)-Z_0$ multiplied by the positive $d^5$. The other codes have the meanings in Section 5 of the main proof.

## 5. Starting domains and results

The implementation uses integer endpoints in units of $2^{-42}$ with the same panel and rectangle indices as [the primary validation](../VALIDATION.md). Leaf models use their center and three normalized variables, including the exponent divided by 131328. Both children cover each parent, including the midpoint face. Here the upper half is visited first. A midpoint must divide its interval into equal positive lengths. Each root must have total weight $2^{38}$ under the weight $2^{38-d}$ at depth $d$, with exactly one more terminal box than splits. A failure at depth 38 or over $10^8$ attempted steps in a root is fatal. Each [transcript](cover.txt) line gives PASS, panel, rectangle, leaves, attempts, greatest depth, splits and the ten termination counts.

| $131328\gamma$ | Leaves | Step attempts | Depth | Code 10 |
|---|---:|---:|---:|---:|
| $[1,1.375]$ | 281,927 | 25,771,100 | 30 | 28 |
| $[1.375,1.875]$ | 217,626 | 20,275,967 | 28 | 33 |
| $[1.875,2.625]$ | 204,990 | 20,569,191 | 27 | 66 |
| $[2.625,3.625]$ | 169,583 | 17,821,457 | 25 | 94 |
| $[3.625,4.875]$ | 140,354 | 15,172,002 | 25 | 88 |
| $[4.875,6.5]$ | 125,960 | 13,774,504 | 25 | 73 |
| $[6.5,8]$ | 73,278 | 7,108,502 | 24 | 60 |
| $[8,10]$ | 76,812 | 7,642,998 | 24 | 83 |
| $[10,13.25]$ | 96,793 | 10,188,235 | 25 | 131 |
| **Total** | **1,387,323** | **138,323,956** | **30** | **656** |

The ordered SHA-256 is 5b690602d2d02ae03ee5d5871cbd0dda32e031a9ce8c7b0d31e53aa4e3bfbdd3. The totals apply to this calculation alone. Both programs are AI-assisted work from the same research effort. Neither is a Lean formalization.
