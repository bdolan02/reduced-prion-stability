# Validating the two-surface calculation

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

This is part of [the proof](EXTENSION.md). The [source](cover.cpp), [step routine](advance.hpp), [tests](dynamic.hpp), [scalar checks](bounds.py) and [expected transcript](cover.txt) accompany it. The [replay](verify.py) checks [19 pinned inputs](inputs.sha256) from [22d7411](https://github.com/bdolan02/reduced-prion-stability/tree/22d74115d7d2843eb1b6b80741e6be3bc991d76d). It reproduces the earlier trap output, recomputes the rational margins here, compiles from source and regenerates every tree in temporary storage.

## 1. Domains and bookkeeping

The common interval in $q=40000\gamma$ is $[32,32.5]$. The maximum roots split $[-.625,9]$ at $1,2,3,4,5,6$ and use $-18\le y\le-5.5$. The contact roots split $[-52,128]$ at $-8,9$ in $H$ and use $-160\le x\le-18$. At a maximum $H=32768e^y+me^x$. The contact coordinate $y$ is fixed at $-18$. See [the necessity of both surfaces](EXTENSION.md). The input lower bound on the true maximum is strict. The numerical boxes include both faces even where these are redundant.

Each node is bisected at an exact midpoint in one of its three coordinates or is closed by a positive decision. Preorder digits 0–2 designate split axes, low child first. The letters A through J encode decisions 1–10. There is no accepted decision 7. Each root must have total weight $2^{38}$ with a leaf at depth $d$ contributing $2^{38-d}$. The coordinates and centers, including the last possible level at depth 38, are integer multiples of $2^{-42}$ of magnitude at most 160. Their scaled integers fit the exact range of binary64. The original affine models use normalized coordinates $[-1,1]^3$. In particular the entire parameter interval of the node enters the division by 40000.

The Python checker recovers all closed boxes on the integer lattice. It checks the root labels, split parity and order, depth, decision types, total volume, counts and SHA-256 hashes of the regenerated trees. The scaled volume is
$$
 (32.5-32)\big((77/8)(25/2)+142\cdot180\big)=410885/32.
$$
Depth and step limits can only cause subdivision or failure. A split heuristic has no mathematical force. A missing terminal, exception at the depth limit or mismatch fails verification. A regenerated hash alone would not establish the differential inequalities.

## 2. Arithmetic and step remainder

Use IEEE binary64, round to nearest with ties to even, gradual underflow, ordinary evaluation without excess precision, reassociation, contraction or fast math. The program checks the evaluation format, mode and subnormal behavior. The [cubic arithmetic proof](../first-loss/ARITHMETIC.md) and [step proof, §§2–3](../lower-gap/VALIDATION.md) apply with the changes below. The earlier [peak arithmetic](../first-loss/peak.hpp) and [contact energy comparison](../first-loss/exit_check.hpp) are used verbatim.

A model consists of terms through total degree three and an absolute error. The norm sums the absolute coefficients and the error with inflation. Products charge discarded terms, both errors and rounding. Reciprocals use a residual expansion with a strict norm check. The exponential uses range reduction by 64, degree 20, six squarings and a relative margin $4\cdot10^{-12}$ plus a floor. Below $-50$ the radius $2\cdot10^{-22}$ suffices. The force $G$ uses a degree-12 series with argument norm below $.25$. The inherited scalar margins are rechecked in [bounds.py](bounds.py).

For fixed input in a leaf the selected affine time $h$ has binary coefficients and is held fixed during $0\le\theta\le1$, with $ds/d\theta=h$. The upper bound on its absolute value must lie between $10^{-10}$ and 4. For $a,b,c$ the respective velocities of $x,H,y$ in $\theta$ use the coefficient identities
$$
 (1+mK)a=h(K-H+mE),\quad b=h(mH-1+lE),\quad c=-hG,
$$
$$
 E_\theta=Ea,\qquad K_\theta=Kc,\qquad
 G_\theta=\gamma(128+G)(a-c).
$$
Convolution supplies velocities through degree 11, hence states through degree 12. The error uses an absolute bound on each velocity coefficient of order 12 at **every** intermediate point, divided by 13. All six deep negative-$x$ rows, the remaining width $.5$ and the corresponding exponential caps are as in [the enclosure proof](../lower-gap/VALIDATION.md). The maximum width in $x$ is 84 and the width in $y$ is $.5$.

For the present exponent range validate $.00079<g\le\gamma\le a_+<.000829$ with the lower and upper model endpoints. The actual dyadic root ranges and the charged scalar division leave a strict buffer at both ends. The [constant check](bounds.txt) gives
$$
 128e^{.25+.000829\cdot84.5}<180.
$$
Thus the variation allowance for $G$ is now $180a_+(r+.5)$ for width $r$. The initial $K$ change is bounded by $1.4K_0\lVert h\rVert$ times the resulting force bound since $2(e^{.5}-1)<1.4$. All higher majorants use the upper exponent itself. The first-exit tests, convolutions, numerical size guards and allowance 1.01 for the final remainder are unchanged. In particular the positive recurrence loses at most $(1+10^{-11})^{49}<1.000001$ as in the cited proof. Both upper and lower exponent guards are below one and well away from zero, as required for its magnitude estimates.

## 3. Terminal comparisons

Use $c=-79/16$ on the entire strip. The earlier small-argument estimate for $J$ is replaced by the explicit degree-four lower bound at $.6$ in [§2](EXTENSION.md). For each local maximum bound $M_0$ round it up to a row $2+i/2$, $0\le i\le14$. The scalar checker proves
$$
 \Phi(-L_i)>\min\{5028,\max(f(-.625),f(2+i/2))\}
$$
using the positive series through degree 64 for the left side. Convexity and (3) of the proof justify this even if $M<0$. The highest rows use the global energy bound. At contact starts use the polynomial upper bound on $Z_0$ and the outward exponential comparison from [the preceding validation, §4](../lower-gap/VALIDATION.md) to choose $M_0$. The upper bound $8.53125$ is always available. It is safe to skip any tightening.

For (4) of the proof, the nonnegative operations giving the gain round down. The cost rounds up with $z=L_i/128$. A proposed logarithm bound is accepted only if it is positive, less than 1 and its validated lower exponential exceeds the upper bound for $1+256e^Y$. Otherwise $17/16$ suffices for every $Y\le c$. The early refusal test can only skip this comparison.

For (5) the constant is **132**, since $128e^{30\cdot.000829}<132$. The upper bound on $H$ must be at most 126. The trial floor and target must satisfy $-20\le b<Y<c$. Roots and logarithms are used to propose these numbers. The test of $k>h$, the two squared inequalities and their outward rounding are what certify them. Use an upper bound on $2le^{M_0}$ for the first and a lower bound for the second. The stored value 1.3901 exceeds $1.39>2\log 2$. When using (4) before (5), $126m-1+e^c<0$ preserves the required bound on $H$. The second clock and distinguishable arithmetic are described [separately](rescaled/README.md).
