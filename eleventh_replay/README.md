# Independent interval checks for the one-eleventh theorem

[Main proof](../ELEVENTH.md) · [Low-side lemma](../ELEVENTH_LOW.md)

The checks below were written separately from the primary verifiers. They share the theorem, the energy, and the underlying inequalities. They change the integral enclosures, other estimates and the subdivisions. Neither implementation is a formal verification of the analytic proof.

## Reproduction

Start in this directory. Keep assertions enabled. The recorded run used Python 3.9 and Clang with C++17 and 128-bit integers. The compiled library is a local build product. The programs use standard libraries and read no external data.

```sh
python3 -I -B low_review.py
python3 -I -B high_review_tail.py
clang++ -std=c++17 -O3 -ftrapv -fsanitize=undefined -fsanitize-trap=undefined -shared -fPIC high_review_lag.cpp -o high_review_lag.so
python3 -I -B high_review_fast.py
```

| Part | Recorded results | Terminal regions |
|---|---|---:|
| $0<y\le1$, $D\le x<1$ | [low_review.txt](low_review.txt) | 2,204 |
| $0<y\le1$, $x<1$, $D>x$ | [low_review.txt](low_review.txt) | 82,016 |
| $1\le t\le3$, $x<1$, $D>x$ | [high_review.txt](high_review.txt) | 93,846 |
| $t\ge3$, $x<1$, $D>x$ | [high_review_tail.txt](high_review_tail.txt) | 327 |

## Low side

[low_review.py](low_review.py) uses a fixed grid of scale $15\cdot2^{56}$. It uses the same five rows and includes the common faces of the closed pieces. It bounds logarithms by repeated square roots followed by rational inequalities. Integral enclosures use the panel method from [UNIFORM_TENTH](../UNIFORM_TENTH.md#6-finite-verification). Chords of a convex factor integrated against $v\,dv$ give an upper bound and Jensen on each panel gives a lower bound. The two sign checks are those of [the low-side lemma](../ELEVENTH_LOW.md). Area and volume assertions include the excluded boxes.

## High side

[high_review.py](high_review.py) uses exact rational endpoints and integer enclosures on a $10^{-14}$ grid. It replaces the closed integral formulas by chords and bounds the variation in $x,w$ to reduce the number of boxes. It checks the gamma range internally for each $(X,w,t)$ box. The [tail](high_review_tail.py) uses a separate two-dimensional chord check.

To bound the variation write $x\in[x_0,x_1]$, $w\in[w_0,w_1]$ and $a_0=x(1-w)$. Raise the coefficients in $\eta(I_1-I_2)+11\ell I_2$ to upper bounds $\eta,P$ with $P\ge\eta$. The first integral is convex in $w$. Its derivative in $x$ and the derivative of the transformed $I_2$ in $a_0$ are the integrals of
$$
 \frac{v(1-v)}{(1-Xv)^2(1-w+wv)},\qquad
 \frac{v(1-v)}{[1-(1-a_0)v]^2},
$$
respectively. Both are bounded below using $x_1,w_0$ and Jensen on eight panels against $v(1-v)\,dv$. Denote the lower bounds by $d_1,d_2$. If $J_0,J_1$ bound $I_1(x_1,w_0),I_1(x_1,w_1)$ from above and $J_2$ bounds $I_2(x_1,w_0)$ from above, put $\Delta=w_1-w_0$ and $g_0\le g$. The following affine function bounds $T/a-1/(\lambda X)$.
$$
\begin{aligned}
 A_1={}&\eta J_1+(P-\eta)J_2-g_0(1-w_1)/w_1\\
 &-\min\{\eta(J_1-J_0)+g_0\Delta/w_1^2,\ (P-\eta)d_2x_0\Delta\},\\
 A(x)={}& A_1-[\eta d_1+(P-\eta)d_2(1-w_0)](x_1-x).
\end{aligned}
$$
Interpolate $I_1(x_1,w)$ in $w$, subtract the lower derivative times the $x$ displacement and use $x_1(1-w_0)-x(1-w)\ge(1-w_0)(x_1-x)+x_0(w-w_0)$. Bound $-g_0(1-w)/w$ by its tangent at $w_1$ and maximize the resulting affine expression at the two $w$ endpoints.

If $A_1>1$, raise $A(x_0)$ to at least one while retaining affine interpolation. Write $P_i=A(x_i)-1,\ L_i=A(x_i)+G$, $Q=4F_{\min}/(11w_1)$. After clearing the denominator in (5) of the main proof, the desired strict inequality follows if all four sums of
$$
 P_i[Q+(1-x_j)L_k]-x_j Q L_k
$$
over $i,j,k\in\{0,1\}$ with prescribed $i+j+k$ are negative. They are the Bernstein coefficients of the cubic up to positive factors. Otherwise the lower $L_0$ and upper $v=\max_i P_i/x_i$ suffice for the quadratic test when $x_0>0$. The replay also uses the cubic logarithm tangent from the low-side lemma in this test.

The first attempt uses a single bound for all $\gamma$. If necessary, a successful algebraic check above $1/n$ leaves the interval below $1/n$. A history check can handle all of it or the program can continue with closed intervals $[1/m,1/n]$ with $m>n$. Each accepted interval is checked directly. The final interval at zero uses the limiting estimates. A failed attempt requests subdivision of the spatial box.

The [driver](high_review_fast.py) calls the [compiled lag routine](high_review_lag.cpp) after a second outward rounding to a $10^{-9}$ grid. For $\gamma\le1/n$ the routine evaluates the lower power $(1-q_*s/n)^n$ by integer repeated squaring with floors. It uses a fourth-degree lower Taylor step for the exponential. For the affine increment in Section 3 of the main proof it uses $1+v/2\le(e^v-1)/v\le1+v/[2(1-v/3)]$ for $0<v<3$, directly from the exponential series. The upper bound is needed only for a positive increment, with the global cap as fallback. The integral update keeps the quadratic Taylor contribution when the lower rate is positive. The pure Python counterpart uses a finer grid and can take longer or give different counts.
