# Six polynomial inequalities for the large-exponent result

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

This is an alternative to the panel calculation in [the proof for $\gamma\ge1/20$](LARGE.md) for [Gabriel's system](https://doi.org/10.3934/mbe.2015.12.789) on the fixed line from [Taprooted](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). The argument arose during separate AI review. It reduces the final comparison to 36 positive rational coefficients. It can be checked by polynomial multiplication.

Use the notation of [LARGE §6](LARGE.md). The left side of (8) there is strictly greater than $h=401/10000$. Put $k_*=.93-h$ and $L_*=2^{20}/\lambda_0=1920/257$.

## 1. Removing the roots and logarithm

Interpolate $W$ linearly between consecutive entries in this table.

| $x$ | $0$ | $2/25$ | $1/2$ | $33/40$ | $1$ | $3/2$ | $513/256$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $10000W$ | 10000 | 9963 | 9752 | 9554 | 9430 | 8963 | 8027 |

At each node $W^{10}\le j=1-8\beta x/9$ by direct powering. Since $j^{1/10}$ is concave, $0<Z=2W-1\le 2j^{1/10}-1$ throughout. Consequently
$$
 C(x)/\lambda_0\le L_*\max\{1/16,j^2/Z^2\}.
$$
For $x\le1$ the second entry dominates since $j>1/4$ and $Z\le1$.

On $x\le1/2$ use the tangent bound for the concave power at $y=q^7$ with $q=77/100$ and $y=2x$,
$$
                         y^{6/7}\le P=(6y/q+q^6)/7 .
$$
On $x\ge1/2$ use $I(x)\le J=63/8+6x/5-22/45$. Indeed the tangent to $\log(2x)$ at $x=5/6$ has slope $6/5$ and $\log(5/3)\le23/45$ by the inverse hyperbolic tangent bound of LARGE §6 at $1/4$. For $x\ge1$ the price term $1/16$ is covered because $L_*\Xi xJ/(16\cdot30)<k_*$, checked at the right endpoint by monotonicity.

## 2. Sign checks

Subtract $h$ in (8), insert the bounds above and multiply by the positive denominators $(8-y)Z^2r$, $Z^2r$ or $Z^2$, respectively. Positivity of the following expressions suffices.

For $0\le x\le1/2$ use
$$
 \begin{aligned}
 Q_0={}&\left[k_*(8-y)-\frac{307}{50}\frac87(1-y)r\right]Z^2r\\
        &-L_*j^2\left[\frac{7\Xi}{30}x(8-y/8)r+\frac{7\beta}{20}P(1-x)\right].
 \end{aligned}
$$
For $1/2\le x\le1$ and $1\le x\le1/\beta$, respectively, use
$$
 \begin{aligned}
 Q_1&=k_*Z^2r-L_*j^2x\left[\frac{\Xi}{30}Jr+\frac{\beta}{10}(1-x)\right],\\
 Q_2&=k_*Z^2-L_*j^2x\,\frac{\Xi}{30}J .
 \end{aligned}
$$
In particular no division by $r$ is needed at $x=1/\beta$.

On each interval with endpoints $a_0,b_0$ from the table, $Z$ is affine. Expand $(1+t)^5 Q_i((a_0+b_0t)/(1+t))$ in powers of $t$. For an affine factor $F$ this simply replaces it by $F(a_0)+tF(b_0)$, inserting factors $1+t$ until there are five factors in each product. The table gives the floors of the coefficients multiplied by $10^6$.

| Interval | Constant | $t$ | $t^2$ | $t^3$ | $t^4$ | $t^5$ |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 63205 | 226588 | 322131 | 235697 | 95383 | 18435 |
| 2 | 18435 | 66918 | 1107784 | 2691562 | 2277800 | 645441 |
| 3 | 93974 | 259326 | 250846 | 102855 | 22126 | 4872 |
| 4 | 4872 | 22247 | 59131 | 88508 | 64426 | 17677 |
| 5 | 35286 | 179926 | 547377 | 873858 | 645176 | 174055 |
| 6 | 174055 | 965843 | 2180356 | 2428920 | 1306072 | 265719 |

All entries are positive. Taking $t\ge0$ covers the interval up to its right endpoint. The leading coefficient gives the value at that endpoint. This proves the claimed lower bound, stronger than $1/40$ used in [LARGE.md](LARGE.md).

The [direct product checker](polynomial.py) reproduces the [exact floors](polynomial.txt) with standard-library fractions. From the repository root run

~~~sh
python3 -I -B right-recovery/polynomial.py --check
~~~
