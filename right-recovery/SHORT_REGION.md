# A polynomial proof for the explicit rate region

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

This note proves (5) of [the explicit rate theorem](REGION.md) directly. It replaces the two large grids of §4 by **23 polynomials of degree at most five**. Each has six positive coefficients after a change of variable. We use the same multiplication method as [the fixed-line proof](POLYNOMIAL.md) and a sharper saturation bound from separate AI review. The remaining arguments of REGION still apply. The result concerns [Gabriel's limiting equations](https://doi.org/10.3934/mbe.2015.12.789).

## 1. Removing the saturation parameter

Use the six bands $l\le\beta\le h$ and the variables of [REGION §4](REGION.md). We always have $\beta x<1$ since $1-\beta x=\alpha/D>0$. At fixed $x$, the derivative in $\beta$ of
$$
              \frac{(1-1.8\beta)(1-x)}{2(1-\beta x)}
$$
has the sign of $(1-x)(x-1.8)$. At $x=1.8$ this expression is $-.4$, independently of $\beta$. It decreases in $x$ at fixed $\beta$. For $1.8\le x\le6$ the whole cost in the proof of (5) vanishes, since $\Xi I(x)/30\le\Xi(63/8+\log 12)/30<.4$ by $\log12<3$. Here $c(x)=0$ as well.

It remains to check $0\le x\le1.8$. The displayed expression is largest at $g=l$ up through $x=1$ and $g=h$ from $1$ through $1.8$. Set
$$
       r_l=1-lx,\quad r_g=1-gx,\quad a_g=(1-1.8g)/2,\qquad
       k=.93-.003=.927,\quad m_h=\Xi/(1-h),\quad \ell_h=2^{23}(1-h)/30.
$$
We will bound $T_s/(\ell f^2)$ by $B j^2/Z^2$ with $B$ constant and $j,Z$ affine on each panel. Then it suffices to prove
$$
  k-6.16c(x)r_l >
       \frac{B j^2}{Z^2}\frac{x}{A(x)}
       \left(\frac{\Xi I(x)}{30}+\frac{a_g(1-x)}{r_g}\right).       \tag{1}
$$
The left side is positive since $c\le1/7$. Thus the positive part on the right would give the same test. All endpoint values at zero are continuous limits.

For the first two bands, $h\le.47$, use
$$
          j=Z=1,\qquad B=\frac{m_h^{20}-1-20(m_h-1)}{\ell_h(m_h-1)^2}.
$$
For the last four bands use
$$
 j=1-8lx/9,\quad F_*=\begin{cases}2&m_h\le2,\\2.005&m_h>2,\end{cases}
 \qquad B=F_*^{20}/\ell_h,\qquad Z=F_* W-1 ,
$$
where $W$ interpolates the following values linearly.

| Band | $10000W(0)$ | $10000W(1/2)$ | $10000W(.82)$ | $10000W(1)$ | $10000W(1.8)$ |
|---|---:|---:|---:|---:|---:|
| $[.47,.48]$ | 10000 | 9768 | 9589 | 9473 | 8698 |
| $[.48,.49]$ | 10000 | 9762 | 9578 | 9458 | 8640 |
| $[.49,.498]$ | 10000 | 9757 | 9567 | 9444 | 8579 |
| $[.498,.5]$ | 10000 | 9752 | 9559 | 9432 | 8526 |

In these four bands $j\ge1/5$. The inequalities $W^{10}\le j$ at the nodes and concavity of $j^{1/10}$ give $0<Z\le U-1$ for $U=F_* j^{1/10}$. For $s\ge16$ use the history estimate of REGION §2 and monotonicity of $T_{20}/f^2$ to get $T_s/f^2\le U^{20}/(U-1)^2$. For $s\le16$ the same upper bound works since $T_s/f^2\le M^{16}$, $U\ge1.7$ and $u^{20}/(u-1)^2$ increases for $u\ge1.7$ with $1.7^{20}/.7^2>M^{16}$. These estimates prove both prescriptions for $B,j,Z$.

## 2. The rational sign checks

For $0\le x\le1/2$ let $y=2x$, $q=.77$, $P=(6y/q+q^6)/7$. For $x\ge1/2$ let $J=63/8+6x/5-22/45$. The two tangent estimates in [POLYNOMIAL §1](POLYNOMIAL.md) give $y^{6/7}\le P$ and $I(x)\le J$ on the respective ranges.

For $x\le1/2$ clear the denominator $(8-y)r_g Z^2$ in (1). A sufficient polynomial is
$$
 \begin{aligned}
 Q_0={}&[k(8-y)-6.16(8/7)(1-y)r_l]r_g Z^2\\
       &-B j^2\left[\frac{7\Xi}{30}x(8-y/8)r_g+\frac{7a_g}{2}P(1-x)\right].
 \end{aligned}
$$
For $x\ge1/2$ clear $r_g Z^2$ and use
$$
 Q_1=k r_g Z^2-B j^2x[\Xi J r_g/30+a_g(1-x)] .
$$

On each panel $[u,v]$ in the table, expand $(1+t)^5 Q_i((u+vt)/(1+t))$. Replace an affine factor $G$ by $G(u)+tG(v)$ and pad each product to five factors with $1+t$. The last column lists the floor of $10^6$ times the **smallest** of the six coefficients for each successive panel.

| Band | Successive nodes | Smallest coefficients, scaled and floored |
|---|---|---|
| $[.01,.45]$ | $0,.5,1,1.8$ | 296154, 474720, 219451 |
| $[.45,.47]$ | $0,.5,1,1.25,1.8$ | 347361, 53601, 9317, 9317 |
| $[.47,.48]$ | $0,.5,.82,1,1.8$ | 318132, 5378, 5378, 21252 |
| $[.48,.49]$ | $0,.5,.82,1,1.8$ | 323894, 8043, 8043, 22345 |
| $[.49,.498]$ | $0,.5,.82,1,1.8$ | 330070, 12453, 12453, 25006 |
| $[.498,.5]$ | $0,.5,.82,1,1.8$ | 337210, 2417, 2417, 16926 |

All are positive. Taking $t\ge0$ covers the panel up to its right endpoint. The leading coefficient is the value at that endpoint. This proves (1) and hence (5) of REGION on the full saturation range where it is needed.

The [direct multiplication](short_region.py) gives [all 138 coefficient floors](short_region.txt). Each line lists $l,h,u,v$, the minimum floor and the six individual floors in increasing order of the power of $t$. From the repository root run

~~~sh
python3 -I -B right-recovery/short_region.py --check
~~~
