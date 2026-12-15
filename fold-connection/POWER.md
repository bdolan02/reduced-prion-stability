# Holding the power of W fixed

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

In [Gabriel's equations](https://arxiv.org/abs/1406.1807) the incidence term depends on $W^{p/\gamma}Q$. One may therefore wish to hold the power $\kappa=p/\gamma$ fixed as $\gamma$ varies. This is a different slice from keeping $p$ fixed. We use the rates of [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) and the [fold notation](README.md).

**Corollary.** The maximum of $\kappa$ on the represented fold curve is achieved at a single point on its rising part. At that point,

$$
\begin{aligned}
 0.001422746957865786599245&<\gamma<0.001422746957865786599246,\\
 0.006763408051523762224433&<p<0.006763408051523762224434,\\
 4.75376736118228376375464&<\kappa_*<4.75376736118228376375465 .
\end{aligned}
$$

For each $0\le\kappa<\kappa_*$ the ray $p=\kappa\gamma$ crosses this fold curve exactly twice. The [disk theorem](surface/README.md) then gives a circle of periodic solutions on this ray. There are two members at each $\gamma$ strictly between the crossings, one attracting and one saddle, and one fold cycle at each crossing. For $\kappa=\kappa_*$ the ray is tangent and meets the component in just one orbit. For $\kappa>\kappa_*$ there are none **in this component**.

## Proof

Along the curve put $k_f(r)=10s_f(r)/r$. Its derivative has the sign of

$$
 A(r)=r s_f'(r)-s_f(r).
$$

From $r_-$ through $6.3$ the [closed rows](curve.out) give $1<s_f'<3/2$. Since $s_f(r_-)=0$ and $r_->5.3$, one has $s_f(r)<3/2$ there and $A>0$. From $6.3$ onwards the [same rows](curve.out) and their [extension](descending.out) give $s_f''<0$. Thus $A'=r s_f''<0$ up to $r_+$. Already at the maximum of $s_f$ one has $A=-s_m<0$. This proves strict increase followed by strict decrease of $k_f$, with a quadratic maximum. Both endpoint values are zero. Everywhere on the disk at given $r$, $10s/r\le k_f(r)$ with equality only at the fold.

At a fixed $\kappa$ use the disk coordinate $u$ from [§4 of the surface proof](surface/README.md#4-global-coordinates-on-this-component). Its equation on the ray becomes

$$
 u^2=s_f(r)-\kappa r/10.
$$

For $\kappa<\kappa_*$ the right side is strictly positive between the two simple zeros and vanishes at them. The two signs of $u$ join smoothly at each simple zero by the implicit function theorem. This is a circle, isolated in the fixed-power slice by the isolation of the entire disk. For $\kappa=\kappa_*$ the right side has just one double zero and is otherwise negative.

To enclose the maximum add the fifth equation $r B_r+s B_s=0$ to $R=0$. This is equivalent to $A=0$ along the fold since $B_s>0$. The [derivative code](special.hpp) differentiates the third determinant column $rG_r+sG_s$, including the two product-rule terms. The [point check](power.out) uses a cube of radius $10^{-26}$ about [a rational seed](power.txt). The [inclusion](extended.out) identifies the resulting root with the one on the connected curve.

There is also a coordinate description on the full disk. With $r_\kappa$ the maximizer of $k_f$, put

$$
 u_\kappa=\sqrt{10/r}\,u,\qquad
 v_\kappa=\operatorname{sgn}(r-r_\kappa)\sqrt{\kappa_*-k_f(r)}.
$$

As for the incidence maximum, strict derivative signs away from the maximum and the quadratic test there give smooth coordinates with positive diagonal derivatives. In these coordinates $\kappa=\kappa_*-u_\kappa^2-v_\kappa^2$. The fixed-power circles are concentric. The [persistence argument](ROBUSTNESS.md#first-loss-along-rays-of-sufficiently-small-fixed-power) gives an additional global conclusion for sufficiently small powers.

## Integer powers

Each pair below bounds the corresponding $\gamma$ strictly. The [rational sign checks](powers.py) use the polynomial error over each segment, including the larger radius for the descending continuation. The exact sign changes are recorded in [units of $10^{-12}$](powers.out).

| Power | First crossing | Second crossing |
|---:|---:|---:|
| 1 | (0.000896801608, 0.000896801611) | (0.002039511989, 0.002039511992) |
| 2 | (0.000972529604, 0.000972529607) | (0.001940151057, 0.001940151060) |
| 3 | (0.001062328221, 0.001062328224) | (0.001826223783, 0.001826223786) |
| 4 | (0.001184205325, 0.001184205328) | (0.001679882546, 0.001679882549) |

For example, at power four the entire closed interval $1/800\le\gamma\le1/640$ lies strictly between the crossings. The same inclusion holds for powers one through three. No claim of global attraction at power five follows from the upper bound on this family.
