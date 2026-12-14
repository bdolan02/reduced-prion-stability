# How the first-loss threshold moves

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

For [Gabriel's autonomous limiting equations](https://doi.org/10.3934/mbe.2015.12.789), the [neighborhood theorem](NEARBY.md) identifies the threshold $\gamma_*=\gamma_f$ with a smooth fold near [Taprooted's line](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). This identification lets us compute derivatives of a **global attraction threshold** using just one periodic orbit. All changes below keep the other normalized coordinates fixed.

## 1. Signs and a transition at positive incidence exponent

Use $a=\delta/\mu$, $b=Q_*/V_*$, $\beta=\omega M_pQ_* /(1+\omega M_pQ_*)$ and $p$ as in [the normalization](../lower-gap/ROBUSTNESS.md#1-normalization-and-compactness). For convenience use two dimensionless ratios
$$
 A=16384a,\qquad B=8404992b .
$$
These symbols are local to this note. The central point is $(A,B,\beta,p)=(1,1,256/513,0)$. The [certified derivative intervals](sensitivity.txt) at this point are as follows.

| Derivative of $\gamma_*$ | Lower bound | Upper bound |
|---|---:|---:|
| With respect to $A$ | 0.0008174934137 | 0.0008174934138 |
| With respect to $B$ | 0.0002554127901 | 0.0002554127902 |
| With respect to $\beta$ | 0.0007544874474 | 0.0007544874475 |
| From the right in $p$ | 0.0789582559160 | 0.0789582559161 |

All four derivatives are positive. By smoothness there is a relative rectangular neighborhood of this point on which the threshold is strictly increasing separately in each coordinate. This is a local assertion. No numerical size for the neighborhood follows from the table. The coordinates are independent in the normalized parameter domain. A change in an original rate can change several coordinates at once.

For example, fix $(A,B,\beta)=(1,1,256/513)$ and let $\gamma_0$ be the central threshold. At $\gamma=\gamma_0$ every sufficiently small **positive** $p$ gives global asymptotic stability. For all sufficiently small $\eta>0$, at $\gamma=\gamma_0+\eta$ there is a unique local separating value
$$
 p_c(\eta)=c_p\eta+O(\eta^2),\qquad
 12.6649200694<c_p<12.6649200695 .
$$
In a common sufficiently small interval $0\le p<p_0$ the alternatives are

* $0\le p<p_c(\eta)$ gives exactly two positive cycles,
* $p=p_c(\eta)$ gives just the fold cycle,
* $p_c(\eta)<p<p_0$ gives global asymptotic stability.

Here periodic orbits are counted up to time shift and exclude the equilibrium, which remains locally asymptotically stable. Apply the inverse function theorem to $\gamma_f(p)-\gamma_0$. The coefficient $c_p$ is the reciprocal of the fourth derivative entry. Shrink $\eta$ and $p_0$ so that the [nearby classification](TWO_CYCLES.md#5-the-same-endpoint-for-nearby-lines) applies. For example, the two paths $p=12\eta$ and $p=13\eta$ are on opposite sides for all sufficiently small positive $\eta$. The argument makes no assertion about a fixed finite increment.

## 2. A common chart for all derivatives

Use normalized states $n=V/V_*$, $Y=W^{1/\gamma}Q/Q_*$ and $Z=Q/Q_*$. Write $\alpha_0=257/513$, $m=1/128$ and use time $m\mu t$. Work in
$$
 x=\log(Y/257),\quad y=\log(Z/257),\qquad
 X=(n/\alpha_0-1)/m,\quad E=e^x,\qquad H=X+mBE .
$$
The section is $x=-1$. This chart is smooth and invertible near the fold at every parameter considered. At the central point it is precisely the [original shooting chart](../periodic-fold/PROOF.md). Define
$$
 K=65664\,\beta\exp(y+p(x-y)),\quad
 O=\frac{128(256-513\beta)}{257},\quad M=O+K,\quad D=1+M/128 .
$$
In particular $D=(1-\beta+\beta Y^p Z^{1-p})/\alpha_0$ and at the central point $M=32768e^y$. With $r=6400\gamma$, the field is
$$
 \begin{aligned}
 x'&=(H-BE/128-M)/D,\\
 H'&=(256A+B)/257-AH/128-B(1-A/16384)E,\\
 y'&=128\big(\exp((r/6400)(x-y))-1\big).
 \end{aligned} \tag{1}
$$
Indeed $P=n/(\alpha_0 D)$ gives $x'=(P-1)/m$. The equation for $X$ is $X'=(A+B/513)/\alpha_0-A(1+mX)-BEP$. Adding $mBE x'$ cancels the term involving $P$ and gives (1). The $p$ derivative at zero is legitimate since the field is smooth through zero for positive states. Only admissible parameter choices are used in the conclusions.

## 3. Differentiating the closing equations

Write $G$ for the time-$L$ state under (1) minus the starting state $(-1,H,y)$. The earlier fold proof gives
$$
 G=0,\quad \det[G_H,G_y,G_L]=0,\qquad D_0=\det[G_y,G_L,G_r]\ne0 .
$$
All columns are partial derivatives in this chart at the central fold. For $\xi$ one of $A,B,\beta,p$ differentiate $G=0$ along the moving fold. Take the determinant with the columns $G_y,G_L$ first. The dependence on $H$ cancels by the vanishing determinant, even though the fold mark may move. This gives
$$
 \boxed{\displaystyle\partial_\xi\gamma_*=
 -\frac{\det[G_y,G_L,G_\xi]}{6400D_0}.} \tag{2}
$$
The equivalence with the first loss uses the global exclusion below the fold and the classification at equality. The derivative of a continued fold alone would give no such identification.

## 4. Reproducible calculation

The [checker](sensitivity.cpp) uses the [earlier fold cube](../periodic-fold/point.txt) of radius $10^{-22}$ and the same outward interval grid with denominator $2^{224}$. It takes $G_y,G_L,G_r$ from the central variational calculation. It integrates the three states and their first derivatives in $(A,B,r)$ and then in $(\beta,p,r)$ at fixed starting $(H,y)$ and fixed $L$. Thus no derivative of the initial state in this chart is inserted. In each group it checks consistency of the enclosed endpoint with the periodic point and of the $r$ column with the other calculation.

For each panel normalized to time in $[0,1]$ use the ordinary Taylor recurrence with the field in (1), multiplying by panel duration. For $W=\exp((r/6400)(x-y))$ the auxiliary equations in scaled time are
$$
 E'=Ex',\qquad K'=K\big(y'+p(x'-y')\big),\qquad
 W'=W(r/6400)(x'-y').
$$
The constant offset $O$ contributes in the zeroth time coefficient of $M$ only, including its parameter derivatives. For $x'$ multiply through by $D$, subtract all products with positive-order coefficients of $D$, and divide by the constant coefficient of $D$. All recurrences operate on values and first partials with the ordinary product rule. Strict Picard inclusion for the twelve coordinates bounds each full panel. At order $N$ use terms through degree $N-1$ from the initial enclosure and the degree-$N$ term from the full panel enclosure for the remainder. This is the [interval Taylor argument](../periodic-fold/PROOF.md) applied to the extended field.

The [two runs](sensitivity.txt) use $(288,40)$ and $(320,42)$ for panels and order. Both give the displayed bounds. The signs concern the first loss in a mathematical model. They do not predict an experimental effect or prescribe a biological intervention.
