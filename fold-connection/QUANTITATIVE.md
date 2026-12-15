# Periods, marked states and the size of the coexistence region

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

Use the parameters and units in the [fold theorem](README.md) for [Gabriel's equations](https://doi.org/10.3934/mbe.2015.12.789) through [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). All orbit counts and comparisons below refer to the [certified component](surface/README.md).

## Which cycle has the longer period?

Fix $\gamma_-<\gamma<\gamma_+$ and $0\le p<p_f(\gamma)$. Use subscripts $A$ for the attracting cycle and $B$ for the saddle. Their least periods in original time satisfy

$$
 T_A>T_B.
$$

As $p$ rises towards the fold at this fixed $\gamma$, $T_A$ strictly decreases and $T_B$ strictly increases. They tend to the same value. At their respective marks $x=-1,H<0$ one has $V_A<V_B$, $Q_A<Q_B$ and $W_A>W_B$. These comparisons of the states concern that section only.

**Proof.** On $G=0$ with $r$ fixed, differentiate in $H_0$ while solving for $y_0,L,s$. In the [column notation](README.md#1-the-marked-equations) put $Y=-\det[a,c,d]$ and $N=\det[b,a,d]$. Cramer's rule gives

$$
 \frac{\partial y_0}{\partial H_0}=Y/B_s,\qquad
 -\frac{\partial L}{\partial H_0}=N/B_s.
$$

The [tile checks](surface/tiles.cpp) require strict positivity of each of $4Y-B_s$, $5B_s-4Y$, $4N-3B_s$, $3B_s-2N$ and $B_s$ on the entire free cube. Therefore

$$
 \frac14 < \frac{\partial y_0}{\partial H_0}<\frac54,\qquad
 \frac34 < -\frac{\partial L}{\partial H_0}<\frac32 .
$$

The marked $H_0$ values satisfy $H_A<H_B$, with all intermediate points covered by the surface at the same $r$, though generally at different heights. Integrating along that interval, with $\Delta H=H_B-H_A$, gives

$$
 96\Delta H < T_A-T_B <192\Delta H,\qquad
 \frac14\Delta H < \log(Q_B/Q_A) <\frac54\Delta H.
$$

Here $T=128L$, $Q=e^{y_0}/2$, $\tau V=1+mH_0-m^2e^{-1}$ and $W=e^{\gamma(-1-y_0)}$ at the mark. The two $H_0$ values move strictly towards one another with increasing $p$ by the signs of $S_H$. This proves the assertions. It also shows that either $(\gamma,T)$ or $(\gamma,Q_{\rm mark})$ gives smooth coordinates on the disk, including at the folds. Both maps are injective with nonsingular derivatives in the marked chart.

As a consequence, the [full period range](periods/README.md) on this component is determined by the boundary circle at $p=0$.

The period gap closes at a square-root rate. At the fold evaluate $N$ and $J$ as in the [shooting calculation](README.md#2-detecting-and-orienting-a-fold). Then

$$
 \lim_{p\uparrow p_f(\gamma)}
 \frac{T_A-T_B}{\sqrt{p_f(\gamma)-p}}
 =256 N\sqrt{\frac{1280}{-J}}>0 .
$$

Indeed $S_H=0$ and $S_{HH}=J/B_s^2$ there. Taylor's theorem gives $|H_0-H_f|/\sqrt{p_f-p}\to B_s\sqrt{1280/(-J)}$ on each side. Use the formula for $-L_H$ and the two displacements to obtain the limit. This argument compares the periods even when separate interval enclosures of the periods would overlap.

In fact, setting $\varepsilon=p_f(\gamma)-p$, the difference between the period gap and its displayed coefficient times $\sqrt\varepsilon$ is $O(\varepsilon^{3/2})$ uniformly over the physical pairs as $\varepsilon\downarrow0$. In the [signed disk coordinate](surface/README.md#4-global-coordinates-on-this-component) the two roots are $u=\mp\sqrt{640\varepsilon}$. The smooth function $128L(H_0(u,r),r)$ has bounded third derivative in $u$ on the compact disk, including by local extension at its boundary. The even terms through degree two cancel on subtraction. The same argument gives

$$
 \log(Q_B/Q_A)=2Y\sqrt{\frac{1280}{-J}}\,\sqrt{\varepsilon}
 +O(\varepsilon^{3/2})
$$

with the coefficients evaluated at the corresponding fold.

## Two simple parameter rectangles

Every parameter pair in either of the following **closed** rectangles has an attracting cycle and a saddle cycle in the component, in addition to a locally attracting equilibrium.

| $\gamma$ | $p$ |
|---|---|
| $[1/1000,1/500]$ | $[0,1/500]$ |
| $[3/2000,1/625]$ | $[0,7/1000]$ |

Unimodality of $p_f$ puts the minimum on each horizontal interval at an endpoint. The [exact endpoint tests](geometry.out) use the rational polynomial and the entire free radius at each endpoint. In the first case both heights exceed $0.00232$, and in the second both exceed $0.00701$.

## Width near the highest fold

For fixed $0\le p<p_m$ write $w(p)$ for the distance in $\gamma$ between the two folds. With $r_m=6400\gamma_m$,

$$
 \lim_{p\uparrow p_m}\frac{w(p)}{\sqrt{p_m-p}}
 =\frac{2}{6400}\sqrt{\frac{1280}{-s_f''(r_m)}}
 \ \in\ (0.01420387937523,0.01420387937525).
$$

Taylor's theorem at the maximum gives the formula, since $s=640p$. The two displacements are taken with opposite signs. Expanding the inverse of the signed coordinate $v$ at zero gives the same cancellation of even terms as above, so the error in $w(p)$ after its leading term is $O((p_m-p)^{3/2})$. For every $p_0\le p<p_m$ both roots in $r$ lie in $[9.8,10]$, where $-0.70<s_f''<-0.57$. The same argument with the two intermediate second derivatives gives the uniform bounds

$$
 0.01336\sqrt{p_m-p}<w(p)<0.01481\sqrt{p_m-p}.
$$

The [rational calculation](geometry.py) squares positive endpoints to verify the displayed bounds using the [peak enclosure](anchors.out) for the limit.

## Area in the specified parameter coordinates

Count each parameter pair once, even where two orbits project to it. The [same calculation](geometry.out) gives

$$
 0.0000058823182858
 < \int_{\gamma_-}^{\gamma_+}p_f(\gamma)\,d\gamma
 < 0.0000058823182868 .
$$

To obtain these bounds take the upper endpoint of the enclosure for $\gamma_-$ and the lower endpoint for $\gamma_+$. On the intervening interval integrate each predictor for $s_f$ exactly, changing from its affine coordinate to $r$. Charge the length of each piece times its uniform free radius as error. Divide by $640\cdot6400$ to recover the requested units. The omitted slivers have nonnegative area bounded by their combined width times the upper bound for $p_m$. This is an area in the $(\gamma,p)$ plane. It has no probability interpretation and does not measure the area of all failures of global attraction.
