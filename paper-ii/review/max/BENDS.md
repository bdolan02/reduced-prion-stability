# How curvature locates the four signed edges

[Paper II](../../../Paper-II.pdf) · [Supplement](../../README.md) · [Proof map](../../GUIDE.md) · [Verification](../../VERIFICATION.md)

## 1. Conventions, graph and reference data

Use $`p=0`$, $`\gamma=1/640`$, the fixed rates in the [public count](../../../witness-count/README.md), and the saddle $`S`$ in the chart for Gabriel’s ODE due to Taprooted. Write $`z=(x,H,y)`$, $`\Phi_\tau`$ for the forward scaled flow, $`f`$ for its vector field, $`m=1/128`$, and $`z_*=(-1,H_*,y_*)`$ for the saddle mark of scaled period $`L`$. Let $`\tau`$ denote phase in scaled time and $`\theta=128\tau`$ phase in original time. The launches are

```math
 z(\tau)=\Phi_\tau(z_*),\qquad
 z_s(\tau,d)=z(\tau)+E e_H,\quad
 E=sV(\tau)d/128,\quad s\in\{-1,1\},
```

```math
 V=8192+64H-e^x/2,\qquad D=1+256e^y .
```

This corresponds to $`V_s=V(1+sd/2)`$ at unchanged $`W,Q`$. Thus $`d`$ measures the full gap relative to the central $`V`$. The finite conclusions apply to $`0<d\le10^{-6}`$.

On $`x=-1`$ use the physical graph $`H=h(y)`$ of the stable surface, with $`h(y_*)=H_*`$. Its slope lies strictly between $`.989`$ and $`1.009`$. The graph is smooth there by transverse intersection of the embedded surface with the section and the finite graph slopes. The smaller-box proof in [REVIEW.md](REVIEW.md), §4, gives $`u=c(v)`$, with secants above $`1.646`$ on $`|v|\le.0005`$. Since $`y=v+.403c(v)-8.944704379`$, the physical graph covers $`|y-y_*|\le.0008`$ by

```math
 (1+.403\cdot1.646)(.0005-10^{-9})>.0008.
```

The sign of $`H-h(y)`$ agrees with that of $`u-c(v)`$ inside the tested region. Indeed increasing $`H`$ at fixed $`y`$ increases $`u`$ and decreases $`v`$, and $`c`$ is increasing. Positive means approaching $`e`$, negative means approaching $`A`$, and equality means approaching $`S`$.

[The saddle enclosure](../../results/seed.out) is the radius-$`10^{-46}`$ result. The [shared bounds](../../claims.hpp) take each time from a decimal lower value and add an interval from zero to $`10^{-33}`$, in **original** time. [The phase program](../../phase.cpp) checks inclusion of its slope and both roots. [The curvature program](../../bends.cpp) checks inclusion in the shared curvature cap. Compare the printed [phase](../../results/phase.out), [curvature](../../results/bends.out) and [finite edge](../../results/edges.out) results.

## 2. Fixed-time and hitting derivatives

The three jet columns are independent input directions. The six stored second entries are **ordinary** second partials in the order $`11,12,13,22,23,33`$. [periodic-fold/flow.hpp](../../../periodic-fold/flow.hpp) adds both first-derivative cross terms in products, including twice the diagonal term. The inverse rule follows by differentiating $`z z^{-1}=1`$ twice. The exponential contributes $`e^z(z_{ij}+z_i z_j)`$. The symmetric unpacking in `Jet`, [bends.cpp](../../bends.cpp), and the quadratic evaluation apply the correct mixed factor twice upon contraction.

At a crossing let $`J,Q`$ be the first and second derivatives of the flow at **fixed** final time, $`a=Jv`$, $`b=Q[v,v]`$, with $`f`$ and $`F=Df`$ evaluated at the hit. Put $`\Pi w=w-f w_x/f_x`$. If $`T`$ is the variable hitting time, then $`T_v=-a_x/f_x`$. Differentiating the flow at $`T`$ twice gives

```math
 a+fT_v,\qquad b+2Fa\,T_v+Ff\,T_v^2+fT_{vv}.
```

The first component of each vanishes. Eliminating $`T_{vv}`$ projects the remaining second expression. Hence the two returned derivatives are

```math
 \Pi a,\qquad \Pi\{b+T_v F(2a+T_v f)\}.
```

These are precisely `Hit::d` and `Hit::dd`. The terminal $`x`$ **value** is reset to $`-1`$ during projection, with its fixed-time derivative slots retained. The calculation checks $`-9<f_x<-7`$ for these hits.

The approximate durations are scalars when taking the input jets. Their coefficients may depend on a box coordinate. For each fixed coordinate the time is constant in the variational equations, and the derivative correction is applied once at the final hit. Differentiating the time predictor inside the jets and then using this correction would double-count elapsed-time variation. The predictor may improve enclosures without being the correct first derivative. In particular the positive symbol `l.tau` in [phase.hpp](../../phase.hpp) is $`(JE_*)_x/f_x`$ for $`E_*=(0,q,1)`$, so the actual duration predictor $`L-\texttt{l.tau}\,Y`$ uses the minus sign.

## 3. Locating a section crossing

The jets and the fixed-time polynomials enclose complete parameter boxes. The time prediction only locates a short slab. The [projection](../../phase.hpp) encloses the flow on that slab, tests that the crossing speed is strictly negative and brackets $`x=-1`$. Refining the bracket with interval derivatives preserves the actual crossing. A projection to the graph patch must give the same crossing as the local return. At a finite launch it must agree with the crossing used by the signed phase test. The overlapping slabs and the sign of the velocity are what allow the identifications. See [the phase proof](../../PHASE_PROOF.md) for the domain and projection estimates.

## 4. Curvature at the center and over the closed graph patch

Write the physical section map as $`(P,Y)`$ in the coordinates $`(H,y)`$, reserving $`Q`$ of the original ODE for the physical state. At the mark let its Jacobian have rows $`(a,b)`$ and $`(c,d_0)`$. With stable and unstable multipliers $`\mu,\lambda`$ respectively, $`q=h'(y_*)=b/(\mu-a)`$, and $`a-qc=\lambda`$ by the trace identity and $`(q,1)`$ being the stable direction. The normal used in [phase.hpp](../../phase.hpp) annihilates both the flow direction and this tangent. Its components are

```math
 n=\big(-(f_H-q f_y)/f_x,\ 1,\ -q\big).
```

The graph identity is $`P(h(y),y)=h(Y(h(y),y))`$. For fixed input tangent $`v=(h'(y),1)`$, let $`dY=DY\,v`$ and $`ddY=D^2Y[v,v]`$ and likewise for $`P`$. Differentiating twice gives

```math
 h''(y)=\frac{h''(Y)(dY)^2+h'(Y)ddY-ddP}{P_H-h'(Y)Y_H}.
```

At the fixed point $`dY=\mu`$ and the denominator is $`\lambda`$. Consequently

```math
 h''(y_*)=\frac{ddP-q\,ddY}{\mu^2-\lambda},
```

matching [bends.cpp](../../bends.cpp). The reported interval is $`[.41629181114234295,.41629181114234296]`$.

For $`R=10^{-5}`$ the model patch has initial value $`(H_*+qY_0+U,y_*+Y_0)`$ with $`|Y_0|\le R,\ |U|\le R^2/2`$. The two active jet input directions are $`(1,0)`$ and $`(q,1)`$ in these physical section coordinates. Thus the jet vector $`(h'(y)-q,1,0)`$ represents the true section tangent and the first column represents differentiation in $`H`$. The Hessian evaluated in that direction holds the chosen tangent fixed. The missing $`P_Hh''`$ and $`Y_Hh''`$ terms are exactly those moved into the denominator.

Here is the noncircular first step of the curvature bound. Suppose a first radius $`r\le R`$ on either side reaches $`|h''|=1`$, choosing the smaller absolute distance from the center. On the whole closed symmetric radius $`r`$ one then has $`|h'-q|\le r`$ and $`|h-H_*-qY_0|\le r^2/2`$. This graph lies in the checked patch. The derivative bounds give $`|dY|<.060`$ there along the graph. Integrating this bound from the fixed point yields $`|Y-y_*|\le.060r<r`$. In particular the *target* derivative and curvature bounds used in the formula are valid within the same bootstrap interval. The denominator is in $`(1.69,1.72)`$ and the first test gives $`[.41450828075,.41727200405]`$, strictly inside $`(-1,1)`$. This contradicts the first contact even if it were at an endpoint. The separate absolute test $`|Y-y_*|<.000009`$ on the whole patch alone would not prove the necessary radius-$`r`$ implication.

After that first step, each signed curvature interval $`B`$ already bounds the entire graph on radius $`R`$. The drift of $`h'`$ is at most $`R\sup|B|`$. The corresponding target drift is at most $`R\sup|B|\sup|dY|`$. The code evaluates the formula and intersects it with $`B`$. The resulting six passes justify the reported bound on this closed patch,

```math
 .416079139143\le h''(y)\le .416504489058.
```

## 5. Which scalar changes sign

Define $`F(\tau,E)`$ as the signed height $`H_{\rm hit}-h(y_{\rm hit})`$ of the selected hit. Here $`E`$ denotes the offset of launch $`H`$, independent of phase. The unshifted trajectory returns to the fixed mark, so $`F(\tau,0)=0`$. Put

```math
 \alpha(\tau)=F_E(\tau,0),\qquad \beta(\tau)=F_{EE}(\tau,0).
```

The zero-shock gradient with respect to launch state is $`nD\Phi_{L-\tau}(z(\tau))`$. At a perturbed hit write $`q_{\rm launch}=(q_x,q_H,q_y)`$ for the corresponding gradient, with the projection and the graph derivative included. In particular $`q_H=F_E`$. For an $`H`$-launch direction with returned derivatives $`dP,dY,ddP,ddY`$,

```math
 F_E=dP-h'(Y)dY,\qquad
 F_{EE}=ddP-h'(Y)ddY-h''(Y)(dY)^2 .
```

The two patch envelopes $`|Y-y_*|<.00000545`$ and $`<.00000559`$ lie inside the curvature radius, and the code includes the corresponding drift $`|h'(Y)-q|`$. The offset jets in [bends.cpp](../../bends.cpp) implement precisely these formulas. In the second expression $`h''(Y)`$ multiplies the square of the **projected** first derivative.

The scaled phase derivative follows without differentiating the predictor. The nominal remaining horizon $`L-\tau`$ decreases at rate one. The flow carries its starting velocity to the final velocity, and time displacement along the trajectory does not change the projected hit. The difference between the reference and shifted starting vector fields is exactly $`E(-1/D,m,0)`$ because the chart field is affine in $`H`$. Thus

```math
 F_\tau(\tau,E)=E(-q_x/D+m q_H),\qquad
 \alpha'(\tau)=-q_x(\tau,0)/D+m\alpha(\tau).
```

For $`G_s(\tau,d)=F(\tau,sV(\tau)d/128)`$ at fixed $`d`$, the changing launch amplitude contributes

```math
 \frac{\partial_\tau G_s}{E}
 =-q_x/D+(m+\dot V/V)q_H,\qquad
 \dot V=64 f_H-\tfrac12e^x f_x .
```

This is `angular`. The value without the log-derivative of $`V`$ is `angle0`. At $`E=0`$ the latter is exactly $`\alpha'`$. Away from a zero the former at $`E=0`$ is $`\alpha'+(\dot V/V)\alpha`$. Keeping the two distinct avoids an error in the finite derivative or the finite displacement comparison.

## 6. Existence, signs and widths at finite gap

Fix either linear root $`\tau_*`$ and put $`z=sd`$. Define the smooth scalar

```math
 R(\tau,z)=\int_0^1 F_E(\tau,tV(\tau)z/128)\,dt.
```

For $`z\ne0`$ this is $`F/E`$. At zero it is $`\alpha`$. Its phase derivative at $`(\tau_*,0)`$ is $`\alpha'(\tau_*)\ne0`$, so the two signed thresholds continue as one smooth function $`\Theta(z)`$ in **original time**, with $`\Theta(0)=128\tau_*`$. Global sign and monotonicity give uniqueness over the tested finite range.

For the finite displacement use Taylor’s formula at fixed phase,

```math
 F/E=\alpha(\tau)+E\int_0^1(1-t)F_{EE}(\tau,tE)\,dt .
```

Let $`\overline b_0=2\int_0^1(1-t)F_{EE}(\tau,tE)\,dt`$. At a root with $`\theta=128\tau`$ and $`\theta_*=128\tau_*`$ the mean value theorem gives

```math
 \frac{\theta-\theta_*}{s d}=
 -\frac{V(\tau)\overline b_0}{2\alpha'(\xi)}
```

for an intermediate scaled phase $`\xi`$. The interval for `angle0` covers this denominator, since its patch includes zero launch offset at every intermediate phase. The natural interval product in the code permits $`V`$, the mean curvature and this derivative at different arguments. At zero gap the limiting signed coefficient is $`k=-V(\tau_*)\beta(\tau_*)/(2\alpha'(\tau_*))`$. The derivative with respect to $`d`$ for launch $`s`$ is $`s k`$ there.

This displacement estimate also proves **existence inside each patch**, without presuming that a finite root already lies there. On the two phase faces the expression $`F/E`$ is $`\alpha'(\xi)`$ times the sum of $`(\theta-\theta_*)/128`$ and the correction $`s d V(\tau)\overline b_0/(256\alpha'(\xi))`$. The correction has absolute size strictly smaller than the phase radius divided by 128 by the same interval ratio bound times $`10^{-6}`$. The face signs are therefore opposite. Equivalently a continuously followed root cannot leave the patch. The margins in original units are at least $`.0009855122824124`$ for radius $`.004`$ and $`.0000723883701906`$ for radius $`.00025`$. The maximum allowed $`d`$ is included. Uniqueness agrees with the full-cycle monotonicity result.

For the derivative at a nonzero root one needs a different Taylor average. There $`F(\tau,0)=F(\tau,E)=0`$, so

```math
 F_E(\tau,E)=E\int_0^1 tF_{EE}(\tau,tE)\,dt .
```

Set $`\overline b_1=2\int_0^1tF_{EE}(\tau,tE)\,dt`$. Implicit differentiation of $`G_s=0`$ gives

```math
 \frac{1}{s}\frac{d\theta}{dd}
 =-\frac{V(\tau)\overline b_1}{2\,\texttt{angular}}.
```

Both weighted averages lie inside the same interval for `b2`. The weights generally give different numbers. The factor 128 cancels the change from scaled time to original time against that in $`E`$. The finite derivative bounds also apply one-sided at the upper endpoint by smoothness and the strict margins.

The following enclosures use the outward displays in [bends.out](../../results/bends.out). Each derivative is in original model time per unit of full relative gap.

| Quantity | Earlier phase | Later phase |
|---|---:|---:|
| $`\theta_*`$ to 14 places, approximate | $`652.44388246050176`$ | $`1488.19972579810685`$ |
| $`k`$ | $`[-3007.792065934107,-3007.792065934106]`$ | $`[177.605559981881,177.605559981882]`$ |
| $`(\theta_s-\theta_*)/(sd)`$ | $`[-3014.4877175876,-3001.0969595532]`$ | $`[177.5994904648,177.6116298094]`$ |
| $`\theta_s'(d)/s`$ | $`[-3014.4957345403,-3001.0889786796]`$ | $`[177.5993500180,177.6117702674]`$ |
| Width divided by $`d`$ | $`[6002.1939191064,6028.9754351752]`$ | $`[355.1989809296,355.2232596188]`$ |
| Width derivative | $`[6002.1779573592,6028.9914690806]`$ | $`[355.1987000360,355.2235405348]`$ |

The positive shock crosses first in the earlier strip, and the negative shock crosses first in the later strip. Both second derivatives with respect to offset are strictly negative throughout the corresponding small patches. At the central linear phase, each nonzero launch therefore has negative signed height. Between the two thresholds in either strip both launches reach $`A`$. At a threshold itself one reaches $`S`$ and the other $`A`$. Outside the two closed windows the two destinations differ. The two windows are disjoint, straddle their corresponding limiting phase and expand strictly. More precisely $`\theta_s(d)=\Theta(sd)`$. The smoothness and symmetry imply each width is $`2|k|d+O(d^3)`$ and its midpoint is $`\theta_*+O(d^2)`$ as $`d\downarrow0`$. This does not certify a numerical quadratic midpoint coefficient.

## 7. Finite edge checks

The four gaps use [proposed locations](../../inputs/edges.csv) only to choose rational test inputs. [The endpoint calculation](../../edges.cpp) verifies the signs on both sides of all 16 proposed edges. Uniqueness is supplied by the [global sign and monotonicity calculation](../../results/phase.out). The first pair of patches ending at `PASS both finite tangencies` in [bends.out](../../results/bends.out) is the pair used here. The additional wide patches serve other calculations.

See the [exact arithmetic](bend_constants.py) and [results](bend_constants.out) for the derivative ratios, the shift room, the widths and the comparison with the finite brackets. These checks take the interval flow enclosures as inputs.
