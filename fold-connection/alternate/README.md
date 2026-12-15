# Ten independent point checks along the fold curve

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

This optional calculation uses a different clock, a separate dyadic interval implementation and a second formula for the curvature of the fold curve. It checks ten distinct points, including both intersections with $p=0$. A second mesh repeats the check at the maximum. The point proofs require no numerical integration from the main continuation. Identifying them with points on a single connected curve uses the main proof of existence and uniqueness in each segment.

The equations are [Pierre Gabriel's autonomous limiting system](https://doi.org/10.3934/mbe.2015.12.789). We use [Taprooted's parameter example and scaled coordinates](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). [147as001](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453#issuecomment-7670454282) reported earlier numerical section, return-time and stability estimates. Two reference points come from the previously verified [zero-incidence-exponent fold](../../periodic-fold/PROOF.md) and [positive-incidence-exponent fold](../../fold-threshold/incidence/README.md).

## What the point calculations establish

Fix $\lambda=\mu=M_p=1$, $\delta=1/16384$, $\tau=1/8192$, $\omega=512$, and write $r=6400\gamma$, $s=640p$. The table gives outward bounds from the [transcript](result.txt). Each point is a simple fold of positive one-circuit periodic solutions. The last column is the slope of the local fold curve in these scaled parameters.

| $r$ | $s$ | $ds/dr$ |
|---|---|---|
| $(5.30410170520,5.30410170521)$ | $0$ | $(1.26649,1.26650)$ |
| $6$ | $(.93234763,.93234764)$ | $(1.38845,1.38846)$ |
| $7$ | $(2.30865984,2.30865985)$ | $(1.31919,1.31920)$ |
| $8$ | $(3.49124318,3.49124319)$ | $(1.01182,1.01183)$ |
| $9$ | $(4.27532435,4.27532436)$ | $(.53326,.53327)$ |
| $(9.82396419807,9.82396419808)$ | $s_c$ | $(.05436,.05437)$ |
| $(9.91211128141,9.91211128142)$ | $(4.52384407263,4.52384407264)$ | $0$ exactly |
| $10$ | $s_c\in(4.52144422930,4.52144422931)$ | $(-.05469,-.05468)$ |
| $12$ | $(3.11168069,3.11168070)$ | $(-1.36837,-1.36836)$ |
| $(13.63485184825,13.63485184826)$ | $0$ | $(-2.42484,-2.42483)$ |

The increasing branch contains a point with the **same exact** incidence parameter $s_c$ as the point at $r=10$. The first calculation at that level covers every $s$ in an interval containing the complete independent enclosure at $r=10$. The stationary point is a strict local maximum with $-.619579<s''<-.619577$. The two $p=0$ points have opposite slopes. These local results do not exclude further orbits or invariant sets elsewhere.

## Offline reproduction

From the repository root run

~~~sh
python3 -I -B fold-connection/alternate/verify.py
~~~

Use Python 3.9 or newer and a C++20 compiler supporting signed and unsigned 128-bit integers. The driver invokes the compiler named by the environment variable CXX, defaulting to c++. No third-party libraries are required. The [driver](verify.py) verifies SHA-256 hashes of the source inputs, centers, both segment files, five reference boxes and expected transcript. It compiles the checked source bytes in a temporary directory, runs the point checks serially and compares every output byte. It rejects disabled Python assertions. The [centers](centers.txt) contain five integers per label in the order $H_0,y_0,U,s,r$, all divided by $2^{96}$. The centers are guesses. Their precision is not assumed.

## 1. A different time parameter

Use $m=1/128$, $\sigma=mt$, $x=\log(2W^{1/\gamma}Q)$, $y=\log(2Q)$ and $H=(\tau V-1)/m+me^x$. Thus
$$
 E=e^x,\qquad W=e^{r(x-y)/6400},\qquad
 K=32768e^{y+s(x-y)/640},\qquad A=1+mK .
$$
Introduce $u$ by $d\sigma/du=A$. Multiplying Gabriel's scaled field by this positive factor eliminates its denominator. With $X=x_u$ and $Y=y_u$ the equations are
$$
 X=H-mE-K,\qquad H_u=(1-mH-(1-m^2)E)A,\qquad Y=(128+K)(W-1).
$$
The integration ends at $u=U$. The scaled duration in the original chart is $L=\int_0^U A\,du$, and the original period is $128L$. Since $L_U=A>1$, the two durations are locally smooth coordinates for each other.

Start $z=(x,H,y)$ at $(-1,H_0,y_0)$ and define $G=z(U)-z(0)$. Write $a,b,c,d,e$ for its columns of derivatives in the order $H_0,y_0,U,s,r$, and set
$$
 D=\det[a,b,c],\quad B_s=\det[b,c,d],\quad B_r=\det[b,c,e],\quad
 J_s=\det\frac{\partial(G,D)}{\partial(H_0,y_0,U,s)} .
$$
The duration substitution adds a multiple of the old duration column to each other column and multiplies the duration column by $A$. Thus $D,B_s,B_r$ each gain one positive factor $A$ compared with the original fixed-time equations. At $D=0$, $J_s$ gains $A^2$ by the chain rule. In particular the two shooting descriptions pick out the same folds.

## 2. Rigorous integration

[binary.hpp](binary.hpp) bounds real numbers by signed integer endpoints divided by $2^{96}$. Each stored integer has absolute value below $2^{118}$. Addition and subtraction fit below $2^{119}$. For multiplication split both magnitudes into low and high 64-bit limbs. Write $v$ for the low product, $w$ for the mixed products summed with $\lfloor v/2^{64}\rfloor$ and $h$ for the high product. The truncated scaled magnitude is
$$
 2^{32}h+\lfloor w/2^{32}\rfloor .
$$
The low product fits unsigned 128 bits and the mixed sum is below $2^{120}$. The guard $h<2^{86}$ precedes the shift. The resulting sum fits signed 128 bits. Restoring the sign and expanding both bounds by one unit covers truncation. Division by a positive integer uses the same padding. For $|v|\le64$ compute the exponential of $v/64$ by its polynomial through degree 30, expand by one unit since $3/31!<2^{-96}$, then square six times. Monotonicity allows separate evaluation at the endpoints.

[clock.cpp](clock.cpp) carries the value, four first derivatives in $H_0,y_0,s,r$ and ten symmetric second derivatives at fixed $u$ for each state coordinate. These are ordinary derivatives. For panel width $h=U/N$, each incoming box $Z$ must satisfy
$$
 Z+[0,\sup h]\mathcal F(B)\subset\operatorname{int}B
$$
for the computed box $B$ and the full field $\mathcal F$ on these 45 entries. First exit and smooth continuation justify this enclosure. The code uses Taylor series in panel time from 0 to 1. The displayed field is multiplied by $h$, with the auxiliary series generated from
$$
 E_u=EX,\qquad K_u=K(Y+p(X-Y)),\qquad W_u=W\gamma(X-Y).
$$
Exponentials are enclosed anew at each panel start. The sum through degree $n-1$ at the incoming box plus the degree-$n$ coefficient evaluated over $B$ encloses each component by Taylor's theorem. The clock integral uses the same remainder bound applied to $d\sigma/du=A$ and has no feedback on the state. The endpoint field supplies the duration column. Its first derivatives give the mixed entries and differentiation along the field gives the duration-duration entry.

Each panel satisfies $-32<x<4$, $|H|<12$ and $-30<y<0$, so $V=(1+mH-m^2 E)/\tau>0$, $W>0$ and $Q=e^y/2>0$. The initial and final runs of panels have $H<0$ and hence $X<0$. All intermediate panels exclude $x=-1$ or have $H>0$. A closing solution has only one marked crossing per circuit, counting the identified endpoints once, so the reported period is least.

## 3. Existence, uniqueness and the common incidence level

At a fixed $r$ solve $(G,D)=0$ for $H_0,y_0,U,s$. At fixed $s$ replace the fourth unknown with $r$. At the maximum solve $(G,D,B_r)=0$ in all five coordinates. The labels tight, r12 and right use 384 panels of order 28. Other labels use 320 panels of order 24. Free cubes have radius $\rho=2^{-44}$ except tight with $2^{-50}$ and upper with $2^{-52}$. The tight maximum cube lies strictly in the larger maximum cube.

For residual $R$, free coordinates $v$, center $v_0$ and preconditioner $C$ given by exact rational inversion of the midpoint free derivative at the center, check each row of
$$
 \frac{|(CR(v_0,s_0))_i|}{\rho}
 + \sum_j\sup|(I-CR_v)_{ij}|
 + \frac{\eta}{\rho}\sup|(CR_s)_i| <1 .
$$
The last term applies only to the label level. There the external coordinate $s$ ranges over $s_0\pm\eta$ with $\eta=2^{-50}$. Take both derivative bounds on the full product box. The mean value theorem in $s$ gives the last term for the change at the free center. All other labels have zero external variation. This proves that for each fixed external value the map $v\mapsto v-CR(v,s)$ is a contraction into the interior. Every row bound is below .288. The label upper encloses the incidence parameter at $r=10$ inside the interval of level, proving the common-level assertion.

## 4. Nondegeneracy and curvature

The transverse return derivative $P$ is obtained by projecting the two initial-state columns along $c$ to $x=-1$. For a residual column $w$, take the last two entries of $w-cw_x/c_x$ and restore the corresponding identity column. Then $D=c_x\det(P-I)$. Each cube gives $c_x<0$ and $0<\det P<1$, so $D=0$ gives a simple $+1$ multiplier.

Since $B_s>0$, the equation $G=0$ solves locally for $y_0,U,s$ with $s=\phi(H_0,r)$. Cramer's rule gives $\phi_H=-D/B_s$ and $\phi_r=-B_r/B_s$. At fixed $r$ replace the first column of the augmented derivative defining $J_s$ by differentiation along this graph. Expansion gives $J_s=-B_s\,dD/dH_0$. At a fold $\phi_{HH}=J_s/B_s^2<0$, excluding higher contact. Since $J_s<0$, the fold coordinates vary smoothly with $r$.

For $w=s,r$ define $J_{5w}=\det(G,D,B_w)'$ in all five coordinates. Replacing the last column by the derivative along the fold graph gives $dB_w/dr=J_{5w}/J_s$. Thus
$$
 s'=-B_r/B_s,\qquad
 s''=\frac{B_r J_{5s}-B_s J_{5r}}{J_s B_s^2}.
$$
All entries use at most second derivatives of $G$. At the maximum the fifth equation gives $B_r=0$ exactly. The negative curvature certified on the tight box is between $-.619579$ and $-.619577$.

## 5. Identifying the points on the graph

For each reference box the driver encloses its non-duration coordinates inside the independent box. Holding the new duration at the independent center, it bounds the difference between the integrated $L$ and every original duration in that reference box. The difference is smaller than the available radius in $U$. Since $L_U>1$ on the full independent box, the intermediate value theorem places the matching duration inside that box. This identifies each previously proved reference zero by uniqueness, with its exact fixed coordinate imposed.

The driver checks the complete mesh and all 84 polynomial face identities in [curve.txt](../curve.txt) and [descending.txt](../descending.txt). For each independent point it substitutes the original duration enclosure $L$ in place of $U$ and uses interval Horner evaluation over the entire $r$ enclosure. Each free coordinate is within 1% of the available radius about its prediction, using $8\cdot10^{-11}$ through the first 48 rows and $4\cdot10^{-10}$ on the remaining 37. At shared faces both rows are checked. Given existence and uniqueness throughout each row from the main continuation proof, these inclusions identify the independently computed points on that graph. The spot checks alone provide no coverage between them or global classification of the dynamics.
