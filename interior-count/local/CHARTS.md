# Local returns on the two interior branches

[bdolan02](https://github.com/bdolan02) · Computer-assisted mathematics with OpenAI Codex (GPT-6)

## 1. Parameters and conclusion

We use [Gabriel's autonomous system](https://doi.org/10.3934/mbe.2015.12.789), the example and coordinates of [Taprooted](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453), and the earlier [shooting proof](../../periodic-fold/PROOF.md) and [interval return checks](../../first-loss/passage/CHECKS.md). [147as001](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453#issuecomment-7670454282) reported earlier numerical estimates for the attracting cycle. The two-branch calculation below is local. Excluding other cycles or other invariant sets requires the global part of [the main guide](../README.md).

Take $\lambda=\mu=M_p=1,\ \delta=1/16384,\ \tau=1/8192,\ \omega=512$, incidence exponent $p=0$, and
$$
 q=40000\gamma \in [133/4,2717/32] .
$$
Write $m=1/128$. In forward time equal to original time divided by 128 the chart is
$$
 x=\log(2W^{1/\gamma}Q),\qquad H=128(\tau V-1)+me^x,\qquad y=\log(2Q).
$$
With $E=e^x,\ K=32768e^y$ its vector field $F$ is
$$
 x'=\frac{H-mE-K}{1+mK},\qquad H'=1-mH-(1-m^2)E,\qquad
 y'=128\left(e^{(q/40000)(x-y)}-1\right).
$$
A mark means $x=-1,\ H<0$. Every mark is transverse since $x'<0$ there.

Use any closed parameter slab of [rows.txt](../rows.txt) containing $q$. The 24 integers in its row are in units of $10^{-9}$. The first two give the endpoints $a<b$. Put
$$
                        t=(2q-a-b)/(b-a).
$$
The next ten numbers define the attracting chart A. The following ten define the saddle chart S. In either group write the entries as $H_0,H_1,H_2,y_0,y_1,y_2,k_0,k_1,h,v_0$. At $x=-1$ set
$$
 H_c=H_0+H_1t+H_2t^2,\quad y_c=y_0+y_1t+y_2t^2,\quad k=k_0+k_1t,
$$
$$
 u=H-H_c,\qquad v=y-y_c-ku,\qquad
 R=\{|u|\le h,\ |v|\le v_0\}.
$$
The last two numbers of a row are $h_{\rm exit},v_{\rm exit}$ for S. Every bound refers to the particular row in use, including at a shared endpoint. There are 245 closed slabs.

**Local result.** The two rectangles in each row are disjoint. Every point of either rectangle has a first positive return to the mark in scaled time $12.17<T<15.21$ on A and $11.55<T<14.65$ on S. Use the original chart for its output $(P,V_1)$, even when the output leaves the rectangle.

* In A the image is strictly interior. The return contracts by a factor below $.995$ in a weighted maximum norm. There is one fixed point, and every point in the rectangle approaches its attracting cycle.
* In S there is one fixed point representing a hyperbolic saddle cycle with positive multipliers. Two orbits remaining at every forward return in S approach one another at rate at most $.8^n$ relative to their initial distance in the weighted norm. The only bi-infinite sequence of returns wholly in S is the fixed point. A first exit at a return satisfies
$$
           h<|P|<h_{\rm exit},\qquad |V_1|<v_{\rm exit}<v_0 .
$$

The fixed points agree with their respective continuations across the slab boundaries. There is one mark per least period on each cycle. For the same parameter the attracting period exceeds the saddle period by more than $.14$ in scaled time. The original periods are 128 times the fixed-point return times.

## 2. From derivative bounds to the local result

The [checker](charts.cpp) produces [intervals](charts.txt) for the return and its first derivatives in the unscaled local coordinates, for every parameter in a row. Write $B,C,D$ for the upper bounds on $|P_v|,|(V_1)_u|,|(V_1)_v|$. Use $A$ for the upper bound on $|P_u|$ in the attracting chart and the lower bound on $P_u$ in the saddle chart. The table label V denotes $V_1$ and Pu, Pv, Vu, Vv give the four derivatives. The spatial rectangles are closed and convex. For a fixed parameter the line segment between inputs lies in the same rectangle, including when it crosses a tile boundary. Thus the derivative bounds apply to differences by integration on this segment.

The norm is $\|(d,e)\|_z=\max(|d|,|e|/z)$ with a positive weight $.01<z<.3$ for each row and chart. For A put $g=.997-A,\ s=.997$. For S put $g=A-1.001,\ s=.9$. In both cases the program checks
$$
 g>0,\quad B>0,\quad D<s,\qquad
 z=\frac12\left(\frac{g}{B}+\frac{C}{s-D}\right),\qquad
 Bz<g,\quad C+Dz<sz .
$$
It also checks the stronger bounds
$$
 A+Bz<.995,\quad C/z+D<.995 \qquad\text{on the attracting chart},
$$
$$
 A-Bz>1.005,\quad C/z+D<.8 \qquad\text{on the saddle chart}.
$$
The norms are uniformly equivalent to the ordinary maximum norm with factor at most 100.

In A the image bounds are $|P|<h$ and $|V_1|<v_0$. The Lipschitz constant is bounded by $\max(A+Bz,C/z+D)<.995$. The contraction principle gives the unique fixed point and convergence of all marked orbits starting here. The same estimate on the derivative gives transverse attraction.

In S the program checks $|P|<h_{\rm exit}$ and $|V_1|<v_{\rm exit}<v_0$ and the two strict face inequalities
$$
        P(-h,v)<-h,\qquad P(h,v)>h .
$$
These prove the exit bounds. For fixed $v$, $P(u,v)-u$ is strictly increasing and takes both signs. Its unique zero $u(v)$ varies continuously. The scalar function $V_1(u(v),v)-v$ takes opposite signs at $\pm v_0$, so a fixed point exists in the interior.

For a nonzero displacement $(d,e)$ in the horizontal cone $|e|\le z|d|$ the returned displacement $(d_1,e_1)$ satisfies
$$
 |d_1|\ge (A-Bz)|d|>1.005|d|,\qquad
             \operatorname{sign}d_1=\operatorname{sign}d.
$$
For every displacement, $|e_1|/z\le(C/z+D)\|(d,e)\|_z$. The cone is strictly preserved and the first coordinate expands there. An orbit of differences between two forward-confined sequences cannot enter the cone with a nonzero difference, since expansion would violate boundedness. At each step its norm is therefore the scaled magnitude of its second coordinate or zero. This proves the $.8^n$ comparison, uniqueness of the fixed point and convergence to it. For a sequence confined in both time directions compare it with the fixed point starting $n$ returns in the past. Its distance at any given index is at most $.8^n$ times the diameter of the box, which forces equality with the fixed point.

At the saddle fixed point $(A-1)(1-D)>BC$. The characteristic polynomial of the return derivative is negative at $1$ and positive at $-1$. One eigenvalue lies in $(-1,1)$ and the other exceeds $1$. Their product is positive. Indeed the flow derivative is orientation preserving and maps the velocity to itself after one period. In a basis consisting of the velocity and two section vectors its transverse block is the first-return derivative by projection along the velocity. Thus both multipliers are positive. The unstable direction lies strictly in the horizontal cone, by $|e/d|\le C/(\lambda_u-D)<z$ for the eigenvalue $\lambda_u>1$.

The uniform time bounds and continuous dependence on the bounded return segments extend convergence of the marks to convergence in distance to the corresponding cycle. A shorter period through a fixed mark would give an earlier marked return. As the two marks lie in disjoint rectangles, these cycles are distinct.

## 3. Agreement of adjacent rows

We also bound the location of either fixed point in its rectangle. Let $P_0$ bound $|P(0,0)|$, and let $V_{\max}$ bound $|V_1|$ over the whole rectangle. Write $\kappa=1-A$ in A and $\kappa=A-1$ in S. Comparing $P(u,v)-u$ to $P(0,v)$ at a fixed point and using the lower bound on the magnitude of its horizontal derivative gives
$$
   |u|\le (P_0+B V_{\max})/\kappa<.93h,\qquad |v|\le V_{\max}<.93v_0 .
$$
The transcript field fixedU encloses the computed **upper bound** for $|u|$.

At a common endpoint write $\Delta H,\Delta y$ for the old center minus the new center, and $k,\tilde k$ for the old and new slopes. The coordinates become
$$
              \tilde u=u+\Delta H,\qquad
              \tilde v=v+\Delta y-\tilde k\Delta H+(k-\tilde k)u .
$$
For every neighboring pair in each chart [the driver](charts.py) checks by exact rationals that the $.93$ rectangle of one row lies inside the full rectangle of the other, choosing either order. Hence one fixed mark belongs to both rectangles and they agree by uniqueness. Transversality and the absence of another earlier mark give the same return on overlaps. Hyperbolicity gives smooth local continuation of the fixed points, so these agreements link the rows across the interval.

## 4. Enclosures of the first returns

The arithmetic uses [the fixed-time jet recurrence](../../periodic-fold/flow.hpp), [integer-endpoint intervals](../../periodic-fold/interval.hpp), [the tube test](../../periodic-fold/validate.hpp), [the fixed grid](../../periodic-fold/models.hpp), [the three-variable models](../../first-loss/passage/model3.hpp), and [the section helpers](../../right-recovery/section.hpp). See [the arithmetic justification](../../first-loss/passage/CHECKS.md#three-variable-bounds). No interval-specific conclusion from the upper fold is invoked here. The computation uses the exact $2^{-224}$ interval grid and $2^{-80}$ model grid with the inherited guards.

The independent unit variables are a normalized horizontal variable $\xi$, a vertical variable $\eta$, and $t$ from §1. Write $v=v_0\eta$. For $0\le j<n$ set $u=h(2j+1-n+\xi)/n$. In A take $n=2$, except on $36\le q\le36.25$ in the row beginning at $36$, where $n=4$. In S take $n=1$. This covers every point including all faces. Each model has degree at most four with an absolute uniform remainder. The face bounds substitute $\xi=\pm1$ on the outer sides. For the origin set $\eta=0$ and use $\xi=-1$ in tile $j=n/2$ of A or $\xi=0$ in S. This is exact substitution in the polynomial part, retaining the entire error. Grouping like monomials on a face cannot increase the sum of absolute coefficient bounds, so the earlier integer size guards still apply. The program checks $H_{c,S}-H_{c,A}>h_A+h_S$ throughout each row.

The [predictors](times.txt) contain ten numbers per chart in each row, A followed by S, again in units of $10^{-9}$. Their monomials in order are
$$
                 1,t,t^2,u,tu,v,tv,u^2,uv,v^2 .
$$
They propose a time $L$. The centers and time guesses were obtained from the [earlier surface predictors](../../fold-connection/surface/README.md) and numerical shooting. No accuracy assumption on the guesses is needed.

The calculation integrates the state and its two fixed-time derivative columns, initially $(0,1,k)$ and $(0,0,1)$ for changes in $u,v$. The parameter $q$ is held fixed in these columns. Its entire range is represented using $q=(a+b+(b-a)t)/2$. The integration time $L$ is divided into 212 equal positive panels. For each input, the step length in the differential equations is a scalar. The derivative columns do not differentiate the predicted length.

For every panel the actual field on the state and the two columns is denoted by $\mathcal F$. The interval Picard test requires the initial enclosure plus $[0,\sup L/212]\mathcal F(B)$ to lie strictly inside the candidate box $B$. This gives a tube by first exit. The model recurrence sums through time degree 20, adding the order-21 Taylor coefficient evaluated over this tube, including its step-length factor. The checker verifies $-32<x<4,\ |H|<12,\ -30<y<0$. In particular $1+mH-m^2e^x>0$ and all three original variables are positive.

The first panel has $H<0$ throughout. During the initial run with $H<0$, $x$ decreases strictly. This run must end. After it ends, any panel that could meet $x=-1,\ H\le0$ starts a final run throughout which $H<0$ is required. Intermediate panels exclude every mark. Around the nominal endpoint $L$ the code chooses a trial $\epsilon>0$ smaller than one panel and checks the symmetric inclusion
$$
           U+[-\epsilon,\epsilon]\mathcal F(B)
                    \subset\operatorname{int}B ,
$$
where $U$ is the enclosure at $L$. On this slab the same physical bounds hold and $H<0,\ F_x<0$, with $F_x$ denoting the velocity component. The test
$$
                \epsilon \inf_B(-F_x)>\sup_U |x+1|
$$
brackets a unique crossing in $(L-\epsilon,L+\epsilon)$. It belongs to the same downward passage if the final run has already begun. The exclusion on all earlier panels proves that this is the first marked return, and the code checks $11<L-\epsilon\le L+\epsilon<16$ throughout.

For the crossing time $T$, the mean value theorem gives
$$
       T-L\in -(x(L)+1)/F_x(B).
$$
The model for $x(L)+1$ is kept in this displacement calculation. Multiplying the displacement enclosure by the full interval $\mathcal F(B)$ bounds the change of each entry up to $T$. The mean value points for different entries may differ. Only the state value of $x$ is then set to $-1$, with both derivative entries retained. For each fixed-time derivative column $b$ at the crossing the derivative of the marked point is
$$
                            b-F\,b_x/F_x
$$
by implicit differentiation. The $H$ component gives the derivative of $P$. Subtracting $k$ times this component from the $y$ component gives the derivative of $V_1$. All rate and image comparisons use outward enclosures before formatting. The hull over all A tiles supplies the bounds over the whole attracting rectangle. On each row the lower time bound in A exceeds the upper time bound in S by more than $.14$, which gives the period comparison.

## 5. Reproduction and scope

Use Python 3.9 or newer, GMP and GMPXX, and C++20 with 64-bit long and signed 128-bit integers. In this directory run

~~~sh
python3 -I -B charts.py --progress
~~~

Set CXX and GMP_PREFIX if needed. The program verifies the [six pinned inputs](inputs.sha256), the shared parameter partition and the chart overlaps, compiles in a temporary directory and checks every local calculation against [the transcript](charts.txt). The 737 tile checks cover all 245 parameter slabs. No floating-point computation enters this verification. The result is a computer-assisted mathematical proof, without a Lean certificate or a claim of human peer review.
