# How Lean checks the polynomial signs

The [fourth-root proof](QUARTER.md) needs strict positivity of a quadratic in
a signed coordinate. Its two tests are the discriminant and the value at
an upper endpoint where the slope is negative. The [polynomial guide](CHARTS.md)
derives the conditions. The Lean proof calculates the signs inside the kernel.
It takes no polynomial tables or Python output as hypotheses.

## Encoding two variables

For an unsigned polynomial $F$ with natural coefficients, put

$$
 b=2^{256},\quad c=b^{22},\qquad
 M=F(1,1),\quad R=F(b,1),\quad N=F(b,c).
$$

The bases in this section are local integers. For example, the coefficient
of $X^iY^j$ contributes to $N$ in position $i+22j$ in base $b$.
If $M<b$, every individual coefficient is smaller than $b$.
If also $R<c$, each row in powers of $X$ fits in one base-$c$ digit.
These bounds prevent overlap. The test also checks that after 14 rows
nothing remains. A failed bound would reject the proposed certificate.

The construction uses two inductive relations.

- [Row](PackRow.lean) relates the mass, integer encoding and real value of
  a single row. A constant coefficient $a$ changes $(m,n,v)$ to
  $(a+m,a+bn,a+xv)$.
- [Grid](PackGrid.lean) does the same with whole rows. Placing the row
  $(m,n,v)$ in front of $(M,R,N,V)$ produces
  $(m+M,n+R,n+cN,v+yV)$.

Both relations are closed under addition and multiplication. The comparison
proof divides by the appropriate base to split off the first coefficient
or row. Induction on the number of digits proves the real inequality at
$x,y\ge0$. Equality implies that the constant coefficients coincide. If
$x>0$, equality also forces the entire first rows to coincide.

[Signed expressions](PackExpr.lean) are represented as the difference
of two unsigned expressions. Subtraction exchanges signs before adding.
No negative value is truncated to a natural number. For strict positivity
the checker requires a coefficientwise comparison and either a different
constant coefficient or, when $x>0$, a different first row. This covers
$y=0$ and, in the first case, $x=0$.

## How the signs apply

[QuarterForms.lean](QuarterForms.lean) relates the encoded expressions to
$P,R_4,L_4$ and the negative slope at $t/d,v/e$ with $d,e>0$. The positive
denominator factors are $d^8e^9,d^8e^{12},d^8e^8,d^4e^4$, respectively.
The Lean definitions of $P$ and the slope include a positive factor of 27
relative to the guide. The forms can use a higher degree than the guide when
different substitutions introduce a common denominator.

[QuarterCheck.lean](QuarterCheck.lean) contains the 16 closed Boolean tests.
Each proof uses `decide +kernel`. The first chart has an extra factor
$(1+Y)^3$ so its second denominator has degree twelve. This is the same
degree as in the [independent integer calculation](quarter.py).

[QuarterCharts.lean](QuarterCharts.lean) maps a bounded half-open interval
$[l,h)$ to a nonnegative coordinate $X$ via
$u=(l+hX)/(1+X)$. Unbounded intervals use translation.
[QuarterSectors.lean](QuarterSectors.lean) assigns every seam to an adjacent
chart and treats the diagonal separately. When the stronger comparison would
give $t=v\ge1$, the delayed drift is zero, so the ordinary high-sector proof
in [QuarterAlgebra.lean](QuarterAlgebra.lean) applies. At $t=v=1$ only the
positive square remains, unless the signed coordinate also vanishes.
The resulting theorem is `ReducedModel.Quarter.ref_pos`.

The certificate concerns exactly the [fourth-root comparison](QUARTER.md).
The separate [all-exponent argument](REGION.md) uses additional scalar tests
and bounds on complete trajectories that are outside this certificate.
