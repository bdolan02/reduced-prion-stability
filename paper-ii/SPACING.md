# Separation of the limiting records

[Paper II](../Paper-II.pdf) · [Supplement](README.md) · [Proof map](GUIDE.md) · [Verification](VERIFICATION.md)

This is the limiting-profile calculation used by [the fixed-error bound](INVERSE.md) and [the uniform estimate](PRECISION.md). The part number follows the reference in §16.1 of Paper II.

## 6. Margins at other thresholds and regular grids

Let $`Y_S,Y_A`$ be the marked periodic profiles of $`y=\log(2Q)`$ for the saddle and attracting cycles. Both stay below $`-8`$, whereas the equilibrium gives $`-\log257`$. We need a time interval of length $`P`$ on which distinct limiting labels give a strict difference greater than $`\log 2`$. The equilibrium comparison is immediate. The main point is to allow **arbitrary translates of both cycles**.

1. The row `complete turn w 252` of [the spacing transcript](results/spacing.out) covers a full saddle period by 397 closed four-unit panels. On $`0\le t\le P`$ it gives $`Y_S(t)-Y_A(t+252)>.8195`$. The [attracting chart](results/charts.out) gives the speed bound $`3.18/128<.025`$ in original time.
2. At consecutive saddle marks the offset advances by $`P`$ modulo $`P_A`$. The period enclosures for [the saddle](results/seed.out) and [the attracting cycle](results/aseed.out) give $`|386P-333P_A|<.714`$ and $`P_A/772<2.384`$.
3. Since $`333`$ and $`386`$ are coprime, the points $`333kP_A/386`$ for $`0\le k<386`$ give an evenly spaced mesh modulo $`P_A`$. Every $`kP`$ is less than $`.714`$ from its corresponding mesh point. Every translated block of 386 consecutive actual offsets therefore comes within $`2.384+.714<3.1`$ of 252.
4. Throughout the corresponding saddle turn the difference exceeds $`.8195-3.1(.025)=.742>\log 2`$. This works for every translated block, without assuming an irrational period ratio.

There are arbitrarily late such intervals. The errors in the return times of an orbit converging to a hyperbolic cycle are summable, so its signal approaches a time translate on the original clock. The strict margin persists for sufficiently late intervals. Every schedule in the fixed-error argument meets them. The separate fine-scale sampling restrictions are explained in [the mode calculation](PRECISION.md).

The [rational verification](review/analysis/rotation_audit.py) checks the 386-point calculation and an alternative with 1,024 offsets. See its [stored output](review/analysis/rotation_audit.out) and the flow inputs [returns.cpp](returns.cpp) and [spacing.cpp](spacing.cpp).
