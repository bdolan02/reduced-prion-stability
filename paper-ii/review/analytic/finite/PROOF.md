# A state bound from twelve samples on the low part of the cycle

[Paper II](../../../../Paper-II.pdf) · [Supplement](../../../README.md) · [Proof map](../../../GUIDE.md) · [Verification](../../../VERIFICATION.md)

Use the 12 reference readings with sign 0 at $`t_i=512+64i`$, $`0\le i\le11`$, in [the stored transcript](../../../decision/record.out). These are enclosures of the exact marked $`S`$ profile. All times below use the original clock. The competing state is an arbitrary positive state. The derivation uses no numerical integration of its equations.

## Result

Suppose a positive solution satisfies $`|y(t_i)-y_S(t_i)|\le .0105`$ at each of these times. Then

```math
 \boxed{
 |x(896)-x_S(896)|< .027,\qquad
 |H(896)-H_S(896)|< .032,\qquad
 |y(896)-y_S(896)|\le .0105 .}
```

The sharper certified upper bounds on the first two absolute differences are $`.026936986464`$ and $`.031876099456`$. On all of $`[512,1216]`$ the absolute differences are bounded by $`.131291688750`$, $`.033048875000`$ and $`.010930389088`$ respectively.

There is a useful stronger form. For **any two** positive solutions each satisfying the reference constraints, put $`\epsilon=\max_i|\Delta y(t_i)|`$ for their mutual discrepancy. At time 896 the coordinate differences are at most

```math
                   (2.566\,\epsilon,\ 3.036\,\epsilon,\ \epsilon).
```

In particular exact agreement of the 12 readings determines the state among all candidates in this band. Each candidate has to lie in the band, and the mutual sample discrepancy can be as large as $`.021`$. No global uniqueness claim is made for a different set of reference readings.

## 1. Bounds on one candidate without any prior state box

Write $`v=V/8192`$, $`D=1+256e^y`$, $`E=e^x`$, $`P_v=v/D`$, and $`W=e^{(x-y)/640}`$. The [equations and coordinates](../../../HYPOTHESES.md) give

```math
 \dot x=P_v-1,\quad \dot y=W-1,\quad
 \dot v=(2-v-E P_v)/16384,\quad
 H=128(v-1)+E/128,\quad
 128\dot H=1-H/128-(1-1/16384)E .
```

In particular $`640\dot W=W(P_v-W)`$ and $`\dot v\le(2-v)/16384`$. Use $`N=16384`$, $`h=64`$.

### No large positive excursion of $`y`$ between readings

The identity

```math
 \frac{d}{dt}e^{(t+y)/640}=\frac{e^{(t+x)/640}}{640}
```

shows that the function on the left before differentiation is convex, since $`1+\dot x=P_v>0`$. At $`t=t_i+uh`$, $`0\le u\le1`$, its chord bound gives

```math
 y(t)\le\max(y(t_i),y(t_{i+1}))
       +640\left[\log(1-u+u e^{h/640})-u h/640\right].
```

The second derivative in $`s`$ of $`\log(1-u+u e^s)`$ equals $`p(1-p)\le1/4`$, with $`p=u e^s/(1-u+u e^s)`$. The extra term is at most $`h^2/(8\cdot640)=.8`$. Consequently $`y<-12.4`$ and $`D<1.0011`$ over the full interval.

### Interior values of $`x`$ from the same samples

Integrating the identity on one panel gives the positive weighted mean

```math
 e^{m_i/640}=
 \frac{e^{(h+y(t_{i+1}))/640}-e^{y(t_i)/640}}{e^{h/640}-1}
 =\frac{\int_0^h e^{s/640}e^{x(t_i+s)/640}\,ds}
         {\int_0^h e^{s/640}\,ds}.
```

By continuity there is $`s_i\in[t_i,t_{i+1}]`$ with $`x(s_i)=m_i`$. Taking the adverse endpoints independently at the two samples gives these strict bounds, with [exact checks](check.py).

| Panel start | Lower $`m_i`$ | Upper $`m_i`$ |
|---:|---:|---:|
| 512 | −22.12 | −21.69 |
| 576 | −22.02 | −21.58 |
| 640 | −21.66 | −21.23 |
| 704 | −21.05 | −20.62 |
| 768 | −20.19 | −19.76 |
| 832 | −19.09 | −18.66 |
| 896 | −17.74 | −17.31 |
| 960 | −16.14 | −15.71 |
| 1024 | −14.31 | −13.88 |
| 1088 | −12.23 | −11.80 |
| 1152 | −9.91 | −9.48 |

### Bounding $`v`$ in the correct time directions

The last two rows give $`x(s_{10})-x(s_9)>1.89`$, so $`s_{10}>s_9`$. Their distance is at most 128. At some time $`t_L\in[s_9,s_{10}]`$ one has $`P_v>1.014`$, hence $`v>1.014`$. The scalar differential inequality for $`v`$ implies at every earlier time in the interval

```math
                 v>2-.986 e^{704/N}>.97 .
```

Thus $`\dot x>.97/1.0011-1>-.032`$ there. Since $`s_2\le704<t_L`$, going backward from $`x(s_2)<-21.23`$ gives $`x<-21.23+192(.032)<-15`$ up to $`s_2`$.

The first and third rows give $`s_2-s_0\ge64`$ and $`x(s_2)-x(s_0)<.89`$. At some $`t_E\in[s_0,s_2]`$ we therefore have

```math
             v<1.0011(1+.89/64)<1.016 .
```

At $`v=1.016`$ the field points strictly upward whenever $`x<-15`$. Hence $`v<1.016`$ before $`t_E`$ too. After $`t_E`$ the differential upper bound gives $`v<2-.984e^{-704/N}<1.06`$. In particular $`\dot x<.06`$ on the entire interval. For times after $`t_L`$ use $`x(s_9)<-11.80`$ and this upper speed to get $`x<-11.80+.06(128)<-4`$. At $`v=.97`$ the field again points strictly upward, so the earlier lower bound persists. This proves

```math
               .97<v<1.06,\qquad -.032<\dot x<.06
                 \quad(512\le t\le1216).
```

These steps prevent an unbounded competitor from invalidating the later local estimates. The value of $`v`$ at a single mean-value time was used with the one-sided inequality and the boundary signs, without assuming monotonicity on the whole window.

### Uniform coefficients for the differences

Every $`x`$ exceeds $`-22.12-.06(64)>-26`$ by the table and the speed bound. To bound it above, let $`\mathbb E`$ use density proportional to $`e^{s/640}`$ on $`[0,h]`$. Jensen's inequality gives $`\mathbb E x(t_i+s)\le m_i`$. For $`u\in[0,h]`$ one has

```math
          x(t_i+u)\le m_i+.06\,\mathbb E|s-u|.
```

The last expectation is convex in $`u`$, and $`\mathbb E s=h/(1-e^{-h/640})-640\in(31,33)`$, so it is less than 33. Hence $`x<-9.48+.06(33)=-7.50`$ and $`E<.0006`$.

Since $`\dot y\ge(x-y)/640`$, comparison with $`x=-26`$ gives $`y>-18`$ from the left endpoint of every panel. This and $`y<-12.4`$ imply $`.978<W<1.022`$. From $`\ddot y=W(P_v-W)/640`$ we now have $`|\ddot y|\le1.022(.06+.022)/640`$. The linear interpolation error at length 64 is at most $`64^2\sup|\ddot y|/8`$, giving $`y<-13.2`$ and $`D-1<.0005`$. All these bounds also hold on segments in $`(x,y)`$ when bounding scalar derivatives of $`e^x`$, $`1/D`$ and $`e^{(x-y)/640}`$.

## 2. Difference inequalities including both ends of the window

Take differences between two eligible candidates, writing $`Z=\Delta x,\ R=\Delta H,\ U=\Delta y`$, and let $`X,B,Y`$ be the respective suprema of absolute values on the full interval. Put $`X_0=|Z(896)|`$ and $`B_0=|R(896)|`$. With $`\epsilon=\max_i|U(t_i)|`$, introduce the following nonnegative linear functions of the unknown bounds.

```math
 \begin{aligned}
 F&=.0005 B/128+.0006 X/16384+1.06(.0005)Y,\\{}
 J&=B/16384+.0006 X/128,\qquad M=B/128+F .
 \end{aligned}
```

Then

```math
     |\dot Z-R/128|\le F,\qquad |\dot R|\le J,\qquad |\dot Z|\le M.
```

In fact $`\Delta v=R/128-\Delta E/16384`$ and $`\Delta P_v=\Delta v/D_1+v_2\Delta(1/D)`$. On the entire segment $`|(1/D)_y|\le .0005`$, $`|(e^x)_x|\le.0006`$. The $`H`$ equation gives the asserted $`J`$. Also

```math
 \dot U=c(t)(Z-U)/640,\qquad |c(t)-1|\le .022,
 \qquad
 640\ddot U=W_1\dot Z+(P_{v,2}-W_1-W_2)\dot U .
```

The last coefficient has absolute value below $`1.08`$, since $`.968<P_{v,2}<1.06`$. Thus by integration from the center for $`Z,R`$ and interpolation on every panel for $`U`$,

```math
 \begin{aligned}
 X&\le X_0+384M,\qquad B\le B_0+384J,\\{}
 Y&\le\epsilon+.8(1.022)\left[M+1.08(X+Y)/640\right].
 \end{aligned}                                                     \tag{1}
```

In particular the estimates for $`U`$ used at interior times do not assume hidden observations there.

## 3. Recovering the central pair using the end readings

Use the time coordinate $`s=t-896`$ and write $`Z_0,R_0,U_0`$ for the signed central values. In either time direction,

```math
  |Z(s)-Z_0-sR_0/128|\le F|s|+J s^2/256.
```

Here and below functions of $`s`$ denote evaluations at $`896+s`$. Write $`640\dot U+U=Z+(c-1)(Z-U)`$ and integrate with the factor $`e^{s/640}`$. At either $`s=320`$ or $`-384`$ put

```math
 A_s=1-e^{-s/640},\qquad
 \frac{U(s)-U_0}{A_s}
   = Z_0-U_0+\left(\frac{s}{128 A_s}-5\right)R_0+\zeta_s .           \tag{2}
```

The oriented time integral after division by $`A_s`$ is a **positive normalized mean** with density proportional to $`e^{r/640}`$ between $`0`$ and $`s`$, including negative $`s`$. In that mean the signed first moment is $`s/A_s-640`$. Set

```math
 p=1/A_{320},\qquad m=-1/A_{-384},\qquad
 k_+=(5/2)p-5,\qquad k_-=5-3m .
```

The two slope factors in (2) are $`k_+`$ and $`-k_-`$ with $`k_\pm>0`$. The mean of $`|r|`$ is $`128k_\pm<174`$ and that of $`r^2`$ is at most $`384(174)`$. Using $`|Z(r)|\le X_0+|r|M`$ therefore gives

```math
       |\zeta_s|\le C=174F+174(384)J/256+.022(X_0+174M+Y).
```

Let $`w=k_-/(k_++k_-)`$. Subtracting the two equations eliminates $`Z_0-U_0`$, and weighting them by $`w,1-w`$ eliminates $`R_0`$. In the latter calculation retain the common $`U_0`$. Its coefficient in $`Z_0`$ is $`1-wp+(1-w)m>0`$, and the coefficients of $`U(320)`$ and $`U(-384)`$ are $`wp`$ and $`-(1-w)m`$. The absolute sum is $`1+2(1-w)m<2.22`$. Also $`p+m<3.759`$ and $`k_++k_->2.704`$. Hence

```math
      X_0\le2.22\epsilon+C,\qquad
      B_0\le 2(3.759\epsilon+C)/2.704 .                                \tag{3}
```

This estimate works without assuming any sign correlation of the sampled errors.

## 4. Closing the bounds without a bootstrap assumption

Combine (1) and (3) into $`u\le T_\epsilon(u)`$ for $`u=(X,B,Y,X_0,B_0)`$. The map $`T_\epsilon`$ is affine with nonnegative coefficients and has nonnegative constant terms proportional to $`\epsilon`$. The exact check evaluates it at $`\epsilon=.0105`$ and at

```math
                  a=(.14,.034,.011,.027,.032).
```

The results, rounded upward, are

```math
 \begin{aligned}
 C(a)&\le.003626986464,\\{}
 T_{.0105}(a)&\le(.131291688750,.033048875000,.010930389088,
                   .026936986464,.031876099456)<a .
 \end{aligned}
```

The last inequality is strict in **each** coordinate. To see why this closes an a priori bound, let $`r=\max_j u_j/a_j`$. Finiteness follows from ordinary continuity on the interval. If $`r\ge1`$, then $`u\le T_{.0105}(u)\le T_{.0105}(ra)\le rT_{.0105}(a)<ra`$ for sample errors at most $`.0105`$, contradicting attainment of the maximum. Hence $`u<a`$, and substitution once more proves the sharper five bounds above. This avoids any inference from the existence of a small feasible box alone.

For arbitrary mutual discrepancy $`\epsilon>0`$, multiply the vector $`a`$ by $`\epsilon/.0105`$ and repeat, since all five inequalities are jointly homogeneous in $`u,\epsilon`$. Passing to zero also works because every positive discrepancy cap then applies. The five coefficients can be taken to be $`12.504,3.148,1.041,2.566,3.036`$, in that order. The exact saddle itself is eligible, proving the stated central box.

For further interval pruning, if $`|U(t_i)|\le.0105`$ the following correlated constraints are immediate from (2):

```math
 \begin{aligned}
 |Z_0+k_+R_0+(p-1)U_0|&\le .0105p+.003626986464,\\{}
 |Z_0-k_-R_0-(m+1)U_0|&\le .0105m+.003626986464 .
 \end{aligned}
```

Here $`p,m`$ are the positive weights defined in §3, unrelated to any parameters of the original equation.

## 5. Arithmetic

The script [check.py](check.py) uses the reference readings and reproduces [check.out](check.out). Run `python3 -I -B paper-ii/verify.py` from the repository root to include this comparison. The resulting state bound is an input to [the finite proof](../../../decision/FINITE.md).
