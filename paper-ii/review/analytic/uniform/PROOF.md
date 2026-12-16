# Uniform entry at time 896 from twelve shifted readings

[Paper II](../../../../Paper-II.pdf) · [Supplement](../../../README.md) · [Proof map](../../../GUIDE.md) · [Verification](../../../VERIFICATION.md)

The input is the stated enclosure of the true trajectory. Only positivity is assumed for the initial state of a competing trajectory. See [the rational calculation](check.py), its [output](check.out) and [the main entry proof](../../../decision/ENTRY.md).

The strict upper vector $`(.24,.12,.012,.046,.107)`$ works. Even the direct 32-unit transfer gives

```math
 (|\Delta x|,|\Delta H|,|\Delta y|)(896)
 \le (.076109780125,.107276375,.012)
 < (.078,.109,.015).
```

This proves the entry condition for `seedBox` in [uniform.cpp](../../../decision/uniform.cpp), including both endpoint offsets. Sections 1–3 suffice. Sections 4–5 give two optional improvements. Using the whole window gives

```math
 \boxed{ (|\Delta x|,|\Delta H|,|\Delta y|)(896)
 \le (.031052711583,.032584538129,.010474225608)
 < (.032,.033,.0105).}
```

All three coordinates are differences at the **same unshifted time relative to the true mark**. To obtain radii from the exact saddle reference, add the true displacement as in §6.

## 1. Input geometry and uniform control of the rates

Write $`t_i=512+64i+\psi`$ for $`0\le i\le11`$, $`-32\le\psi\le32`$. Use a star to identify the true trajectory. The competitor satisfies $`|y(t_i)-y_*(t_i)|\le b=.010`$. The true inputs are

```math
\begin{array}{rl}
 [480,1248] & -17<y_*<-12.75,\qquad |\dot y_*|<.014,\\{}
 [480,672] & \dot x_*<.008,\\{}
 [1056,1248] & \dot x_* >.030,\\{}
 [672,1120] & y_*<-15.1,\qquad -22<x_*<-12.
\end{array}
```

These are the tests at lines 86–109 of [the source](../../../decision/uniform.cpp) and the [first two transcript lines](../../../decision/uniform.out). The lower $`y_*>-17`$ is imposed by `inner` at line 91. It does not appear as a printed endpoint. The time windows are closed. In particular $`[t_0,t_2]\subset[480,672]`$, $`[t_9,t_{11}]\subset[1056,1248]`$ and $`[t_3,t_9]\subset[672,1120]`$. A single common offset is used throughout.

Set $`h=64`$, $`N=16384`$, $`v=V/8192`$, $`E=e^x`$, $`D=1+256e^y`$, $`P_v=v/D`$ and $`W=e^{(x-y)/640}`$. Use the [fixed equations](../../../HYPOTHESES.md) in original time,

```math
 \dot x=P_v-1,\quad \dot y=W-1,\quad
 \dot v=(2-v-E P_v)/N,\quad H=128(v-1)+E/128,
 \quad 128\dot H=1-H/128-(1-1/N)E .
```

In particular $`640\dot W=W(P_v-W)`$.

### Convexity and means

The identity

```math
 \frac{d}{dt}e^{(t+y)/640}=\frac{e^{(t+x)/640}}{640}
```

has increasing right side because $`1+\dot x>0`$. The chord bound on $`[t_i,t_{i+1}]`$ therefore gives $`y\le\max(y_i,y_{i+1})+.8`$ for either trajectory, writing $`y_i=y(t_i)`$. Indeed at fractional position $`u`$ the excess is at most $`640[\log(1-u+u e^{h/640})-u h/640]`$. The second derivative of $`\log(1-u+u e^s)`$ in $`s`$ is bounded by $`1/4`$, so the excess is at most $`h^2/(8\cdot640)`$. Hence $`y<-11.94`$ and $`D<1.0017`$ throughout.

Integrating the same identity defines a number $`m_i`$ by

```math
 e^{m_i/640}=
 \frac{e^{(h+y_{i+1})/640}-e^{y_i/640}}{e^{h/640}-1}
 =\frac{\int_0^h e^{s/640}e^{x(t_i+s)/640}\,ds}{\int_0^h e^{s/640}\,ds}.
```

The value $`m_i`$ lies between the minimum and maximum of $`x`$ on the panel. On the straight segment between the two pairs of input readings set $`z=(h+y_{i+1}-y_i)/640`$. Its lower bound is $`(64(.986)-.020)/640`$, since the true endpoint difference has magnitude below $`.014h`$. Thus $`e^z>1.1`$. The two partial derivatives of $`m_i`$ with respect to $`y_i,y_{i+1}`$ are $`-1/(e^z-1)`$ and $`e^z/(e^z-1)`$. Their absolute sum is below 21, giving

```math
                           |m_i-m_i^*|<.21 .
```

### Secants separated by exactly 64

For either trajectory the ratio of the two consecutive weighted means of $`e^{x/640}`$ is a positive weighted mean of $`e^{(x(t_{i+1}+s)-x(t_i+s))/640}`$ on $`0\le s\le h`$, since the denominator contributes the positive weights $`e^{(s+x(t_i+s))/640}`$. Thus $`m_{i+1}-m_i`$ equals $`x(t_{i+1}+s)-x(t_i+s)`$ at some $`s`$. Merely comparing two individually chosen mean-value times would not guarantee a 64-unit secant.

The true early and late slopes imply $`m_1^*-m_0^*<.008h`$ and $`m_{10}^*-m_9^*>.030h`$. Apply the secant identity to the competitor after allowing $`.42`$ on these differences. By the ordinary mean value theorem there are times $`t_E\in[t_0,t_2]`$ and $`t_L\in[t_9,t_{11}]`$ such that

```math
 v(t_E)<v_u=1.0017(1+.008+.42/h)=1.01628725625,\qquad
 v(t_L)>v_l=1+.030-.42/h=1.0234375 .
```

The true trajectory satisfies these bounds too. The scalar inequality $`\dot v\le(2-v)/N`$ gives an upper bound forward from $`t_E`$ and a lower bound backward from $`t_L`$. On $`[t_2,t_9]`$ both time differences are at most 576. Consequently

```math
 .988 <2-(2-v_l)e^{576/N}<v<2-(2-v_u)e^{-576/N}<1.051,\qquad
 -.014<\dot x<.051 .
```

### Inner coefficients on $`[t_3,t_9]`$

The true $`x`$ bounds imply $`-22.21<m_i<-11.79`$ on each of these panels. The speed just obtained gives $`-25.5<x<-8.5`$ throughout. Chord convexity gives $`y<-15.1+.010+.8=-14.29`$. Since $`\dot y\ge(x-y)/640`$, the left reading of each panel gives $`y>-25.5+8.49e^{-.1}>-18`$. Therefore

```math
       D-1<.00016,\qquad E<.00021,\qquad |W-1|<.018 .
```

This verifies the looser coefficients $`.00025,.0007,.025`$ in the proposed argument with strict margins.

## 2. Common difference and endpoint estimates

Use $`Z=\Delta x,\ R=\Delta H,\ U=\Delta y`$. Write $`X,B,Y`$ for their suprema in absolute value over the window under consideration, and $`X_0,B_0`$ for $`|Z|,|R|`$ at $`t_6=896+\psi`$. Put $`s=t-t_6`$, using $`[-m,p]=[-192,192]`$ for the inner proof or $`[-384,320]`$ for the full proof in §5. Write $`Z_0,R_0,U_0`$ for the signed shifted center values. Use bounds $`D-1<d_0`$, $`E<e_0`$, $`|W-1|<w_0`$, $`v<1.062`$ and $`.978<P_v<1.062`$ for both trajectories.

Define

```math
 \begin{aligned}
 F &= d_0B/128+e_0 X/N+1.062d_0Y,\\{}
 J &= B/N+e_0 X/128,\qquad M=B/128+F .
 \end{aligned}
```

Then $`|\dot Z-R/128|\le F`$, $`|\dot R|\le J`$, $`|\dot Z|\le M`$. Use $`\Delta v=R/128-\Delta E/N`$, $`|\Delta E|\le e_0X`$, $`|\Delta(1/D)|\le d_0 Y`$ and the displayed equation for $`\dot H`$. Also

```math
 640\dot U=c(Z-U),\qquad |c-1|\le w_0,\qquad
 640\ddot U=W_1\dot Z+(P_{v,2}-W_1-W_2)\dot U .
```

The final coefficient has magnitude below $`1.10`$ for all the stated bounds. Linear interpolation of $`U`$ on every 64-unit panel gives the third inequality in

```math
 X\le X_0+mM,\qquad B\le B_0+mJ,\qquad
 Y\le b+.8(1+w_0)\big(M+1.10(X+Y)/640\big).               \tag{1}
```

In particular the interior bound on $`U`$ needs no observations between the samples.

In either time direction,

```math
              |Z(s)-Z_0-sR_0/128|\le F|s|+J s^2/256 .
```

Solve $`640\dot U+U=Z+(c-1)(Z-U)`$ with the integrating factor $`e^{s/640}`$. At $`s=p,-m`$ this gives

```math
 \frac{U(s)-U_0}{1-e^{-s/640}}
  = Z_0-U_0+\left(\frac{s}{128(1-e^{-s/640})}-5\right)R_0+\zeta_s .
                                                                    \tag{2}
```

After dividing by $`1-e^{-s/640}`$, the weighted integral is a positive normalized mean even at negative $`s`$. Write

```math
 a_+=(1-e^{-p/640})^{-1},\quad a_-=(e^{m/640}-1)^{-1},\quad
 k_+=pa_+/128-5,\quad k_-=5-ma_-/128,\quad K=k_++k_- .
```

The two slopes in (2) are $`k_+`$ and $`-k_-`$. The weighted mean of the absolute time from center is $`128k_\pm`$ on the respective side. It is below $`L=101`$ in the symmetric inner proof and below $`L=174`$ in the full proof. The second moment is bounded by $`mL`$. Consequently

```math
            |\zeta_s|\le C=LF+mLJ/256+w_0(X_0+LM+Y).
```

Subtract the two equations in (2) to obtain

```math
                       B_0\le 2[(a_++a_-)b+C]/K .                  \tag{3}
```

For any $`|r|\le32`$ take the combination with weights $`w=(k_-+r/128)/K`$ and $`1-w`$, both positive. This solves for $`Z_0+rR_0/128`$. The coefficients on $`U(p),U(-m),U_0`$ are $`wa_+,-(1-w)a_-,1-wa_++(1-w)a_-`$. Their absolute sum equals

```math
 S(r)=\max\{1+2(1-w)a_-,\ 2wa_+-1\}.
```

It follows that

```math
 X_0\le S(0)b+C,\qquad
 |Z(r)|\le S(r)b+C+|r|F+r^2J/256 .                             \tag{4}
```

A direct bound $`|Z(r)|\le X_0+|r|M`$ is also valid. The constants verified in [check.py](check.py) are

| Window | $`L`$ | Lower $`K`$ | Upper $`a_++a_-`$ | Upper $`S(0)`$ | Upper $`S(r)`$ for $`\lvert r\rvert\le32`$ |
|---|---:|---:|---:|---:|---:|
| Inner | 101 | 1.5 | 6.717 | 4.001 | 4.954 |
| Full | 174 | 2.704 | 3.759 | 2.22 | 2.45 |

In the first row $`K=1.5`$ exactly since $`a_+-a_-=1`$. Taking $`r=-\psi`$ returns to the fixed time 896. Only (3) and the first part of (4) are needed for the proposed box.

## 3. The proposed test

Set $`u=(X,B,Y,X_0,B_0)`$. The right sides of (1), the first part of (4) and (3), in this order, give $`u\le T_b(u)`$ with a nonnegative affine map. A **strict** componentwise bound $`T_b(a)<a`$ at a positive test vector proves $`u<a`$. Otherwise $`q=\max_j u_j/a_j\ge1`$ and $`u\le T_b(qa)\le qT_b(a)<qa`$, contradicting an attained maximum. This reasoning starts with finite suprema from continuity and does not assume that $`u`$ is already small.

For the proposed coefficients $`(d_0,e_0,w_0)=(.00025,.0007,.025)`$, let

```math
                   a=(.24,.12,.012,.046,.107).
```

The arithmetic gives

```math
 C(a)\le.004826574803,\qquad
 T_b(a)\le(.226658680750,.108658250000,.011126725616,
              .044836574803,.095995433071)<a .
```

At time 896 the original $`a`$ already gives $`|Z|\le.046+32M(a)\le.076109780125`$, $`|R|\le.107+32J(a)\le.107276375`$, and $`|U|\le.012`$. This verifies all three proposed radii. Using (4) directly improves the triple to $`(.054510901803,.096271808071,.011126725616)`$.

## 4. Optional improvement using only the inner interval

Use the sharper inner coefficients $`(.00016,.00021,.018)`$ and test vector $`(.2,.098,.011,.044,.095)`$. Then

```math
 T_b(a)\le(.191382883228,.096211437500,.010920496314,
            .043074894158,.093646525544)<a .
```

Using (4) at $`r=-\psi`$, (3) plus $`32J`$ and the interpolation estimate gives

```math
                 (|Z|,|R|,|U|)(896)\le(.052693946311,.093848431794,.010920496314).
```

Here the notation on the left uses the unshifted original clock.

## 5. Optional improvement from the full interval

The same early and late witnesses supply stronger entry bounds at modest cost. To avoid any ambiguity about shifted endpoints, every time $`t_i`$ below still contains $`\psi`$, while 672 and 1120 are fixed times in the given true bounds.

1. Going back from $`t_L`$ by up to 704 gives $`v>2-(2-v_l)e^{704/N}>.98`$, so $`\dot x>-.022`$ before that witness. Take a point in $`[t_3,t_4]`$ attaining its anchor $`m_3<-11.79`$. Going back from it to $`t_0`$ costs at most $`256(.022)`$, keeping $`x<-6`$ through $`t_E`$. At $`v=1.017`$ the field therefore points upward on the segment through the point attaining $`m_3`$. Since $`v(t_E)<v_u<1.017`$, this proves $`v<1.017`$ back to $`t_0`$. Forward from $`t_E`$ use $`v<2-(2-v_u)e^{-704/N}<1.058`$.
2. Thus $`\dot x<.058`$ throughout. A point in $`[t_8,t_9]`$ attains $`m_8<-11.79`$. From it to $`t_{11}`$ the time is at most 192, so $`x<-11.79+192(.058)<0`$ after $`t_L`$. At $`v=.98`$ the field points upward there. This keeps $`v>.98`$ for the remainder and proves $`-.022<\dot x<.058`$ throughout. The argument also covers the true track.
3. Since $`x_*=y_*+640\log(1+\dot y_*)>-26.1`$, every anchor exceeds $`-26.31`$. Thus $`x>-26.31-64(.058)>-30.1`$. Comparing $`\dot y\ge(x-y)/640`$ from each left reading gives $`y>-30.1+13.09e^{-.1}>-18.3`$.
4. At time 672 the true bounds give $`D_*<1.00008`$ and $`v_*<1.008(1.00008)`$. By forward comparison for up to 576, $`\dot x_*<.043`$ until time 1248. Thus $`x_*(t)<-12+.043(t-1120)`$ for $`1120\le t\le1248`$. On $`[t_9,t_{10}]`$ the part before 1120 already has $`x_*<-12`$, and the remaining part has $`x_*<-12+.043(64)`$. On $`[t_{10},t_{11}]`$, whose left endpoint is between 1120 and 1184, one has $`x_*(t_{10}+s)<-12+.043(64)+.043s`$.
5. With $`\mathbb E`$ denoting the normalized panel weight proportional to $`e^{s/640}`$, the mean of $`s`$ is $`64/(1-e^{-.1})-640\in(31,33)`$. Hence both late true anchors are bounded above by $`A=-12+.043(64)+330(e^{.0043}-1)`$.

   Indeed use the chord upper bound on $`e^{.043s/640}`$ and then $`\log(1+q)\le q`$, giving $`640\log\mathbb E e^{.043s/640}\le (640\cdot33/64)(e^{.0043}-1)`$. All inner anchors already have a smaller upper bound. By Jensen, $`\mathbb E x(t_i+s)\le m_i`$. Since $`\sup_{u\in[0,64]}\mathbb E|s-u|<33`$ by convexity in $`u`$, every $`x`$ on these panels is below $`A+.21+.058(33)<-5.70`$. The earlier segment through $`t_3`$ was bounded by $`-6`$ in step 1. This proves $`E<.0034`$ throughout.
6. Together with $`y<-11.94`$ the bounds on $`x,y`$ imply $`.97<W<1.03`$. Now $`|\ddot y|\le1.03(.058+.03)/640`$, and interpolation from the endpoint readings gives $`y\le-12.74+.8(1.03)(.088)`$. Therefore $`D-1<.0009`$.

Run §2 with the full window $`(m,p)=(384,320)`$, coefficients $`(.0009,.0034,.03)`$, and test vector $`a=(.15,.037,.0106,.029,.033)`$. The result is

```math
 T_b(a)\le(.144002341445,.035397187500,.010474225608,
              .028394212426,.032384772504)<a .
```

Equation (4) and the other two estimates at $`r=-\psi`$ give the sharper triple in the opening result. Since each candidate's coefficient bounds depend only on its own membership in the stated band, the same derivation applies to two candidates both in the band. If $`\epsilon`$ bounds their mutual discrepancy at the twelve samples, scale the test vector by $`\epsilon/.010`$ in the homogeneous estimates, or pass to zero by arbitrarily small positive bounds. Their differences at time 896 are bounded componentwise by $`(3.11,3.26,1.05)\epsilon`$.

## 6. Applying the bound

The first pair box is for the *difference* at 896. The third transcript row bounds the true displacement from the saddle by $`(.003072020,.000334018,.001643953)`$. Adding the larger $`(.078,.109,.015)`$ gives strict containment in the first model radii $`(.085,.115,.018)`$. With the full-window improvement the sum also fits $`(.040,.049,.016)`$. This last comparison checks containment only. The replay uses the original radii.
