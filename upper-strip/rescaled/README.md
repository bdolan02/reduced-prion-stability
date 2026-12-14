# A second computation through 13/16000

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

Run from this directory using Python 3.9 or later, with assertions enabled, and C++20.

~~~sh
python3 -I -B verify.py --jobs 3
~~~

This checks the same [mathematical reduction](../EXTENSION.md) using a different time variable and [cubic arithmetic](cubic.hpp). The code takes no boxes or acceptance decisions from the primary program. Both computations depend on the same analytical argument and use IEEE binary64 under the [stated assumptions](../VALIDATION.md). This is a second implementation by the same research project.

## Field and arithmetic

With $ds/d\xi=D=1+mK$, the reverse field becomes
$$
 x_\xi=K-H+mE,\qquad H_\xi=D(mH-1+lE),\qquad y_\xi=-DG .
$$
On a candidate compact invariant set $1\le D<1+236/128$. In particular a finite step in this clock represents a point on the same orbit. The [transport routine](dynamics.hpp) computes the state through degree 13 in normalized time and uses an order-14 remainder on a validated tube. The velocity series involve no reciprocal. The auxiliary equations are $E_\xi=Ex_\xi$, $K_\xi=Ky_\xi$ and $G_\xi=\gamma(128+G)(x_\xi-y_\xi)$.

The [earlier proof, §§1–3](../../lower-gap/rescaled/README.md) applies with the following replacements. The scalar exponential uses division by 128, a degree-18 polynomial and seven squarings with a separate cutoff below $-48$. The force argument has norm less than $.25$. For a width $s_0\le72$ in $x$ and $.5$ in $y$, the change of force is at most $179a_+(s_0+.5)$ because
$$
 128e^{.25+.000829\cdot72.5}<179 .
$$
For the positive majorant of each higher force coefficient use $1/1200$ in place of $\gamma$ because $\gamma\le a_+<.000829<1/1200$. The actual signed series retains the full exponent model $q/40000$. All other positive recurrences, degree bounds, overflow checks and the enlarged remainder factor 1.02 agree with the cited proof. In particular the checked maximum accumulated loss exponent is 66.

## Decisions

The [comparison routine](criteria.hpp) uses $c=-79/16$ and the speed coefficient 132. It brackets the maximum by bisection against the available energy bound. For a proposed integer $n<76$ it tests $n^2/2>\max(4,f(M_0))$ with an upper enclosure on the right. Then $\Phi(-n)>n^2/2$ suffices by the positive series. Otherwise use $n=76$ with $f(M)<5028$. For $u\ge0$, the rational upper bound $u(2+u)/(2+2u)$ for $\log(1+u)$ has zero excess at zero and excess derivative $u^2/[2(1+u)^2]$. This replaces the logarithm in the integrated comparison, after multiplication by the positive denominator. Both squared speed conditions use model operations, with $89/64>1.39$. The contact comparison clears $(1+mu_0)^5>0$ instead of inverting it.

The [driver](recheck.cpp) uses integer endpoints scaled by $2^{42}$, checks exact midpoints, and visits the upper child first. The [script](verify.py) checks the grid constants, exponent interval, rational side conditions, tree identities, decision counts and byte equality with [the transcript](cover.txt). The resulting 10 roots have 19,252 leaves, 2,770,965 attempted steps, maximum depth 24 and 256 transfers to excluded contacts.
