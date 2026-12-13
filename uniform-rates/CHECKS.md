# How to read and replay the checks

The analytical proofs depend on the written estimates. Exact arithmetic checks verify the stated constants and selected identities. The one-fourteenth proof additionally needs successful finite interval comparisons. Independent review here means review by a separately tasked AI agent.

Run from this directory with Python 3, the standard library and Clang as described in [the full replay guide](strip/REPLAY.md).

~~~sh
python3 -I -B check_short.py
python3 -I -B strip/verify.py
~~~

The first command compares ten supplementary outputs and should finish in seconds. The second compiles two C++ sources and recomputes the interval comparisons. It can take more than ten minutes. Each command fails on disagreement. The [short report](short.txt) and [full replay](strip/replay.txt) describe the expected outputs.

| Supporting program | What it checks | Limitation |
| --- | --- | --- |
| [Exact identities](review/exact.py) and [small exponents](review/exponent.py) | Rational instances of energy identities, extremal estimates and frozen derivatives | Sampled algebra supplies regression tests. Universal estimates are proved in the notes. |
| [Fourth power](review/polynomial_exact.py) | Average, excursion and derivative bounds, polynomial interpolation and the final square | Relies on the analytic inequalities of [the proof](POLYNOMIAL.md). |
| [Cubic](review/cubic_exact.py) | Coefficients of the mixed correction, positivity of a quadratic form, four sign branches and final margins | Relies on [the graph and dynamics](CUBIC.md). |
| [First obstruction](analysis/join_barrier.py) and [separate integral estimates](review/join.py) | Truncated atanh bounds and independent rectangle sums | Establish a barrier to the stated pointwise proof. |
| [Two tests](analysis/two_states.py) | Incompatible left slopes under two necessary conditions | The two states may be dynamically impossible. |
| [History](high/past.py) and [separate checks](review/past_exact.py) | Exponential enclosures, the limiting comparisons' finite constants and a separate area proof of profile compatibility | The history inequality is necessary. |
| [Low profiles](review/allrows.py) | End slopes of $F$ across 5,592 knots, including 20 decreasing intervals of $c$, and low parameter coverage | The large subdivision checks are in the main replay. |

For the independent area calculation use $\lambda/(1+\lambda)$ to map the positive ratio axis to $(0,1)$. Every positive-area intersection of the two finite tilings has matching endpoint data. The areas sum to one and the union of the matched closed rectangles is closed, so their complement in the square is empty. This supplements the elementary grid comparison. Different pairs meeting only on edges need not match each other. Fix a single matching pair containing the parameters throughout any trajectory.

These files are proposed mathematical results for inspection. No site acceptance, leaderboard award or Lean proof of the new results is implied.

