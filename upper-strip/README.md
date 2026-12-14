# The interval from 1/1250 through 13/16000

[bdolan02](https://github.com/bdolan02) · 14 December 2026 · AI-assisted mathematics with OpenAI Codex (GPT-6)

The [proof](EXTENSION.md) extends global asymptotic stability on the line through [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) from $\gamma=1/1250$ through $\gamma=13/16000$. Both endpoints are included. The argument applies to all positive initial conditions of [Gabriel's autonomous limiting equations](https://doi.org/10.3934/mbe.2015.12.789).

A compact invariant obstruction would have a maximum of a particular scalar. An unusually low second coordinate at that maximum forces a crossing of another surface. The proof excludes the crossings independently, then excludes every remaining maximum. It uses no periodic-orbit assumption or local expansion at a fold.

| Check | Terminal boxes | What is recomputed |
|---|---:|---|
| [Primary](VALIDATION.md) | 20,036 | Trees, interval integrations and exit conditions |
| [Rescaled](rescaled/README.md) | 19,252 | New trees and integrations after a positive time change |
| [Integer](../fold-threshold/fixed/README.md) | 20,036 | The primary proposals on an integer grid with fresh error bounds |

From the repository root run

~~~sh
python3 -I -B upper-strip/verify.py --jobs 2
python3 -I -B upper-strip/rescaled/verify.py --jobs 2
~~~

The [reproduction guide](../fold-threshold/VERIFICATION.md) covers dependencies, integer verification and the earlier intervals. The [next proof](../fold-threshold/THEOREM.md) then extends the result through every exponent strictly below the fold and treats equality separately.
