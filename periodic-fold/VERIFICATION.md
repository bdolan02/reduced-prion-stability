# Reproduce the proof

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematics with OpenAI Codex (GPT-6)

This folder studies one parameter line of [Pierre Gabriel's equations](https://doi.org/10.3934/mbe.2015.12.789) through [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). The arguments are written proofs with computer-assisted bounds. They still require mathematical and software review. No new Lean formalization, human peer review or platform acceptance is claimed.

## Run

From this directory use Python 3.9 or later, GMP with its C++ interface, and a C++20 compiler with signed 128-bit integers and 64-bit long. The tested setup used Python 3.9.6, Apple Clang 21.0.0 and GMP 6.3.0. No Python packages are needed.

~~~sh
python3 -I -B verify.py
~~~

The only external input is [Taprooted's pinned source](https://github.com/Taprooted/left-to-solve-biology/blob/e2fc29dfea55206ed4139745317676f892623c62/proofs/prion-general-incidence-global-stability.lean), read as coefficient data for the row 00 comparison. The verifier checks SHA-256 before use and never executes that file. To run entirely offline, give a local copy.

~~~sh
python3 -I -B verify.py /path/to/pinned-source.lean
~~~

Set CXX to the compiler executable if needed. If GMP is outside the compiler's search path, set GMP_PREFIX to the directory containing include and lib. An Apple Silicon Homebrew prefix is detected automatically. Compilation occurs in a temporary directory. Expect about two minutes on hardware comparable to the test system. The [expected transcript](replay.txt) ends with “All exact checks passed.”

## Which evidence supports each claim

| Claim | Source | Saved output |
|---|---|---|
| [Global stability through $1/131328$](ENERGY.md) | [identities and inequalities](energy.py), [separate Sturm check](sturm.py) | [energy](energy.txt), [Sturm](sturm.txt) |
| [Periodic orbits and fold](PROOF.md), including two auxiliary junctions | [driver](verify.cpp), [flow and derivatives](flow.hpp), [arithmetic](interval.hpp), [time integration](validate.hpp) | [seven tests](point.txt) |
| [Second implementation](DISK.md) for the fold and four cycles at $1/800$ and $1/640$ | [complex-time method](disk.cpp) | [five tests](disk.txt) |
| [Identification of the original orbit](ROW00.md) | [rational chart test](row00.py) | [inclusion](row00.txt) |
| [Connected branches](CONTINUATION.md) | [models](models.hpp), [continuation](chain.cpp), [predictor data](segments.txt), [independent rational joins](joins.py) | [174 segments](chain.txt), [endpoint and seed checks](joins.txt) |

The [driver](verify.py) compares all seven output files byte for byte. It also requires rejection of a shooting center displaced by ten radii, a doubled period with the panel count doubled, and a one-unit mismatch in the next polynomial at a seam. No floating-point comparison participates in accepting the theorems. The [exploratory calculations](NUMERICS.md) can be reproduced separately.

The point verifier takes a four-line shooting seed, the number of free coordinates, panel count, Taylor order and exponent for the negative power of ten defining the box radius. The chain verifier reads its table on standard input and checks its connections to the point boxes in the seeds directory. The disk implementation uses the same shooting guesses and equations and its own rounding, derivatives, time steps, remainder proof and verification. Its larger uniqueness boxes contain the smaller ones. It covers the five listed point tests. The interval proof for all intermediate parameters uses the real-time checker.

## Review and dependencies

Separate AI reviewers inspected the energy argument, the point solver and the continuation. Independent rational arithmetic checked the ten scalar polynomial inequalities, the matching endpoint vectors, and inclusion of all nine point boxes counted by group. The full continuation also ran with undefined-behavior sanitization and identical output. Independent derivative diagnostics and tests against deliberately invalid data supplement these checks. They cannot replace review of the equations, remainder proofs or logic of the reductions.

The conclusion concerning the **least** failure uses the earlier [compactness and first-loss proof](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/witness-line/TRANSITION.md). Identification with the prior orbit uses its uniform contraction result and the new chart inclusion. To repeat those earlier checks as well, follow the [earlier instructions](https://github.com/bdolan02/reduced-prion-stability/blob/ef90c84d6d3ed4a24b3b17d0d1f2c80424bbd5c3/witness-line/VERIFICATION.md) using the same pinned source. The stability estimate in ENERGY.md and the periodic curve itself can be checked independently of the earlier chart construction.
