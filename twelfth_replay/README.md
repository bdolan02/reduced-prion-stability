# Independent interval checks for the one-twelfth theorem

[Main proof](../TWELFTH.md) · [Low-side lemma](../TWELFTH_LOW.md)

Separate OpenAI Codex research agents wrote the checks in this directory. They share the normalized equations, profiles and underlying inequalities with the primary proof. Their computations use other integral enclosures, partitions and comparisons. No human peer review or formal verification is implied.

| Region for $0<x<1$ | Program | Recorded output | Regions checked |
|---|---|---|---:|
| $0<y\le1$, $D\le x$ | [low_review.py](low_review.py) | [lower rows](low_review.txt) | 8,423 |
| $0<y\le1$, $D>x$ | [low_review.py](low_review.py) | [upper rows](low_review.txt) | 450,653 |
| $1\le t\le13/4$, $D>x$ | [replay_high.cpp](replay_high.cpp) | [finite bands](replay_high.txt) | 389,520 |
| $t\ge13/4$, $D>x$ | [replay_tail.py](replay_tail.py) | [tail](replay_tail.txt) | 802 |

The [low-side review](low_review.md) describes the coefficient comparison, integral bounds, and history estimates. The [high-side review](replay_high.md) explains the alternative comparison in the fraction of past mass and its two tests for admissible past states. Cases with $y\ge1$, $D\le x$ and cases with $x\ge1$ have direct mathematical proofs in [Section 1](../TWELFTH.md#1-equations-and-energy).

## Reproduction

Run in this directory with assertions enabled. The Python programs use the standard library. Clang needs C++17 and 128-bit integer support.

```sh
python3 -I -B low_review.py
python3 -I -B replay_tail.py
clang++ -std=c++17 -O3 -ftrapv -fsanitize=undefined -fsanitize-trap=undefined -Wall -Wextra replay_high.cpp -o /tmp/twelfth_replay_high
/tmp/twelfth_replay_high
```
