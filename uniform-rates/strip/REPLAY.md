# Reproducing the one-fourteenth calculation

The [main theorem](FOURTEENTH.md) needs the estimates in [the low branch](FOURTEENTH_LOW.md), [the correction](COST.md) and [the high branch](HIGH.md), plus the shared profile values at $t=1$. Python 3.9.6 with its standard library and Apple Clang 21.0.0 on a 64-bit platform were used. The C++ implementation needs 128-bit integer intermediates, enabled assertions, signed overflow traps and undefined behavior traps. The low-side Python process uses ctypes to load the local shared object. No package downloads or network requests are needed.

From this directory run

~~~sh
python3 -I -B verify.py
~~~

The driver copies only the six inputs to a fresh temporary directory, runs the two Python checks, compiles the C++ sources, runs the low and high checks and compares all four outputs byte for byte against the records. It also validates profile indices, row sums, branch totals and the tail. It deletes the temporary directory on exit. Expect minutes of quiet CPU time. [Rebuild log and SHA-256 digests](replay.txt)

To keep the build products, start in a new directory containing the six files listed below, then use

~~~sh
python3 -I -B join.py >join.txt
python3 -I -B cost.py high_rows.txt >cost.txt
clang++ -std=c++17 -O3 -ftrapv -fsanitize=undefined -fsanitize-trap=undefined -fPIC -shared low_mass14.cpp -o low_mass14.so
python3 -I -B low_fourteenth.py >low_fourteenth.txt
clang++ -std=c++17 -O3 -ftrapv -fsanitize=undefined -fsanitize-trap=undefined high14.cpp -o high14
./high14 <high_rows.txt >high14.txt
~~~

Every command must exit with status zero. From the original directory, run `python3 -I -B verify.py --compare /path/to/new-directory` to check the retained inputs and outputs. That switch only compares existing files.

| Check | Inputs | Expected output |
| --- | --- | --- |
| Profiles and common refinement | [join.py](join.py), [low_fourteenth.py](low_fourteenth.py), [high_rows.txt](high_rows.txt) | [192 closed cells and 138 pairs](join.txt) |
| Rising side with $D\le x$ | [cost.py](cost.py), [high_rows.txt](high_rows.txt) | [3,920 segments and 8,143 final rectangles](cost.txt) |
| $y\le1$ | [low_fourteenth.py](low_fourteenth.py), [low_mass14.cpp](low_mass14.cpp) | [120 profiles, 72,210 rectangles and 1,985,058 boxes](low_fourteenth.txt) |
| $y\ge1$, $D>x$ | [high14.cpp](high14.cpp), [high_rows.txt](high_rows.txt) | [136 profiles, 17,691,798 boxes and 683 tail boxes](high14.txt) |

An accepted subdivision leaf establishes one of the sufficient comparisons or excludes that part of the box. The numbers are partition counts. They have no probabilistic interpretation. The programs depend on the written inequalities, the compiler, Python and their arithmetic. They do not formalize the derivations in Lean or establish the unrestricted conjecture.

