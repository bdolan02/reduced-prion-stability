#!/bin/sh
set -eu
# Run from the passage directory. The optional argument is periodic-fold.
src=${1:-../../periodic-fold}
checks=$PWD/fold-inputs.sha256
(cd "$src" && shasum -a 256 -c "$checks")
work=$(mktemp -d "$PWD/.replay.XXXXXX")
trap 'rm -f "$work/passage" "$work/out" && rmdir "$work"' EXIT
"${CXX:-c++}" -O3 -Wall -Wextra -std=c++20 -isystem /opt/homebrew/include \
   -I"$src" -L/opt/homebrew/lib passage.cpp -lgmpxx -lgmp -o "$work/passage"
"$work/passage" < "$src/segments.txt" > "$work/out"
cmp "$work/out" passage.txt
tail -2 "$work/out"
