#!/bin/sh
# From first-loss/, run sh replay.sh. No network access.
set -eu
export LC_ALL=C
work=$(mktemp -d "$PWD/.verify.XXXXXX")
trap 'rm -f "$work/cover" "$work/cover.txt" "$work/bounds.txt" "$work/trap.txt" && rmdir "$work"' EXIT
for part in bounds trap; do
    python3 -I -B "$part.py" > "$work/$part.txt"
    cmp "$work/$part.txt" "$part.txt"
    printf '%s\n' "$part agreed"
done
"${CXX:-c++}" -std=c++20 -O3 -Wall -Wextra -ffp-contract=off cover.cpp -o "$work/cover"
"$work/cover" > "$work/cover.txt"
cat "$work/cover.txt"
cmp cover.txt "$work/cover.txt"
printf '%s\n' 'cover agreed'
(cd passage && sh replay.sh)
printf '%s\n' 'passage agreed'
