#!/bin/bash
# The whole bundled answer key through the program itself, at every level of vector
# instructions this machine has (plain, popcnt, avx2, avx512): kinship and M against what
# popkin 1.3.23 returned, every bit. `selftest` does this for six cases; this is all of them.
#   validation/check_levels.sh path/to/popkin_fast
set -u
BIN=$1
ROOT=$(cd "$(dirname "$0")/../tests/key/cases" && pwd)
T=$(mktemp -d)
for level in plain popcnt avx2 avx512; do
  "$BIN" popkin -i "$ROOT/n33_m101_rom/in" -o "$T/probe" --simd $level --overwrite -q 2> /dev/null || { echo "$level: not on this machine"; continue; }
  ok=0; bad=0
  while read -r c; do
    d=$ROOT/$c
    [ -f "$d/kinship.f64" ] || continue
    opts=(--m-chunk "$(awk -F'\t' '$1 == "chunk" { print $2 }' "$d/case.tsv")")
    grep -q "^mor	1" "$d/case.tsv" && opts+=(--mean-of-ratios)
    [ -f "$d/labs.txt" ] && opts+=(-l "$d/labs.txt")
    [ -f "$d/subset.txt" ] && opts+=(-s "$d/subset.txt")
    "$BIN" popkin -i "$d/in" -o "$T/o" "${opts[@]}" --exact --f64 --no-grm --overwrite -q --simd $level -t 3 2> /dev/null
    if cmp -s "$T/o.kinship.f64" "$d/kinship.f64" && cmp -s "$T/o.M.f64" "$d/M.f64"; then ok=$((ok + 1)); else bad=$((bad + 1)); echo "$level: $c differs"; fi
  done < "$ROOT/CASES"
  echo "$level: $ok cases identical to popkin, $bad different"
done
rm -rf "$T"
