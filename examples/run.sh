#!/bin/bash
# The example: kinship, inbreeding, FST and pairwise FST of the 159 individuals of
# hgdp_subset, and a comparison with what popkin 1.3.23 gave (examples/expected).
#   examples/run.sh [path of popkin_fast] [output directory]
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
BIN=${1:-popkin_fast}; OUT=${2:-$(mktemp -d)}
D=$HERE/hgdp_subset
"$BIN" popkin -i "$D" -o "$OUT/hgdp_subset" -l "$D.labs.txt" --f64 --exact --overwrite
K=$OUT/hgdp_subset.kinship.f64
"$BIN" inbr -k "$K" -o "$OUT/inbr.f64"
"$BIN" pwfst -k "$K" -o "$OUT/pwfst.f64"
echo "FST, individuals weighted so that every region counts the same: $("$BIN" fst -k "$K" -l "$D.labs.txt")"
echo "FST, every individual the same weight: $("$BIN" fst -k "$K")"
for f in kinship inbr pwfst; do
  g=$OUT/$f.f64; [ $f = kinship ] && g=$K
  cmp "$g" "$HERE/expected/$f.f64" && echo "$f: identical to popkin's"
done
for e in grm.bin grm.N.bin grm.id; do cmp "$OUT/hgdp_subset.$e" "$HERE/expected/hgdp_subset.$e" && echo "$e: identical to genio::write_grm's"; done
echo "the first inbreeding coefficients:"; "$BIN" show "$OUT/inbr.f64" | head -3
