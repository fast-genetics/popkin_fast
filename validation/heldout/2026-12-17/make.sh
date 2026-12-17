#!/bin/bash
# Run in the pinned original environment with a clean working directory.
set -euo pipefail
export LC_ALL=C.UTF-8 OMP_NUM_THREADS=1 R_LIBS_USER=/nonexistent
export OPENBLAS_NUM_THREADS=1
python3 simulate.py --out sim1 --n 139 --k 4 --m 3037 --seed 619437 --missing .024 --ld .94 --duplicates .03 --founders 71
python3 simulate.py --out sim2 --n 251 --k 7 --m 4051 --seed 619438 --spectrum sequencing --related .4
Rscript reference.R repeat1 3
Rscript reference.R repeat2 3
diff -qr repeat1 repeat2
Rscript reference.R frozen 512
head -n "$(wc -l <repeat1/calls.tsv)" frozen/calls.tsv | cmp repeat1/calls.tsv -
for f in repeat1/{e,i}/*; do cmp "$f" "frozen/${f#repeat1/}"; done
# Enumerate the calls and commit to the exact bytes of all files.
(
  sed 's/ *$//' frozen/calls.tsv
  find frozen -type f | LC_ALL=C sort | xargs sha256sum
  sha256sum simulate.py reference.R make.sh wrapper.R plan.md run.py
) > manifest
sha256sum manifest
