#!/bin/bash
# The simulated cohorts of a list (cohorts.tsv or cohorts_large.tsv) into a directory.
#   make_cohorts.sh COHORTS.tsv OUT_DIR
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); PY=${PYTHON:-python3}
mkdir -p "$2"
grep -v "^#" "$1" | tail -n +2 | while IFS=$'\t' read -r name n m spectrum missing; do
  [ -s "$2/$name.sim.txt" ] || $PY "$HERE/simulate.py" --n "$n" --m "$m" --spectrum "$spectrum" --missing "$missing" --out "$2/$name" | tail -1
done
