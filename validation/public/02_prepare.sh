#!/bin/bash
# The filesets and label files of the public campaign, from the per-chromosome filesets of
# 1000 Genomes 30x (3,202 people) and its sample table.
#   02_prepare.sh COMMON_PREFIX WGS_PREFIX SAMPLES_TABLE WORK_DIR
# COMMON_PREFIX: <prefix><chr>.bed/.bim/.fam with the variants of frequency 0.5% and more
#                (plink2 --maf 0.005 of the panel);
# WGS_PREFIX:    <prefix><chr>.* with every biallelic variant (01_wgs_chr.sh).
# Makes in WORK_DIR: labels (population and superpopulation) for every fileset; chromosome 22
# of both sets cut to each of the five superpopulations (plink2 --keep), as a study of one
# continent has it: most rare variants are then fixed; and, with GENOME=1, the 22 chromosomes
# of the common set as one fileset.
set -euo pipefail
COMMON=$1; WGS=$2; TABLE=$3; W=$4
HERE=$(cd "$(dirname "$0")" && pwd)
PY=${PYTHON:-python3}
mkdir -p "$W"
for c in 20 21 22; do
  for e in bed bim fam; do cp "$COMMON$c.$e" "$W/common$c.$e"; done
  $PY "$HERE/labels.py" "$W/common$c" "$TABLE" "$W/common$c"
done
for e in bed bim fam; do cp "${WGS}22.$e" "$W/wgs22.$e"; done
$PY "$HERE/labels.py" "$W/wgs22" "$TABLE" "$W/wgs22"
for s in AFR AMR EAS EUR SAS; do
  awk -v s=$s 'NR > 1 && $7 == s { print $2 }' "$TABLE" > "$W/keep_$s.txt"
  for set in common22 wgs22; do
    plink2 --memory 4000 --threads 1 --bfile "$W/$set" --keep "$W/keep_$s.txt" --make-bed --out "$W/${set}_$s" > /dev/null
    $PY "$HERE/labels.py" "$W/${set}_$s" "$TABLE" "$W/${set}_$s"
  done
done
if [ -n "${GENOME:-}" ]; then
  $PY "$HERE/merge_chr.py" "$COMMON" "$W/common_genome"
  $PY "$HERE/labels.py" "$W/common_genome" "$TABLE" "$W/common_genome"
fi
ls -la "$W" | head -80
