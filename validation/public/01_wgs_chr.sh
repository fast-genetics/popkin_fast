#!/bin/bash
# One chromosome of the 1000 Genomes 30x phased panel (3,202 people) as a PLINK fileset with
# every biallelic variant, rare ones included: the data as a sequencing study has them.
#   01_wgs_chr.sh 22 OUT_DIR        (needs curl and plink2; about 1 GB for chromosome 22, 72 GB for all 22)
# Variants are named chr:position:ref:alt (long alleles cut at 50 letters); the few names that then occur twice are dropped.
set -euo pipefail
CHR=$1; OUT=$2
URL=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV
VCF=1kGP_high_coverage_Illumina.chr$CHR.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
mkdir -p "$OUT"; cd "$OUT"
# the server cuts long transfers now and then: continue where it stopped
if ! gzip -t "$VCF" 2> /dev/null; then
  for try in 1 2 3 4 5 6 7 8 9 10 11 12; do curl -sSfL -C - -o "$VCF" "$URL/$VCF" && break; sleep 20; done
  gzip -t "$VCF"
fi
plink2 --memory 6000 --threads 2 --vcf "$VCF" --max-alleles 2 --set-all-var-ids '@:#:$r:$a' --new-id-max-allele-len 50 truncate --rm-dup exclude-all --make-bed --out kg_wgs_chr$CHR
rm -f "$VCF" kg_wgs_chr$CHR.log
ls -la
