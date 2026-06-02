#!/usr/bin/env bash
set -euo pipefail

INPUT_DIR="0.30_missing_pfcob"
OUT_DIR="plink_ld_pfcob"
mkdir -p "$OUT_DIR"

for vcf in ${INPUT_DIR}/*.vcf.gz; do
  sample=$(basename "$vcf" _0.30.vcf.gz)
  echo ">> Processing $sample"

  plink \
    --vcf "$vcf" --double-id --allow-extra-chr --r2 gz --ld-window-kb 50 --ld-window 99999 --ld-window-r2 0 --out "$OUT_DIR/${sample}"
done




plink --vcf ../0.30_missing_pfcox3/pfcox3_Lagos_0.30.vcf.gz --double-id --allow-extra-chr --r2 gz --ld-window-kb 50 --ld-window 99999 --ld-window-r2 0 --out pfcox3_Lagos