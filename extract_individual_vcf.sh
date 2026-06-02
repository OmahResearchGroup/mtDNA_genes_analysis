#!/bin/bash

GENES=("Nig_pfcox1" "Nig_pfcox3" "Nig_pfcob")
VCF_DIR="vcfs"
OUT_DIR="vcf_per_state"
SAMPLE_DIR="per_state_metadata"

mkdir -p $OUT_DIR

for gene in "${GENES[@]}"; do
    for samplefile in $SAMPLE_DIR/*present.txt; do
        filename=$(basename "$samplefile" .txt)
        state=${filename#present_}
        
        # Subset VCF for the gene and state
        bcftools view -S $samplefile $VCF_DIR/${gene}.vcf.gz --force-samples -Oz -o vcf_per_state/${gene}_${state}.vcf.gz
        bcftools index vcf_per_state/${gene}_${state}.vcf.gz
    done
done
