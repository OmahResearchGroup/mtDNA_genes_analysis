# #!/bin/bash

# # Parameters
# GENE="pfcox1"
# FILTER=0.50    # bcftools expects decimal (50% = 0.50)
# INPUT_DIR="vcf_per_state"
# OUTPUT_DIR="${FILTER}_missing_${GENE}"
# mkdir -p "$OUTPUT_DIR"

# # Loop over all state-specific VCFs
# for vcf in "$INPUT_DIR"/Nig_${GENE}_*_present.vcf.gz; do
#     # Extract state name from filename
#     fname=$(basename "$vcf")
#     state=$(echo "$fname" | sed -E "s/Nig_${GENE}_(.*)_present\.vcf\.gz/\1/")

#     echo "Processing state: $state"

#     # 1. Index the VCF if not already indexed
#     if [ ! -f "$vcf.tbi" ]; then
#         tabix -p vcf "$vcf"
#     fi

#     # 2. Filter sites with > FILTER missingness
#     filtered="$OUTPUT_DIR/${GENE}_${state}_${FILTER}.vcf.gz"
#     bcftools view -e "F_MISSING > ${FILTER}" "$vcf" -Oz -o "$filtered"
#     tabix -p vcf "$filtered"

#     # 3. Compute Tajima's D for whole region
#     vcftools --gzvcf "$filtered" --TajimaD 100000000 --out "$OUTPUT_DIR/${GENE}_${state}_tajima"

#     echo "Done: $state"
# done



#!/bin/bash

# Parameters
GENE="pfcox3"
FILTER=0.30   
INPUT_DIR="vcf_per_state"
OUTPUT_DIR="${FILTER}_missing_${GENE}"
COMBINED_FILE="${OUTPUT_DIR}/combined_tajimaD.txt"

mkdir -p "$OUTPUT_DIR"

# Header for combined file
echo -e "State\tN_SNPS\tTajimaD" > "$COMBINED_FILE"

# Loop over all state-specific VCFs
for vcf in "$INPUT_DIR"/Nig_${GENE}_*_present.vcf.gz; do
    # Extract state name
    fname=$(basename "$vcf")
    state=$(echo "$fname" | sed -E "s/Nig_${GENE}_(.*)_present\.vcf\.gz/\1/")

    echo "Processing state: $state"

    # 1. Index if missing
    if [ ! -f "$vcf.tbi" ]; then
        tabix -p vcf "$vcf"
    fi

    # 2. Filter
    filtered="$OUTPUT_DIR/${GENE}_${state}_${FILTER}.vcf.gz"
    bcftools view -e "F_MISSING > ${FILTER}" "$vcf" -Oz -o "$filtered"
    tabix -p vcf "$filtered"

    # 3. Tajima's D
    tajima_out="$OUTPUT_DIR/${GENE}_${state}_tajima"
    vcftools --gzvcf "$filtered" --TajimaD 100000000 --out "$tajima_out"

    # 4. Extract last line (skips header) if file exists
    if [ -f "${tajima_out}.Tajima.D" ]; then
        last_line=$(tail -n 1 "${tajima_out}.Tajima.D" | awk '{print $3"\t"$4}')
        if [ -n "$last_line" ]; then
            echo -e "${state}\t${last_line}" >> "$COMBINED_FILE"
        else
            echo -e "${state}\tNA\tNA" >> "$COMBINED_FILE"
        fi
    else
        echo -e "${state}\tNA\tNA" >> "$COMBINED_FILE"
    fi

    echo "Done: $state"
done

echo "✅ Combined Tajima's D table saved to: $COMBINED_FILE"
