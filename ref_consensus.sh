VCF="cox3_consensus_fa/cox3.norm.vcf.gz"
REF="../Pf_Ref_Genbank/Pf_Ref.fna"
OUTDIR="cox3_consensus_fa"
mkdir -p "$OUTDIR"

while read samp; do
  echo "Processing $samp..."

  # BED mask for missing genotypes
  miss_bed="${OUTDIR}/${samp}.missing.bed"
  bcftools view -s "$samp" "$VCF" \
    | bcftools query -f '%CHROM\t%POS\t%POS\t[%GT]\n' \
    | awk -v OFS='\t' '$4=="./."{print $1,$2-1,$2}' > "$miss_bed"

  # Consensus sequence for this sample
  outfa="${OUTDIR}/${samp}.fa"
  samtools faidx "$REF" Pf3D7_MIT_v3:734-1483 | bcftools consensus -s "$samp" -m "$miss_bed" --haplotype 1 "$VCF" > "$outfa"
  
  # THEN modify the header in the created file
  sed -i '' "s/^>.*/>${samp}/" "$outfa"
  
done < samples.txt





