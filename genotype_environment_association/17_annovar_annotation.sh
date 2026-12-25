#!/bin/bash -l
#SBATCH -J annovar_annotation
#SBATCH -o bash_results/annovar_annotation.out
#SBATCH -e bash_results/annovar_annotation.err
#SBATCH -p normal
#SBATCH --cpus-per-task=1
#SBATCH -t 24:00:00

set -euo pipefail


# Define directories
OUTDIR="bash_results"

mkdir -p "${OUTDIR}"

# Define input files
OUTLIERS="r_results/RDA_candidate_SNPs_for_annotation.txt"
VCF="${OUTDIR}/genotype_imputed_final_samples.vcf.gz"
CHR_MAP="../selection/02_annotation/bash_data/gff3_ref_map.txt"

GFF3="${GFF3_FILE:?Set GFF3_FILE to the original genome annotation}"
REFERENCE_FASTA="${REFERENCE_FASTA:?Set REFERENCE_FASTA to Acoe_1.0_genomic.fna}"

# Define software and ANNOVAR database
ANNOVAR="${ANNOVAR_DIR:?Set ANNOVAR_DIR to the ANNOVAR directory}"
GFF3_TO_GENEPRED="${ANNOVAR}/gff3ToGenePred"
HUMANDB="${ANNOVAR}/humandb"

BUILD="fsj"

# 1. Convert RDA candidate SNPs to ANNOVAR input format
# Recover REF and ALT from the imputed VCF, not from the BIM allele order.
bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\n' "${VCF}" | \
awk 'BEGIN{FS=OFS="\t"}
     NR==FNR {chr[$1]=$2; pos[$1]=$3; a1[$1]=$5; a2[$1]=$6; next}
     $3 in chr {
       if ($1 != chr[$3] || $2 != pos[$3] ||
           !(($4==a1[$3] && $5==a2[$3]) || ($4==a2[$3] && $5==a1[$3]))) {
         print "Candidate SNP does not match VCF:", $3 > "/dev/stderr"
         bad=1; next
       }
       print $1,$2,$2,$4,$5
       found[$3]=1
     }
     END {
       for (id in chr) if (!(id in found)) {print "Missing candidate SNP:",id > "/dev/stderr"; bad=1}
       if (bad) exit 1
     }' "${OUTLIERS}" - > "${OUTDIR}/fdr_outliers.avinput"

# 2. Prepare GFF3 annotation for ANNOVAR
#
# If chromosome/scaffold names in the GFF3 differ from those in the
# reference genome, rename them using CHR_MAP.
# Also retain only the first Name= value when multiple names occur.

awk 'BEGIN{FS=OFS="\t"}
     NR==FNR {map[$1]=$2; next}
     /^#/ {print; next}
     {if ($1 in map) $1=map[$1]; print}' \
  "${CHR_MAP}" \
  "${GFF3}" | \
awk 'BEGIN{FS=OFS="\t"}
     /^#/ {print; next}
     {
       if (match($9, /Name=[^;,]+,[^;]+/)) {
         name=substr($9,RSTART,RLENGTH)
         first=name
         sub(/,.*/, "", first)
         $9=substr($9,1,RSTART-1) first substr($9,RSTART+RLENGTH)
       }
       print
     }' \
  > "${OUTDIR}/${BUILD}_annovar_ready.gff3"

# 3. Convert GFF3 to refGene format
"${GFF3_TO_GENEPRED}" \
  "${OUTDIR}/${BUILD}_annovar_ready.gff3" \
  /dev/stdout | \
tr -d '\r' \
  > "${HUMANDB}/${BUILD}_refGene.txt"

# 4. Prepare reference FASTA headers
sed '/^>/ s/ .*$//' \
  "${REFERENCE_FASTA}" \
  > "${OUTDIR}/${BUILD}_reference_short_headers.fna"

# 5. Generate transcript sequences
"${ANNOVAR}/retrieve_seq_from_fasta.pl" \
  -format refGene \
  -seqfile "${OUTDIR}/${BUILD}_reference_short_headers.fna" \
  -out "${HUMANDB}/${BUILD}_refGeneMrna.fa" \
  "${HUMANDB}/${BUILD}_refGene.txt"

# 6. Annotate RDA candidate SNPs
"${ANNOVAR}/table_annovar.pl" \
  "${OUTDIR}/fdr_outliers.avinput" \
  "${HUMANDB}" \
  -buildver "${BUILD}" \
  -out "${OUTDIR}/fdr_outliers_annotated" \
  -remove \
  -protocol refGene \
  -operation g \
  -nastring .
