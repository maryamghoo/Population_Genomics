#!/bin/bash -l
#SBATCH -J prepare_GO
#SBATCH -o /prepare_GO/logs/prepare_GO.out
#SBATCH -e /prepare_GO/logs/prepare_GO.err
#SBATCH -p normal
#SBATCH --cpus-per-task=1
#SBATCH -t 02:00:00

set -euo pipefail

# Define directories
DATA_DIR="bash_data"
OUTDIR="bash_results"

mkdir -p "${OUTDIR}"

# Define input files
ANNOTATION="${DATA_DIR}/fdr_outliers_annotated.fsj_multianno.txt"
GFF3="/path/to/genome_annotation.gff3"


# 1. Extract primary candidate genes

# For intronic SNPs, use the host gene.
# For intergenic SNPs, use the nearest of the two genes reported by ANNOVAR.

awk -F'\t' '
BEGIN { OFS="\t" }
NR == 1 { next }
{
    variant_type = $6
    genes_field = $7
    details_field = $8
    # Intronic SNP
    if (variant_type == "intronic") {
        if (genes_field != "" && genes_field != "." && genes_field != "NONE") {
            print genes_field
        }
    }
    # Intergenic SNP
    else if (variant_type == "intergenic") {
        n_genes = split(genes_field, genes, ";")
        split(details_field, details, ";")
        best_gene = ""
        best_distance = -1
        for (i = 1; i <= n_genes; i++) {
            gene = genes[i]
            detail = details[i]
            gsub(/^[[:space:]]+|[[:space:]]+$/, "", gene)
            gsub(/^dist=/, "", detail)
            distance = detail + 0
            if (gene != "" && gene != "." && gene != "NONE") {
                if (best_distance == -1 || distance < best_distance) {
                    best_gene = gene
                    best_distance = distance
                }
            }
        }
        if (best_gene != "") {
            print best_gene
        }
    }
}
' "${ANNOTATION}" | \
sort -u \
> "${OUTDIR}/candidate_genes.txt"


# 2. Save all genes associated with outlier SNPs

# Retain all genes reported by ANNOVAR, including the host gene
# for intronic SNPs and both flanking genes for intergenic SNPs.

awk -F'\t' '
NR > 1 {
    n = split($7, genes, ";")
    for (i = 1; i <= n; i++) {
        gene = genes[i]
        gsub(/^[[:space:]]+|[[:space:]]+$/, "", gene)
        if (gene != "" && gene != "." && gene != "NONE") {
            print gene
        }
    }
}
' "${ANNOTATION}" | \
sort -u \
> "${OUTDIR}/all_outlier_associated_genes.txt"


# 3. Extract background genes from genome annotation

awk -F'\t' '
$0 !~ /^#/ && $3 == "gene" {
    if (match($9, /ID=g[0-9]+/)) {
        gene = substr($9, RSTART + 3, RLENGTH - 3)
        print gene
    }
}
' "${GFF3}" | \
sort -u \
> "${OUTDIR}/all_genes.txt"


# 4. Create gene-to-GO mapping

perl -ne '
    next unless /GO:\d+/;

    my ($gene) = /(g\d+)/;
    next unless defined $gene;

    my @go_terms = /GO:\d+/g;

    for my $go (@go_terms) {
        print "$gene\t$go\n";
    }
' "${GFF3}" | \
sort -u \
> "${OUTDIR}/gene2go_map.txt"


# 5. Identify candidate genes missing from background

comm -23 \
  "${OUTDIR}/candidate_genes.txt" \
  "${OUTDIR}/all_genes.txt" \
  > "${OUTDIR}/candidate_genes_missing_from_background.txt"


# 6. Identify genes having GO annotations

cut -f1 "${OUTDIR}/gene2go_map.txt" | \
sort -u \
> "${OUTDIR}/genes_with_GO.txt"


# Candidate genes with GO annotations

comm -12 \
  "${OUTDIR}/candidate_genes.txt" \
  "${OUTDIR}/genes_with_GO.txt" \
  > "${OUTDIR}/candidate_genes_with_GO.txt"


# Candidate genes without GO annotations

comm -23 \
  "${OUTDIR}/candidate_genes.txt" \
  "${OUTDIR}/genes_with_GO.txt" \
  > "${OUTDIR}/candidate_genes_without_GO.txt"


# 7. Extract GO terms for candidate genes

awk '
NR == FNR {
    candidate[$1] = 1
    next
}
($1 in candidate) {
    print
}
' \
  "${OUTDIR}/candidate_genes.txt" \
  "${OUTDIR}/gene2go_map.txt" \
  > "${OUTDIR}/candidate_gene2go.txt"


# 8. Report basic counts

echo
echo "Primary candidate genes:"
wc -l "${OUTDIR}/candidate_genes.txt"

echo
echo "All genes associated with outlier SNPs:"
wc -l "${OUTDIR}/all_outlier_associated_genes.txt"

echo
echo "Background genes:"
wc -l "${OUTDIR}/all_genes.txt"

echo
echo "Gene-GO associations:"
wc -l "${OUTDIR}/gene2go_map.txt"

echo
echo "Primary candidate genes with GO terms:"
wc -l "${OUTDIR}/candidate_genes_with_GO.txt"

echo
echo "Primary candidate genes without GO terms:"
wc -l "${OUTDIR}/candidate_genes_without_GO.txt"

echo
echo "Candidate genes missing from background:"
wc -l "${OUTDIR}/candidate_genes_missing_from_background.txt"

echo
echo "Done."
