#!/bin/bash
#SBATCH --job-name=beagle
#SBATCH -o bash_results/beagle.out
#SBATCH -e bash_results/beagle.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=12:00:00

set -euo pipefail

module load java
module load bcftools

# Define directories
OUTDIR="bash_results"

mkdir -p "${OUTDIR}"

# Define input files
INPUT="${OUTDIR}/snps_afterLD_unrelated_no_singletons.vcf.gz"
BEAGLE="${BEAGLE_JAR:?Set BEAGLE_JAR to beagle.27Feb25.75f.jar}"

# Run Beagle
java -Xmx28g -jar "${BEAGLE}" \
  gt="${INPUT}" \
  out="${OUTDIR}/genotype_imputed" \
  nthreads="${SLURM_CPUS_PER_TASK}"

# Extract contig definitions from input VCF
bcftools view -h "${INPUT}" \
  | grep '^##contig=' > "${OUTDIR}/contigs.hdr"

# Restore contig definitions
bcftools annotate \
  -h "${OUTDIR}/contigs.hdr" \
  -Oz \
  -o "${OUTDIR}/genotype_imputed_with_contigs.vcf.gz" \
  "${OUTDIR}/genotype_imputed.vcf.gz"

# Index final VCF
bcftools index -t "${OUTDIR}/genotype_imputed_with_contigs.vcf.gz"
