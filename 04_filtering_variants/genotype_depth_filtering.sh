#!/bin/bash -l
#SBATCH -J genotypeDepthFiltering
#SBATCH -o /variant_filtering_results/logs/genotype_depth_filtering.out
#SBATCH -e /variant_filtering_results/logs/genotype_depth_filtering.err
#SBATCH -p normal
#SBATCH --cpus-per-task=4
#SBATCH -t 48:00:00

cd /path/to/output_directory

# Set individual genotypes with DP < 3 to missing
/path/to/bcftools +setGT \
passedvariants.vcf \
-Oz \
-o passedvariants_depth_filtered.vcf.gz \
-- \
-t q \
-n . \
-i 'FMT/DP<3'

# Index the output VCF
/path/to/bcftools index \
--threads 4 \
passedvariants_depth_filtered.vcf.gz

# Generate stats
/path/to/bcftools stats \
passedvariants_depth_filtered.vcf.gz \
> passedvariants_depth_filtered.stats
