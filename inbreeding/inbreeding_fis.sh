# Estimate individual-level observed and expected homozygosity
# and the inbreeding coefficient (F) within each genetic cluster
# using autosomal biallelic SNPs after LD pruning
# including both related and unrelated individuals

vcftools \
  --vcf /path/to/snps_afterLD.vcf \
  --keep /path/to/<cluster_name>.samples.txt \
  --het \
  --out /path/to/output/<cluster_name>_f
  