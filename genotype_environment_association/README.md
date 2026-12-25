# Genotype–Environment Association Analysis Pipeline

## Overview
This workflow performs genotype–environment association (GEA) analysis using partial redundancy analysis (RDA) to identify SNPs associated with environmental variables across the six genetic clusters.

The analysis uses autosomal biallelic SNPs after LD pruning from unrelated individuals. The final environmental predictors are fire frequency over 1994–2020 and infection incidence. The first five genetic principal components and geographic coordinates are included as conditioning variables to account for population structure and geography.

The pipeline includes:

- Environmental data preparation and matching of genetic principal components
- Removal of contigs containing only one SNP
- Genotype imputation using Beagle v5.5
- Retention of individuals with complete environmental data
- Conversion of genotypes to allele counts and removal of SNPs with zero genotype variance
- Variance partitioning
- Partial RDA and permutation tests
- Identification and annotation of candidate SNPs
- Nonsynonymous SNP allele-frequency analysis across genetic clusters
- Gene Ontology (GO) enrichment analysis

### Directory Structure

The following is the directory structure. Scripts are numbered according to the analysis steps. The data and results are shared among scripts; intermediate files are not copied into separate analysis folders.

```
genotype_environment_association/
│
├── bash_data/
│   ├── snps_afterLD_unrelated.vcf.gz
│   ├── snps_afterLD_unrelated.vcf.gz.csi
│   └── sample_lists/
│       ├── archbold.txt
│       ├── cbc.txt
│       ├── merritt.txt
│       ├── ocala.txt
│       ├── sbc.txt
│       └── sl.txt
│
├── r_data/
│   └── env.csv
│
├── bash_results/
│   ├── singleton_contigs.txt
│   ├── snps_afterLD_unrelated.stats
│   ├── snps_afterLD_unrelated_no_singletons.vcf.gz
│   ├── snps_afterLD_unrelated_no_singletons.vcf.gz.csi
│   ├── snps_afterLD_unrelated_no_singletons.stats
│   ├── contigs.hdr
│   ├── genotype_imputed.vcf.gz
│   ├── genotype_imputed_with_contigs.vcf.gz
│   ├── genotype_imputed_with_contigs.vcf.gz.tbi
│   ├── final_samples_gea.txt
│   ├── genotype_imputed_final_samples.vcf.gz
│   ├── genotype_imputed_final_samples.vcf.gz.tbi
│   ├── genotype_imputed_final_samples.stats
│   ├── imputed_genotypes.bed
│   ├── imputed_genotypes.bim
│   ├── imputed_genotypes.fam
│   ├── genotype_matrix.raw
│   ├── genotype_snps.raw
│   ├── monomorphic_snps.txt
│   ├── genotype_snps_variable.raw
│   ├── fdr_outliers.avinput
│   ├── fsj_annovar_ready.gff3
│   ├── fsj_reference_short_headers.fna
│   ├── fdr_outliers_annotated.fsj_multianno.txt
│   ├── nonsynonymous_snps.txt
│   ├── nonsynonymous_snps.vcf.gz
│   ├── nonsynonymous_snps.vcf.gz.csi
│   ├── all_pop_freq.txt
│   ├── frequencies/
│   │   └── {archbold,cbc,merritt,ocala,sbc,sl}_freq.frq
│   ├── all_genes.txt
│   ├── candidate_genes.txt
│   ├── candidate_genes_missing_from_background.txt
│   └── gene2go_map.txt
│
├── r_results/
│   ├── env_rda.csv
│   ├── variance_partition.rds
│   ├── var_part.out
│   ├── var_part.err
│   ├── partial_rda_environment.rds
│   ├── partial_rda_environment_summary.txt
│   ├── partial_rda_R2.txt
│   ├── partial_rda_permutation_99.rds
│   ├── partial_rda_permutation_99.txt
│   ├── partial_rda_axes_50.rds
│   ├── partial_rda_axes_50.txt
│   ├── partial_rda_environmental_variables_50.rds
│   ├── partial_rda_environmental_variables_50.txt
│   ├── RDA_candidate_SNP_IDs.txt
│   ├── RDA_candidate_SNPs_with_coordinates.tsv
│   ├── RDA_candidate_SNPs_for_annotation.txt
│   ├── RDA_SNP_biplot_candidates.png
│   ├── partial_rda_biplot_clusters.png
│   ├── candidate_genes_table.csv
│   ├── gene_snp_frequencies.csv
│   ├── gene_cluster_distribution.csv
│   ├── gene_frequency_plot.{png,pdf,svg}
│   ├── GO_enrichment_all_results.csv
│   ├── GO_enrichment_raw_p05.csv
│   ├── GO_enrichment_FDR05.csv
│   └── GO_enrichment.{png,pdf,svg}
│
├── 01_env.R
├── 04_beagle.sh
├── 13_var_part.R
├── 13_var_part_R.sh
├── 14_partial_rda.R
├── 14_partial_rda_R.sh
├── 15_rda_tests.R
├── 15_rda_tests_R.sh
├── 16_postRDA.R
├── 17_annovar_annotation.sh
├── 18_nonsynonymous_snp_frequencies.sh
├── 18_nonsynonymous_snp_analysis.R
├── 19_prepare_go_enrichment.sh
├── 20_go_enrichment.R
└── README.md
```

Braces represent separate files for each listed cluster or extension. Steps without separate scripts are documented in the commands below. This structure includes local intermediate results; large files need not be uploaded to GitHub.

The following shared inputs are retained at their existing locations, rather than duplicated:

- `all_regions.eigenvectors.csv` from the PCA workflow.
- `gff3_ref_map.txt` from `../selection/02_annotation/bash_data/`.
- Reference genome FASTA: `Acoe_1.0_genomic.fna`.
- Original genome annotation: `Merged_Annotation_FSJgenome_July2024_FINAL.braker.interpro.gff3`.

Set the external file paths as described below. If the input VCF or sample lists already exist elsewhere in the repository or local data directory, update the relevant input paths to reuse those files without copying them.

### Software and R Packages

The workflow requires:

- BCFtools
- Beagle v5.5 (Java)
- PLINK v1.9
- VCFtools
- ANNOVAR and `gff3ToGenePred`
- R and the following packages:
  - `vegan` (v2.7-3 for the original RDA analysis)
  - `data.table`
  - `dplyr`
  - `tidyr`
  - `readr`
  - `stringr`
  - `ggplot2`
  - `topGO`
  - `GO.db`

Install Beagle and ANNOVAR separately. R packages must be installed before running the R scripts.

### Usage

Run commands from the `genotype_environment_association/` folder.

```bash
mkdir -p bash_data bash_results r_data r_results
```

Set the following environment variables to the locations of your existing files and software before running the corresponding steps:

```bash
export PCA_FILE="/path/to/all_regions.eigenvectors.csv"
export BEAGLE_JAR="/path/to/beagle.27Feb25.75f.jar"
export ANNOVAR_DIR="/path/to/annovar"
export GFF3_FILE="/path/to/Merged_Annotation_FSJgenome_July2024_FINAL.braker.interpro.gff3"
export REFERENCE_FASTA="/path/to/Acoe_1.0_genomic.fna"
```

Replace these five example paths with the actual paths on your machine. The scripts expect `gff3ToGenePred` in the ANNOVAR directory and the ANNOVAR database in its `humandb/` subdirectory. The existing chromosome mapping file is read from `../selection/02_annotation/bash_data/gff3_ref_map.txt`.

For SLURM jobs, use the supplied `13_var_part_R.sh`, `14_partial_rda_R.sh`, and `15_rda_tests_R.sh` wrappers from the main GEA folder, after creating the results directories. The wrappers retain the original `normal` partition, resource requests, `anaconda3/2024.02-1` module, and `rda_env` Conda environment; adjust these only if your HPC configuration differs. For a local installation, use the Rscript commands below. The full variance partitioning and RDA analyses require adequate memory.

The scripts use the same analysis methods, environmental variables, thresholds, and plot settings as the supplied scripts. Historical results may differ when the imputation is rerun, or when allele assignment or GO mapping is corrected. Retain original results separately before rerunning.

## 1. Environmental Data Preparation

### Purpose
Prepare the environmental dataset and match individuals to their genetic principal components. The script examines missing values, variation within genetic clusters, and correlations among environmental variables.

See: `01_env.R`

### Expected Input

- `r_data/env.csv`
- `all_regions.eigenvectors.csv` from the PCA workflow.

### Output

`env_rda.csv` contains sample IDs, genetic cluster, geographic coordinates, infection incidence, fire frequency, and PC01–PC05.

saved in: `r_results/`.

The environmental dataset initially contains 131 individuals. Ten individuals with missing environmental information are excluded, leaving 121 individuals.

### Usage

```bash
Rscript 01_env.R
```

## 2–3. Identification and Removal of Single-SNP Contigs

### Purpose
Remove contigs containing only one SNP prior to genotype imputation.

### Expected Input

- `snps_afterLD_unrelated.vcf.gz` and its index.

The input VCF contains 1,494,311 LD-pruned SNPs and 140 unrelated individuals. Use the **after-LD** dataset, not the before-LD dataset in the earlier notes.

### Usage

```bash
bcftools stats bash_data/snps_afterLD_unrelated.vcf.gz \
  > bash_results/snps_afterLD_unrelated.stats

bcftools index -s bash_data/snps_afterLD_unrelated.vcf.gz \
  | awk 'BEGIN{OFS="\t"} $3==1 {print $1,1,$2}' \
  > bash_results/singleton_contigs.txt

bcftools view -T ^bash_results/singleton_contigs.txt \
  -Oz -o bash_results/snps_afterLD_unrelated_no_singletons.vcf.gz \
  bash_data/snps_afterLD_unrelated.vcf.gz

bcftools index bash_results/snps_afterLD_unrelated_no_singletons.vcf.gz

bcftools stats bash_results/snps_afterLD_unrelated_no_singletons.vcf.gz \
  > bash_results/snps_afterLD_unrelated_no_singletons.stats
```

### Output

`singleton_contigs.txt` contains genomic intervals for contigs containing only one SNP.  
`snps_afterLD_unrelated_no_singletons.vcf.gz` contains 1,494,289 SNPs after exclusion of 22 single-SNP contigs.  
The VCF index and statistics are also generated.

saved in: `bash_results/`.

## 4. Genotype Imputation and Contig Header Restoration

### Purpose
Impute missing genotype calls using Beagle and restore the contig definitions in the imputed VCF header.

See: `04_beagle.sh`

### Expected Input

- `bash_results/snps_afterLD_unrelated_no_singletons.vcf.gz`
- Beagle v5.5 JAR file: `beagle.27Feb25.75f.jar`

### Output

`genotype_imputed.vcf.gz` contains the imputed genotypes.  
`contigs.hdr` contains the original contig header definitions.  
`genotype_imputed_with_contigs.vcf.gz` contains the imputed genotypes with restored contig definitions, with its VCF index.

saved in: `bash_results/`.

### Usage

Update the Beagle JAR path, memory and thread settings in the script according to the available computing resources.

```bash
sbatch 04_beagle.sh
```

The script also extracts and restores contig definitions and indexes the final VCF. Inspect the header if needed:

```bash
bcftools view -h bash_results/genotype_imputed_with_contigs.vcf.gz
```

## 5–6. Preparation of Final Sample List and Retention of Individuals

### Purpose
Retain only individuals present in the final environmental dataset.

### Expected Input

- `r_results/env_rda.csv`
- `bash_results/genotype_imputed_with_contigs.vcf.gz`

### Usage

```bash
Rscript -e 'x <- read.csv("r_results/env_rda.csv"); stopifnot(!anyDuplicated(x$IID)); writeLines(as.character(x$IID), "bash_results/final_samples_gea.txt")'

bcftools view -S bash_results/final_samples_gea.txt \
  -Oz -o bash_results/genotype_imputed_final_samples.vcf.gz \
  bash_results/genotype_imputed_with_contigs.vcf.gz

bcftools index -t bash_results/genotype_imputed_final_samples.vcf.gz

bcftools stats bash_results/genotype_imputed_final_samples.vcf.gz \
  > bash_results/genotype_imputed_final_samples.stats
```

### Output

`final_samples_gea.txt` contains the IDs of the 121 individuals.  
`genotype_imputed_final_samples.vcf.gz` contains 121 individuals and 1,494,289 SNPs.  
The VCF index and statistics are also generated.

saved in: `bash_results/`.

## 7–12. Genotype Matrix Preparation and Validation

### Purpose
Convert the imputed genotype data to allele counts (0, 1, or 2), verify individual order, extract SNP columns, and remove SNPs with no genotype variation.

### Expected Input

- `bash_results/genotype_imputed_final_samples.vcf.gz`
- `r_results/env_rda.csv`
- `bash_results/final_samples_gea.txt`

### Usage

**Prepare PLINK binary files and allele-count matrix**

```bash
plink --vcf bash_results/genotype_imputed_final_samples.vcf.gz \
  --allow-extra-chr --double-id --make-bed \
  --out bash_results/imputed_genotypes

plink --vcf bash_results/genotype_imputed_final_samples.vcf.gz \
  --allow-extra-chr --double-id --recode A \
  --out bash_results/genotype_matrix
```

The BED, BIM and FAM files belong to the same PLINK dataset. The BIM file is used later to match candidate SNPs to their genomic positions.

**Verify individual IDs and order**

```bash
awk 'NR>1 {print $2}' bash_results/genotype_matrix.raw

diff -u bash_results/final_samples_gea.txt \
  <(awk 'NR>1 {print $2}' bash_results/genotype_matrix.raw)
```

The comparison should produce no differences. Do not proceed if the sample IDs or order differ: align the VCF or environmental data explicitly first.

**Extract SNP columns**

```bash
awk 'BEGIN{OFS="\t"} {for(i=7;i<=NF;i++) printf "%s%s",$i,(i==NF?ORS:OFS)}' \
  bash_results/genotype_matrix.raw > bash_results/genotype_snps.raw
```

**Validate genotype values**

```bash
awk 'NR>1 {
  for(i=1;i<=NF;i++){
    if($i=="NA" || $i=="." || $i=="-9") missing++
    else if($i!="0" && $i!="1" && $i!="2") bad++
    else {if(!seen || $i+0<min) min=$i+0; if(!seen || $i+0>max) max=$i+0; seen=1}
  }
}
END {print "Missing genotypes:",missing+0; print "Unexpected values:",bad+0; print "Min:",min,"Max:",max}' \
  bash_results/genotype_snps.raw

head -1 bash_results/genotype_snps.raw | tr '\t' '\n' | sort | uniq -d | wc -l
```

Expected: zero missing genotypes, zero unexpected values, minimum 0, maximum 2, and zero duplicate SNP names.

**Identify SNPs with no genotype variation**

```bash
awk 'NR==1 {for(i=1;i<=NF;i++) snp[i]=$i; n=NF; next}
{
  for(i=1;i<=NF;i++){
    if($i=="NA" || $i=="." || $i=="-9") continue
    if(!seen[i]){first[i]=$i; seen[i]=1}
    else if($i!=first[i]) variable[i]=1
  }
}
END {for(i=1;i<=n;i++) if(seen[i] && !variable[i]) print snp[i],first[i]}' \
  bash_results/genotype_snps.raw > bash_results/monomorphic_snps.txt
```

**Remove SNPs with no genotype variation**

```bash
awk 'BEGIN{OFS="\t"}
FILENAME==ARGV[1] {remove[$1]=1; next}
FNR==1 {for(i=1;i<=NF;i++) if(!($i in remove)) keep[i]=1}
{first=1; for(i=1;i<=NF;i++) if(keep[i]){if(!first) printf OFS; printf "%s",$i; first=0} printf "\n"}' \
  bash_results/monomorphic_snps.txt bash_results/genotype_snps.raw \
  > bash_results/genotype_snps_variable.raw

head -1 bash_results/genotype_snps.raw | awk '{print "Before:", NF}'
head -1 bash_results/genotype_snps_variable.raw | awk '{print "After:", NF}'
```

### Output

`imputed_genotypes.bed`, `imputed_genotypes.bim`, and `imputed_genotypes.fam` contain the PLINK binary dataset.  
`genotype_matrix.raw` contains sample metadata and allele counts.  
`genotype_snps.raw` contains only SNP columns.  
`monomorphic_snps.txt` contains the 25 SNP columns with zero genotype variance (including one all-heterozygous column).  
`genotype_snps_variable.raw` contains 121 individuals and 1,494,264 variable SNPs.

saved in: `bash_results/`.

## 13. Variance Partitioning

### Purpose
Quantify the contributions of environmental variables, genetic population structure, and geographic variation to genome-wide genotype variation using adjusted R-squared and variance partitioning.

See: `13_var_part.R`

### Expected Input

- `bash_results/genotype_snps_variable.raw`
- `r_results/env_rda.csv`

### Output

`variance_partition.rds` contains the variance partitioning result.  
`var_part.out` contains the printed variance partitioning summary.

saved in: `r_results/`.

### Usage

```bash
Rscript 13_var_part.R > r_results/var_part.out 2> r_results/var_part.err
```

## 14–15. Partial RDA and Permutation Tests

### Purpose
Perform partial RDA using fire frequency and infection incidence as environmental predictors while conditioning on PC01–PC05, latitude and longitude.

Continuous predictors and conditioning variables are standardized. The genotype matrix is not scaled to unit variance.

See:  
`14_partial_rda.R`  
`15_rda_tests.R`

### Expected Input

- `bash_results/genotype_snps_variable.raw`
- `r_results/env_rda.csv`

The axis and marginal permutation tests reuse the saved partial RDA model.

### Output

`partial_rda_environment.rds` contains the fitted model.  
`partial_rda_environment_summary.txt` contains the model summary.  
`partial_rda_R2.txt` contains R-squared and adjusted R-squared.  
`partial_rda_permutation_99.rds` and `partial_rda_permutation_99.txt` contain the overall permutation test.  
`partial_rda_axes_50.rds` and `partial_rda_axes_50.txt` contain the constrained-axis permutation test.  
`partial_rda_environmental_variables_50.rds` and `partial_rda_environmental_variables_50.txt` contain marginal environmental-variable permutation tests.

saved in: `r_results/`.

### Usage

The final analysis uses 99 permutations for the overall model and 50 permutations for the axis and marginal tests. The script uses the original permutation seed of 12345.

```bash
Rscript 14_partial_rda.R
Rscript 15_rda_tests.R
```

The historical results identified RDA1 as significant (p = 0.01961) and RDA2 as nonsignificant (p = 0.54902). The unique adjusted R-squared for environmental variables was approximately 0.00161.

## 16. Post-RDA Analysis

### Purpose
Calculate Pearson correlations between RDA axes and environmental variables, identify candidate SNPs based on loadings beyond ±3 standard deviations from the mean on significant constrained axes, and prepare SNP coordinates for annotation.

See: `16_postRDA.R`

### Expected Input

- `r_results/partial_rda_environment.rds`
- `r_results/partial_rda_axes_50.rds`
- `r_results/partial_rda_environmental_variables_50.rds`
- `r_results/partial_rda_permutation_99.rds`
- `r_results/env_rda.csv`
- `bash_results/imputed_genotypes.bim`

### Output

`RDA_candidate_SNP_IDs.txt` contains original SNP IDs without allele suffixes.  
`RDA_candidate_SNPs_with_coordinates.tsv` contains SNP IDs, coordinates, alleles, RDA axes and loadings.  
`RDA_candidate_SNPs_for_annotation.txt` contains SNP IDs, genomic coordinates and alleles for annotation.  
`RDA_SNP_biplot_candidates.png` shows candidate SNPs and environmental variables.  
`partial_rda_biplot_clusters.png` shows the distribution of individuals across genetic clusters.

saved in: `r_results/`.

### Usage

The script identifies significant axes (p < 0.05) from the stored axis permutation test before extracting candidate SNPs. For the historical analysis, only RDA1 was significant. The historical results contained 13,105 candidate SNPs (0.877% of the tested SNPs).

```bash
Rscript 16_postRDA.R
```

The candidate tables retain the original BIM allele columns. Step 17 verifies SNP identity, coordinates and allele pairs against the imputed VCF and uses the VCF REF and ALT alleles for annotation.

## 17. SNP Annotation

### Purpose
Annotate candidate SNPs using ANNOVAR and the Florida scrub-jay reference genome and gene annotation.

See: `17_annovar_annotation.sh`

### Expected Input

- `r_results/RDA_candidate_SNPs_for_annotation.txt`
- `bash_results/genotype_imputed_final_samples.vcf.gz`
- `gff3_ref_map.txt` from the selection annotation workflow
- `Merged_Annotation_FSJgenome_July2024_FINAL.braker.interpro.gff3`
- `Acoe_1.0_genomic.fna`
- ANNOVAR software and database directory

### Output

`fdr_outliers.avinput` contains chromosome, start, end, REF, ALT.  
`fsj_annovar_ready.gff3` contains the genome annotation with matching reference sequence names.  
`fsj_reference_short_headers.fna` contains the reference FASTA with simplified headers.  
`fdr_outliers_annotated.fsj_multianno.txt` contains functional annotations for candidate SNPs.

saved in: `bash_results/`.

The ANNOVAR reference gene and transcript database files are generated in the configured ANNOVAR database directory.

The historical filenames contain the prefix `fdr_outliers`, but the GEA candidate SNPs were selected using ±3 SD of RDA loadings, not SNP-level FDR correction.

A comparison of the historical ANNOVAR input with the regenerated imputed VCF found that all 13,105 candidate coordinates matched, but REF and ALT were reversed for all candidates. The updated annotation script retrieves them directly from the VCF. Regenerate the annotation and check downstream nonsynonymous SNP and GO enrichment outputs before publication; the historical annotation output itself has not been independently verified.

### Usage

```bash
bash 17_annovar_annotation.sh
```

## 18. Nonsynonymous SNP Allele-Frequency Analysis

### Purpose
Identify nonsynonymous candidate SNPs, calculate their allele frequencies across the six genetic clusters, summarize candidate genes, and visualize the distribution of alleles.

See:  
`18_nonsynonymous_snp_frequencies.sh`  
`18_nonsynonymous_snp_analysis.R`

### Expected Input

- `bash_results/fdr_outliers_annotated.fsj_multianno.txt`
- `bash_data/snps_afterLD_unrelated.vcf.gz` and its index
- Six cluster sample lists in `bash_data/sample_lists/`

The historical frequency script uses the original after-LD VCF rather than the imputed GEA VCF. The R analysis additionally reads the combined allele-frequency file produced by the Bash script.

### Output

`nonsynonymous_snps.txt` contains genomic coordinates of nonsynonymous SNPs.  
`nonsynonymous_snps.vcf.gz` and its index contain extracted SNPs.  
`frequencies/*_freq.frq` contains allele frequencies for each genetic cluster.  
`all_pop_freq.txt` contains the combined cluster allele frequencies.

saved in: `bash_results/`.

`candidate_genes_table.csv` contains the summary of genes with nonsynonymous and/or start-loss variants.  
`gene_snp_frequencies.csv` contains SNP-level allele frequencies by cluster.  
`gene_cluster_distribution.csv` summarizes clusters with a candidate allele for each gene.  
`gene_frequency_plot.png`, `gene_frequency_plot.pdf`, and `gene_frequency_plot.svg` show allele frequencies across clusters.

saved in: `r_results/`.

### Usage

```bash
bash 18_nonsynonymous_snp_frequencies.sh
Rscript 18_nonsynonymous_snp_analysis.R
```

The R script uses the existing gene-symbol map and matches allele frequencies to the REF and ALT nucleotides in the annotation. Genes with alternate allele frequency ≥ 0.20 in at least one cluster are retained for visualization. If the corrected annotation yields a gene not in the supplied gene map, the script reports the missing gene ID; verify its symbol before updating the map.

## 19. Preparation of GO Enrichment Inputs

### Purpose
Extract candidate genes from ANNOVAR results, extract background genes from the genome annotation, and prepare gene-to-GO associations.

See: `19_prepare_go_enrichment.sh`

### Expected Input

- `bash_results/fdr_outliers_annotated.fsj_multianno.txt`
- `Merged_Annotation_FSJgenome_July2024_FINAL.braker.interpro.gff3`

### Output

`candidate_genes.txt` contains candidate genes extracted from the annotation results.  
`all_genes.txt` contains background gene IDs.  
`gene2go_map.txt` contains gene-to-GO associations.  
`candidate_genes_missing_from_background.txt` identifies candidate genes absent from the background.

saved in: `bash_results/`.

The GO gene set is prepared from the full SNP annotation, not exclusively from the nonsynonymous SNP subset. The R script groups all gene-to-GO associations by gene so that multiple GO terms for the same gene are retained.

### Usage

```bash
bash 19_prepare_go_enrichment.sh
```

## 20. GO Enrichment Analysis

### Purpose
Identify enriched GO biological processes using topGO and the weight01 algorithm with Fisher's exact test. The minimum node size is three genes. Benjamini–Hochberg FDR correction is applied across the tested GO terms.

See: `20_go_enrichment.R`

### Expected Input

can be found in `bash_results/`:

- `candidate_genes.txt`
- `all_genes.txt`
- `gene2go_map.txt`

### Output

`GO_enrichment_all_results.csv` contains all tested GO terms and their raw and FDR-adjusted p-values.  
`GO_enrichment_raw_p05.csv` contains GO terms with raw p < 0.05.  
`GO_enrichment_FDR05.csv` contains GO terms with FDR < 0.05.  
`GO_enrichment.png`, `GO_enrichment.pdf`, and `GO_enrichment.svg` show enriched biological processes.

saved in: `r_results/`.

### Usage

```bash
Rscript 20_go_enrichment.R
```

## Notes on Data Availability

Large genotype datasets, intermediate matrices and fitted RDA objects can be kept locally or in an external data archive. The directory structure above describes all files required or produced during the workflow, not necessarily all files committed to GitHub.

Keep one copy of each input and output. Reuse files directly from their output directory in subsequent steps. Do not commit R session files, macOS metadata, software JAR files, redundant script copies, or temporary PLINK sex-check files. Full variance partitioning, RDA fitting and permutation tests may require more memory than is available on a laptop.

The supplied scripts have been reorganized but have not been executed end-to-end on the full dataset after these changes. The original results are reference values for verification, not newly generated results.
