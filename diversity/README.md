# Genetic Diversity Analysis Pipeline

## Overview
This workflow estimates and compares genetic diversity among genetic clusters using nucleotide diversity (π), observed heterozygosity (Ho), and expected heterozygosity (He). It also assesses the effect of sequencing coverage on observed heterozygosity and calculates coverage-adjusted Ho.

The pipeline includes:

- Estimation of nucleotide diversity (π) in non-overlapping 50-kb windows using VCFtools
- Estimation of observed and expected heterozygosity using VCFtools
- Filtering nucleotide diversity windows containing fewer than 10 SNPs
- Calculation of mean nucleotide diversity for each genetic cluster
- Calculation of observed heterozygosity (Ho)
- Calculation of expected heterozygosity (He)
- Correction of expected heterozygosity for sampling bias
- Statistical comparison among genetic clusters using Kruskal-Wallis tests
- Pairwise comparisons using Wilcoxon rank-sum tests with Bonferroni correction when the overall test is significant
- Assessment of the effect of sequencing coverage on observed heterozygosity
- Calculation of coverage-adjusted Ho
- Pairwise comparisons of coverage-adjusted Ho using Tukey correction
- Automatic generation of significance-group letters
- Visualization of nucleotide diversity, observed heterozygosity, and coverage-adjusted Ho using boxplots

See:

`diversity.sh`  
`diversity.R`

### Directory Structure
```
diversity/
│
├── r_data/
│   ├── <cluster_name>.windowed.pi
│   ├── <cluster_name>.het
│   └── coverage_per_individual.csv
│
├── r_results/
│
├── diversity.sh
├── diversity.R
└── README.md
```

## 1. VCFtools Genetic Diversity Workflow

### Purpose
The VCFtools workflow calculates nucleotide diversity and individual heterozygosity for each sampling region/genetic cluster.

Two SNP datasets are used:

- **Nucleotide diversity (π):** autosomal biallelic SNPs before LD pruning
- **Heterozygosity:** autosomal biallelic SNPs after LD pruning

Unrelated individuals are used for both analyses (n = 131 in this study).

### Expected Input

- for nucleotide diversity, autosomal biallelic SNP dataset before LD pruning:
```
snps_beforeLD_unrelated.vcf
```
- for heterozygosity, autosomal biallelic SNP dataset after LD pruning:
```
snps_afterLD_unrelated.vcf
```
- sample lists
A separate sample list is required for each genetic cluster. For example:
```
<cluster_name>.samples.txt
```
Each file should contain the sample IDs belonging to that genetic cluster, with one sample ID per line. The sample IDs must exactly match the sample names in the VCF file.

### Output
VCFtools commands generate a `.windowed.pi` and a `.het` file for each genetic cluster. For example:
```
pi_<cluster_name>.windowed.pi
het_<cluster_name>.het
```

### Usage
- This script was run using `vcftools v0.1.17`. Ensure `vcftools` is installed and available in your environment.
- Update the following paths for your dataset:
```
/path/to/snps_beforeLD_unrelated.vcf
/path/to/snps_afterLD_unrelated.vcf
/path/to/<cluster_name>.samples.txt
/path/to/output/
```
- Run the VCFtools commands separately for each genetic cluster.
- Move or copy the resulting `.windowed.pi` and `.het` files into `r_data/` using the filenames expected by the R script (remove the `pi_` and `het_` prefixes, for example, `merritt.windowed.pi` and `merritt.het`).

## 2. R Genetic Diversity Analysis

### Purpose
The R workflow summarizes genetic diversity estimates, statistically compares genetic clusters, assesses the effect of sequencing coverage on observed heterozygosity, and generates combined figures showing nucleotide diversity and observed heterozygosity, with and without coverage adjustment of Ho.

The script performs:

- Import and combine nucleotide diversity files
- Remove π windows containing fewer than 10 SNPs
- Calculate mean, median, standard deviation, and standard error of π
- Import and combine heterozygosity files
- Calculate observed heterozygosity (Ho)
- Calculate expected heterozygosity (He)
- Correct expected heterozygosity for sampling bias
- Calculate summary statistics for each genetic cluster, including standard errors
- Perform separate Kruskal-Wallis tests for π and Ho
- Perform pairwise Wilcoxon rank-sum tests when the overall test is significant
- Apply Bonferroni correction for multiple comparisons
- Generate significance-group letters automatically
- Generate boxplots of π and Ho
- Combine the plots into a single figure
- Export statistical results, summary tables, and figures

The script also performs the following analyses to assess the effect of sequencing coverage on Ho:

- Import individual-level sequencing coverage and combine it with heterozygosity data
- Calculate summary statistics for sequencing coverage for each genetic cluster
- Keep individuals with both Ho and sequencing coverage data
- Calculate overall Spearman correlation and Spearman correlations within each genetic cluster (for clusters with at least three individuals)
- Center sequencing coverage around the mean coverage of individuals used for Ho analysis
- Fit a linear model including the interaction between sequencing coverage and genetic cluster (`Ho ~ coverage_c * cluster`)
- Test the interaction and estimate coverage slopes for each genetic cluster
- Compare coverage slopes using Tukey correction
- Calculate coverage-adjusted Ho for each individual using its cluster-specific coverage slope
- Calculate summary statistics and estimated marginal means of Ho at mean coverage
- Perform pairwise comparisons of coverage-adjusted Ho using Tukey correction
- Generate significance-group letters automatically
- Generate boxplots of π and coverage-adjusted Ho and plots of Ho versus sequencing coverage, including plots by genetic cluster

Coverage-adjusted Ho is calculated as `Ho_adjusted = Ho - Ho_coverage_slope * coverage_c`, where `coverage_c` is the individual sequencing coverage centered around the mean. Nucleotide diversity (π) is not adjusted for coverage. The plot objects `pa_adjusted_box` and `pb_adjusted_box` are retained for the quartet plot.

### R Packages
The script requires:

- `dplyr` — data manipulation, grouping, filtering, joining, and summary statistics
- `ggplot2` — plotting and figure export
- `patchwork` — combining the π and heterozygosity plots
- `multcompView` — generating significance letters from pairwise comparisons
- `emmeans` — estimating marginal means and cluster-specific coverage slopes, and performing pairwise comparisons
- `svglite` — exporting figures in SVG format

### Expected Input
can be found in the `r_data/` folder:
```
<cluster_name>.windowed.pi
<cluster_name>.het
coverage_per_individual.csv
```

The `coverage_per_individual.csv` file should contain the following columns:

- `Sample_ID` — individual sample ID matching the `INDV` column in the heterozygosity files
- `Final_Coverage_X` — mean sequencing coverage for each individual (×)

### Output
```
pi_summary.txt
pi_kruskal_wallis.txt
pi_pairwise_wilcoxon.txt
pi_significance_letters.txt
heterozygosity_summary.txt
heterozygosity_individuals.txt
heterozygosity_kruskal_wallis.txt
heterozygosity_pairwise_wilcoxon.txt
heterozygosity_significance_letters.txt
coverage_summary_heterozygosity.txt
heterozygosity_coverage.txt
Ho_coverage_reference.txt
Ho_coverage_spearman_overall.txt
Ho_coverage_spearman_by_cluster.txt
Ho_coverage_model_summary.txt
Ho_coverage_interaction_test.txt
Ho_coverage_slopes_by_cluster.txt
Ho_coverage_slope_pairwise.txt
Ho_individual_coverage_adjusted.txt
Ho_coverage_adjusted_cluster_means_summary.txt
Ho_coverage_adjusted_cluster_means.txt
Ho_coverage_adjusted_pairwise_tukey.txt
Ho_coverage_adjusted_significance_letters.txt
pi_heterozygosity.pdf
pi_heterozygosity.png
pi_heterozygosity.svg
pi_heterozygosity_coverage_adjusted.pdf
pi_heterozygosity_coverage_adjusted.png
pi_heterozygosity_coverage_adjusted.svg
Ho_vs_coverage.pdf
Ho_vs_coverage.png
Ho_vs_coverage.svg
Ho_vs_coverage_by_cluster.pdf
Ho_vs_coverage_by_cluster.png
Ho_vs_coverage_by_cluster.svg
```
saved in: `r_results/`. SVG format is useful for opening figures in vector graphic editors such as Inkscape, allowing manual adjustment and editing of individual image elements without loss of quality.

### Usage
- Run the R script from the `diversity/` folder using `Rscript diversity.R`.
- Adjust the genetic clusters, file names, plotting order, SNP-per-window threshold, or colors as needed for your dataset and visualization goals in `diversity.R`.
```
input_dir <- "r_data"
output_dir <- "r_results"
min_variants <- 10
clusters <- c(
  "Merritt Island",
  "SL",
  "CBC",
  "SBC",
  "Archbold",
  "Ocala"
)
file_names <- c(
  "Merritt Island" = "merritt",
  "SL"             = "sl",
  "CBC"            = "cbc",
  "SBC"            = "sbc",
  "Archbold"       = "archbold",
  "Ocala"          = "ocala"
)
```
