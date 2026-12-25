library(vegan)    # redundancy analysis and ordination scores
library(dplyr)    # data manipulation and dataframe processing
library(ggplot2)  # data visualization
library(grid)     # graphical units and arrow formatting

##### 0. Paths #####

data_dir <- "bash_results"
output_dir <- "r_results"

dir.create(output_dir, showWarnings = FALSE)

##### 1. Load results #####

rda_env <- readRDS(
  file.path(output_dir, "partial_rda_environment.rds")
)

perm_axes <- readRDS(
  file.path(output_dir, "partial_rda_axes_50.rds")
)

perm_env <- readRDS(
  file.path(output_dir, "partial_rda_environmental_variables_50.rds")
)

perm_overall <- readRDS(
  file.path(output_dir, "partial_rda_permutation_99.rds")
)

env <- read.csv(
  file.path(output_dir, "env_rda.csv"),
  check.names = FALSE
)

# After-LD PLINK BIM file
bim <- read.table(
  file.path(data_dir, "imputed_genotypes.bim"),
  header = FALSE,
  stringsAsFactors = FALSE
)

colnames(bim) <- c(
  "Contig",
  "SNP",
  "Genetic_distance",
  "Position",
  "Allele1",
  "Allele2"
)


##### 2. Environmental-variable biplot scores - arrows coordinates #####

env_scores <- scores(
  rda_env,
  display = "bp",
  choices = 1:2,
  scaling = 3
)

cat("\nEnvironmental biplot scores:\n")
print(env_scores)



# ============================================================
# 3. Pearson correlations:
#    environmental variables vs RDA axes
# ============================================================

site_scores <- scores(
  rda_env,
  display = "sites",
  choices = 1:2,
  scaling = 3
)

stopifnot(nrow(site_scores) == nrow(env))

env$infection_incidence <-
  as.numeric(as.character(env$infection_incidence))

cor_results <- data.frame(
  
  Variable = c(
    "fire_frequency_last_27_years",
    "infection_incidence"
  ),
  
  RDA1_r = c(
    cor(
      site_scores[, "RDA1"],
      env$fire_frequency_last_27_years,
      method = "pearson"
    ),
    
    cor(
      site_scores[, "RDA1"],
      env$infection_incidence,
      method = "pearson"
    )
  ),
  
  RDA2_r = c(
    cor(
      site_scores[, "RDA2"],
      env$fire_frequency_last_27_years,
      method = "pearson"
    ),
    
    cor(
      site_scores[, "RDA2"],
      env$infection_incidence,
      method = "pearson"
    )
  )
)

cat("\nPearson correlations:\n")
print(cor_results)

#                       Variable      RDA1_r      RDA2_r
# 1 fire_frequency_last_27_years -0.89087887 0.004473312
# 2          infection_incidence  0.05105968 0.882467190


##### 4. Extract SNP loadings #####

snp_loadings <- rda_env$CCA$v

cat(
  "\nNumber of SNPs:",
  nrow(snp_loadings),
  "\n"
)

cat(
  "Available RDA axes:",
  colnames(snp_loadings),
  "\n"
)


##### 5. Identify candidate SNPs using +/- 3 SD #####

# Identify significant axes from the axis permutation test
axis_pvalues <- perm_axes[["Pr(>F)"]]
significant_axes <- rownames(perm_axes)[!is.na(axis_pvalues) & axis_pvalues < 0.05]
significant_axes <- intersect(significant_axes, colnames(snp_loadings))
stopifnot(length(significant_axes) > 0)

candidate_list <- list()

for (axis in significant_axes) {
  
  x <- snp_loadings[, axis]
  
  mean_loading <- mean(x, na.rm = TRUE)
  sd_loading   <- sd(x, na.rm = TRUE)
  
  lower_limit <- mean_loading - 3 * sd_loading
  upper_limit <- mean_loading + 3 * sd_loading
  
  candidate_index <- which(
    x < lower_limit |
      x > upper_limit
  )
  
  candidates_axis <- data.frame(
    
    # Keep ORIGINAL PLINK name with allele suffix
    SNP_raw = rownames(snp_loadings)[candidate_index],
    
    Axis = axis,
    
    Loading = x[candidate_index],
    
    Z_loading =
      (x[candidate_index] - mean_loading) /
      sd_loading,
    
    Direction = ifelse(
      x[candidate_index] > upper_limit,
      "positive",
      "negative"
    )
  )
  
  candidate_list[[axis]] <- candidates_axis
  
  cat(
    axis,
    ":",
    nrow(candidates_axis),
    "candidate SNPs\n"
  )
}

candidate_snps <- bind_rows(candidate_list)


##### 6. Create SNP ID without PLINK allele suffix #####

# Example:
# SNP_942_T -> SNP_942
#
# SNP_raw keeps the original name.
# SNP is used to match the BIM file.

candidate_snps$SNP <- sub(
  "_[ACGT]$",
  "",
  candidate_snps$SNP_raw
)

cat(
  "\nCandidates matching BIM:",
  sum(candidate_snps$SNP %in% bim$SNP),
  "of",
  nrow(candidate_snps),
  "\n"
)


##### 7. Add genomic coordinates #####

candidate_coordinates <- candidate_snps %>%
  left_join(
    bim,
    by = "SNP"
  ) %>%
  select(
    SNP,
    SNP_raw,
    Contig,
    Position,
    Allele1,
    Allele2,
    Axis,
    Loading,
    Z_loading,
    Direction
  )

missing_coordinates <-
  sum(is.na(candidate_coordinates$Position))

cat(
  "Candidates without coordinates:",
  missing_coordinates,
  "\n"
)

if (missing_coordinates > 0) {
  warning("Some candidate SNPs do not have genomic coordinates.")
}


##### 8. SAVE CANDIDATE SNP FILES #####

##### A. One SNP ID per line, without PLINK allele suffix #####

write.table(
  unique(candidate_coordinates$SNP),
  file.path(
    output_dir,
    "RDA_candidate_SNP_IDs.txt"
  ),
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)


##### B. Full candidate table as TSV #####

write.table(
  candidate_coordinates,
  file.path(
    output_dir,
    "RDA_candidate_SNPs_with_coordinates.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


# ------------------------------------------------------------
# C. Simple coordinate file for annotation
# Alleles are in BIM order; REF and ALT are recovered from the VCF in Step 17.
# ------------------------------------------------------------

annotation_file <- candidate_coordinates %>%
  select(
    SNP,
    Contig,
    Start = Position,
    End = Position,
    Allele1,
    Allele2
  )

write.table(
  annotation_file,
  file.path(
    output_dir,
    "RDA_candidate_SNPs_for_annotation.txt"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

##### 9. Candidate summary #####

n_total <- nrow(snp_loadings)

n_candidates <-
  length(unique(candidate_coordinates$SNP_raw))

candidate_percent <-
  n_candidates / n_total * 100

cat("\nTotal SNPs:", n_total, "\n")
cat("Candidate SNPs:", n_candidates, "\n")
cat(
  "Candidate percentage:",
  round(candidate_percent, 3),
  "%\n"
)

candidate_summary <- data.frame(
  Total_SNPs = n_total,
  Candidate_SNPs = n_candidates,
  Candidate_percent = candidate_percent
)

# Total SNPs: 1494264 
# Candidate SNPs: 13105 
# Candidate percentage: 0.877 %

##### 13. RDA SNP biplot #####

snp_scores <- as.data.frame(
  scores(
    rda_env,
    display = "species",
    choices = 1:2,
    scaling = 3
  )
)

snp_scores$SNP_raw <- rownames(snp_scores)

# Add candidate status from the ACTUAL candidate table
candidate_groups <- candidate_coordinates %>%
  select(
    SNP_raw,
    Direction
  ) %>%
  distinct()

snp_scores <- snp_scores %>%
  left_join(
    candidate_groups,
    by = "SNP_raw"
  ) %>%
  mutate(
    Group = case_when(
      Direction == "positive" ~ "Positive candidate",
      Direction == "negative" ~ "Negative candidate",
      TRUE ~ "Background"
    )
  )


##### 14. Sample background SNPs for plotting only #####

# ALL candidate SNPs are retained.
# Only background SNPs are sampled to make the plot readable.

set.seed(12345)

background_plot <- snp_scores %>%
  filter(Group == "Background")

if (nrow(background_plot) > 50000) {
  
  background_plot <- background_plot %>%
    slice_sample(n = 50000)
}

candidate_plot <- snp_scores %>%
  filter(Group != "Background")

plot_data <- bind_rows(
  background_plot,
  candidate_plot
)


##### 15. Environmental arrows for plot #####

env_plot <- as.data.frame(
  scores(
    rda_env,
    display = "bp",
    choices = 1:2,
    scaling = 3
  )
)

env_plot$Variable <- rownames(env_plot)

env_plot$Variable[
  env_plot$Variable ==
    "fire_frequency_last_27_years"
] <- "Fire frequency"

env_plot$Variable[
  env_plot$Variable ==
    "infection_incidence"
] <- "Infection incidence"


##### 16. Final RDA plot #####

p <- ggplot(
  plot_data,
  aes(
    x = RDA1,
    y = RDA2,
    color = Group
  )
) +
  
  geom_point(
    size = 0.45,
    alpha = 0.55
  ) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey40"
  ) +
  
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey40"
  ) +
  
  geom_segment(
    data = env_plot,
    aes(
      x = 0,
      y = 0,
      xend = RDA1,
      yend = RDA2
    ),
    inherit.aes = FALSE,
    arrow = arrow(
      length = unit(0.25, "cm")
    ),
    linewidth = 0.8,
    color = "black"
  ) +
  
  geom_text(
    data = env_plot,
    aes(
      x = RDA1,
      y = RDA2,
      label = Variable
    ),
    inherit.aes = FALSE,
    size = 4,
    nudge_x = 0.01,
    nudge_y = 0.01
  ) +
  
  scale_color_manual(
    values = c(
      "Background" = "grey70",
      "Negative candidate" = "blue",
      "Positive candidate" = "red"
    )
  ) +
  
  theme_bw() +
  
  labs(
    x = "RDA1",
    y = "RDA2",
    color = NULL
    # title = "RDA genotype-environment association",
    # subtitle =
    #   "All candidate SNPs shown; background SNPs sampled for visualization"
  )

ggsave(
  file.path(
    output_dir,
    "RDA_SNP_biplot_candidates.png"
  ),
  p,
  width = 9,
  height = 7,
  dpi = 300
)



#---------

# Set cluster order
cluster <- factor(
  env$cluster,
  levels = c(
    "Merritt Island",
    "SL",
    "CBC",
    "SBC",
    "Archbold",
    "Ocala"
  )
)

# Make sure number of individuals matches
site_scores <- scores(
  rda_env,
  display = "sites",
  choices = 1:2,
  scaling = 3
)

stopifnot(nrow(site_scores) == length(cluster))

# Environmental arrow coordinates
bp_scores <- scores(
  rda_env,
  display = "bp",
  choices = 1:2,
  scaling = 3
)

# Scale arrows appropriately for the ordination plot
arrow_multiplier <- ordiArrowMul(bp_scores)
bp_scores <- bp_scores * arrow_multiplier

cluster_colors <- c(
  "Merritt Island" = "#d62728",
  "SL" = "royalblue1",
  "CBC" = "navy",
  "SBC" = "chartreuse3",
  "Archbold" = "mediumorchid4",
  "Ocala" = "darkorange"
)

bp_labels <- c(
  "Fire frequency",
  "Infection incidence"
)

png(
  file.path(output_dir, "partial_rda_biplot_clusters.png"),
  width = 1200,
  height = 900,
  res = 150
)

plot(
  site_scores[, "RDA1"],
  site_scores[, "RDA2"],
  type = "n",
  xlab = "RDA1",
  ylab = "RDA2",
  xlim = range(c(site_scores[, "RDA1"], bp_scores[, "RDA1"])) * 1.1,
  ylim = range(c(site_scores[, "RDA2"], bp_scores[, "RDA2"])) * 1.1
)

abline(h = 0, v = 0, lty = 3)

points(
  site_scores[, "RDA1"],
  site_scores[, "RDA2"],
  pch = 19,
  cex = 0.8,
  col = cluster_colors[cluster]
)

arrows(
  0, 0,
  bp_scores[, "RDA1"],
  bp_scores[, "RDA2"],
  length = 0.08
)

text(
  bp_scores[, "RDA1"],
  bp_scores[, "RDA2"],
  labels = bp_labels,
  pos = 3,
  cex = 0.9
)

legend(
  "topright",
  legend = levels(cluster),
  col = cluster_colors[levels(cluster)],
  pch = 19,
  bty = "n",
  cex = 0.8
)

dev.off()
