library(pcadapt)  # PCA and outlier analysis
library(ggplot2)  # plotting
library(dplyr)    # data manipulation
library(ggrepel)  # sample labels in PCA plots


##### define directories #####

data_dir <- "r_data"
output_dir <- "r_results"

dir.create(output_dir, showWarnings = FALSE)


##### input PLINK files #####

bed_file <- file.path(
  data_dir,
  "pcadapt_six_units_unrelated.bed"
)

# check that BED/BIM/FAM files exist
plink_prefix <- file.path(
  data_dir,
  "pcadapt_six_units_unrelated"
)

required_files <- paste0(
  plink_prefix,
  c(".bed", ".bim", ".fam")
)

print(required_files)

stopifnot(
  all(file.exists(required_files))
)


##### read genotype data #####

geno <- read.pcadapt(
  bed_file,
  type = "bed"
)

print(geno)


##### initial pcadapt run (K = 20) #####
# use K = 20 to inspect population structure

pca_test <- pcadapt(
  input = geno,
  K = 20,
  min.maf = 0.02
)


##### save K = 20 result #####

saveRDS(
  pca_test,
  file.path(
    output_dir,
    "pcadapt_K20.rds"
  )
)


##### scree plot #####

png(
  file.path(
    output_dir,
    "pcadapt_screeplot_K20.png"
  ),
  width = 1400,
  height = 1200,
  res = 200
)

plot(
  pca_test,
  option = "screeplot",
  K = 20
)

dev.off()

##### print explained variance #####

cat("\n")
cat("Proportion of explained variance:\n")

print(
  pca_test$singular.values^2 /
    sum(pca_test$singular.values^2)
)

# remove the K = 20 object from memory after saving it
rm(pca_test)


##### final pcadapt run (K = 6) #####

pcadapt_K6 <- pcadapt(
  input = geno,
  K = 6,
  method = "mahalanobis",
  min.maf = 0.02,
  ploidy = 2
)

##### save K = 6 result #####

saveRDS(
  pcadapt_K6,
  file.path(
    output_dir,
    "pcadapt_K6.rds"
  )
)


##### print genomic inflation factor #####

cat("\n")
cat("Genomic inflation factor for K = 6:\n")

print(
  pcadapt_K6$gif
)


##### read SNP information from BIM file #####

bim <- read.table(
  file.path(data_dir, "pcadapt_six_units_unrelated.bim"),
  header = FALSE,
  stringsAsFactors = FALSE
)

colnames(bim) <- c(
  "CHROM",
  "SNP",
  "CM",
  "POS",
  "A1",
  "A2"
)


##### make sure SNP numbers match #####

cat("Number of SNPs in BIM:", nrow(bim), "\n")
cat("Number of pcadapt p-values:", length(pcadapt_K6$pvalues), "\n")

stopifnot(
  nrow(bim) == length(pcadapt_K6$pvalues)
)


##### FDR correction #####

pcadapt_fdr <- p.adjust(
  pcadapt_K6$pvalues,
  method = "BH"
)

# identify significant SNPs
outlier_index <- which(
  !is.na(pcadapt_fdr) &
    pcadapt_fdr < 0.05
)

cat(
  "Number of pcadapt outliers at FDR < 0.05:",
  length(outlier_index),
  "\n"
)


##### create complete pcadapt results table #####

pcadapt_table <- data.frame(
  CHROM = bim$CHROM,
  POS = bim$POS,
  SNP = bim$SNP,
  A1 = bim$A1,
  A2 = bim$A2,
  MAF = pcadapt_K6$maf,
  CHI2 = pcadapt_K6$chi2.stat,
  P_VALUE = pcadapt_K6$pvalues,
  FDR = pcadapt_fdr
)

pcadapt_table$OUTLIER <- pcadapt_table$FDR < 0.05


##### save all SNP results #####

write.csv(
  pcadapt_table,
  file.path(
    output_dir,
    "pcadapt_K6_all_snps.csv"
  ),
  row.names = FALSE
)


##### save only significant outliers #####

pcadapt_outliers <- pcadapt_table[
  pcadapt_table$OUTLIER == TRUE &
    !is.na(pcadapt_table$OUTLIER),
]

write.csv(
  pcadapt_outliers,
  file.path(
    output_dir,
    "pcadapt_K6_outliers_FDR05.csv"
  ),
  row.names = FALSE
)

cat(
  "Final number of outliers:",
  nrow(pcadapt_outliers),
  "\n"
)


##### save simple SNP list #####

write.table(
  pcadapt_outliers$SNP,
  file.path(
    output_dir,
    "pcadapt_K6_outlier_SNP_IDs.txt"
  ),
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

##### Manhattan plot for K = 6 #####

png(
  file.path(
    output_dir,
    "pcadapt_K6_manhattan.png"
  ),
  width = 1800,
  height = 1000,
  res = 200
)

plot(
  pcadapt_K6,
  option = "manhattan",
  col = c("steelblue4", "orange3")
)

dev.off()


##### QQ plot for K = 6 #####

png(
  file.path(
    output_dir,
    "pcadapt_K6_QQplot.png"
  ),
  width = 1200,
  height = 1200,
  res = 200
)

plot(
  pcadapt_K6,
  option = "qqplot"
)

dev.off()


##### p-value histogram #####

png(
  file.path(
    output_dir,
    "pcadapt_K6_pvalue_histogram.png"
  ),
  width = 1400,
  height = 1200,
  res = 200
)

hist(
  pcadapt_K6$pvalues,
  breaks = 50,
  main = "pcadapt K = 6",
  xlab = "P-value",
  col = "gray70",
  border = "white"
)

dev.off()


##### identify the strongest PC for each outlier #####

# PC with the largest absolute z-score
# Only significant SNPs are used here; untested SNPs may have missing z-scores.
pcadapt_outliers$STRONGEST_PC <- rep(NA_character_, nrow(pcadapt_outliers))

for (i in seq_along(outlier_index)) {
  strongest_pc <- which.max(
    abs(pcadapt_K6$zscores[outlier_index[i], ])
  )

  if (length(strongest_pc) > 0) {
    pcadapt_outliers$STRONGEST_PC[i] <- paste0("PC", strongest_pc)
  }
}

write.csv(
  pcadapt_outliers,
  file.path(
    output_dir,
    "pcadapt_K6_outliers_FDR05_with_PC.csv"
  ),
  row.names = FALSE
)

print(table(pcadapt_outliers$STRONGEST_PC))


##### read FAM file #####

fam <- read.table(
  file.path(data_dir, "pcadapt_six_units_unrelated.fam"),
  header = FALSE,
  stringsAsFactors = FALSE
)

colnames(fam) <- c(
  "FID",
  "IID",
  "PID",
  "MID",
  "SEX",
  "PHENO"
)


##### read sample -> cluster information #####

# Example expected file:
#
# sample            cluster
# sample1           Merritt Island
# sample2           CBC
# sample3           Archbold

clusters <- read.table(
  file.path(data_dir, "sample_clusters.txt"),
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  quote = "",
  comment.char = ""
)

# make sure these column names match your file
colnames(clusters)[1:2] <- c("IID", "cluster")


##### extract PC scores #####

scores <- as.data.frame(
  pcadapt_K6$scores
)

colnames(scores) <- paste0(
  "PC",
  seq_len(ncol(scores))
)


##### add sample IDs #####

stopifnot(
  nrow(scores) == nrow(fam)
)

scores$IID <- fam$IID


##### add genetic clusters #####

scores <- scores %>%
  left_join(
    clusters,
    by = "IID"
  )

# check cluster assignments
print(table(scores$cluster, useNA = "ifany"))


##### set cluster order #####

scores$cluster <- factor(
  scores$cluster,
  levels = c(
    "Merritt Island",
    "SL",
    "CBC",
    "SBC",
    "Archbold",
    "Ocala"
  )
)


##### colors #####

cluster_colors <- c(
  "Merritt Island" = "#E41A1C",
  "SL"             = "#4C78FF",
  "CBC"            = "#101080",
  "SBC"            = "#55CC00",
  "Archbold"       = "#7F3C8D",
  "Ocala"          = "#FF8500"
)


##### function for PCA plots #####

make_pc_plot <- function(data, x_pc, y_pc) {

  ggplot(
    data,
    aes(
      x = .data[[x_pc]],
      y = .data[[y_pc]],
      color = cluster
    )
  ) +

    geom_point(
      size = 3,
      alpha = 0.85
    ) +

    scale_color_manual(
      values = cluster_colors,
      name = "Genetic Cluster"
    ) +

    labs(
      x = x_pc,
      y = y_pc,
      title = paste(
        "pcadapt:",
        x_pc,
        "vs",
        y_pc
      )
    ) +

    theme_classic(
      base_size = 14
    ) +

    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      ),

      legend.position = "right"
    )
}


##### PC1 vs PC2 #####

p12 <- make_pc_plot(
  scores,
  "PC1",
  "PC2"
)


##### PC1 vs PC3 #####

p13 <- make_pc_plot(
  scores,
  "PC1",
  "PC3"
)


##### PC2 vs PC3 #####

p23 <- make_pc_plot(
  scores,
  "PC2",
  "PC3"
)


##### PC1 vs PC2 with ellipses #####

p12_ellipse <- ggplot(
  scores,
  aes(
    x = PC1,
    y = PC2,
    color = cluster
  )
) +

  stat_ellipse(
    aes(group = cluster),
    level = 0.95,
    linewidth = 0.8
  ) +

  geom_point(
    size = 3,
    alpha = 0.9
  ) +

  scale_color_manual(
    values = cluster_colors,
    name = "Genetic Cluster"
  ) +

  labs(
    x = "PC1",
    y = "PC2",
    title = "pcadapt Population Structure (K = 6)"
  ) +

  theme_classic(
    base_size = 14
  ) +

  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    )
  )


##### PC1 vs PC2 with sample labels #####

p12_labels <- ggplot(
  scores,
  aes(
    x = PC1,
    y = PC2,
    color = cluster
  )
) +

  geom_point(
    size = 3
  ) +

  geom_text_repel(
    aes(label = IID),
    size = 3,
    max.overlaps = 30
  ) +

  scale_color_manual(
    values = cluster_colors,
    name = "Genetic Cluster"
  ) +

  labs(
    x = "PC1",
    y = "PC2",
    title = "pcadapt Population Structure"
  ) +

  theme_classic(
    base_size = 14
  )


##### save PCA plots #####

ggsave(
  file.path(output_dir, "pcadapt_PC1_PC2.png"),
  p12,
  width = 8,
  height = 6,
  dpi = 600
)

ggsave(
  file.path(output_dir, "pcadapt_PC1_PC3.png"),
  p13,
  width = 8,
  height = 6,
  dpi = 600
)

ggsave(
  file.path(output_dir, "pcadapt_PC2_PC3.png"),
  p23,
  width = 8,
  height = 6,
  dpi = 600
)

ggsave(
  file.path(output_dir, "pcadapt_PC1_PC2_ellipse.png"),
  p12_ellipse,
  width = 8,
  height = 6,
  dpi = 600
)


ggsave(
  file.path(output_dir, "pcadapt_PC1_PC2_labels.png"),
  p12_labels,
  width = 8,
  height = 6,
  dpi = 600
)


##### sensitivity analysis (K = 5, 6, 7, 8) #####

# directory for sensitivity outputs (separate from the main K = 6 results)
sensitivity_dir <- file.path(output_dir, "sensitivity")

dir.create(sensitivity_dir, showWarnings = FALSE)

# K values to compare
K_VALUES <- c(5, 6, 7, 8)

# same MAF threshold used in the main analysis
MIN_MAF <- 0.02

# FDR threshold
FDR_THRESHOLD <- 0.05


##### run pcadapt for K = 5, 6, 7, 8 #####

outlier_indices <- list()

summary_table <- data.frame(
  K = integer(),
  Total_SNPs = integer(),
  Outliers_FDR05 = integer(),
  Percent_Outliers = numeric(),
  GIF = numeric()
)


for (K in K_VALUES) {

  cat("\n")
  cat("====================================\n")
  cat("Running pcadapt with K =", K, "\n")
  cat("====================================\n")


  ##### run pcadapt #####

  # reuse the main K = 6 result
  if (K == 6) {
    result <- pcadapt_K6
  } else {
    result <- pcadapt(
      input = geno,
      K = K,
      method = "mahalanobis",
      min.maf = MIN_MAF,
      ploidy = 2
    )
  }



  ##### save complete R object #####

  saveRDS(
    result,
    file.path(
      sensitivity_dir,
      paste0("pcadapt_K", K, ".rds")
    )
  )


  ##### FDR correction #####

  fdr <- p.adjust(
    result$pvalues,
    method = "BH"
  )

  outlier_index <- which(
    !is.na(fdr) &
      fdr < FDR_THRESHOLD
  )

  outlier_indices[[paste0("K", K)]] <- outlier_index


  ##### genomic inflation factor #####

  # pcadapt calculates GIF internally
  gif <- result$gif

  # fallback in case GIF is not present in your pcadapt version
  if (is.null(gif)) {

    gif <- median(
      result$chi2.stat,
      na.rm = TRUE
    ) / qchisq(
      0.5,
      df = K
    )
  }


  ##### summary #####

  n_tested <- sum(!is.na(result$pvalues))
  n_outliers <- length(outlier_index)

  percent_outliers <- 100 * n_outliers / n_tested

  summary_table <- rbind(
    summary_table,
    data.frame(
      K = K,
      Total_SNPs = n_tested,
      Outliers_FDR05 = n_outliers,
      Percent_Outliers = percent_outliers,
      GIF = gif
    )
  )


  cat("Tested SNPs:", n_tested, "\n")
  cat("FDR < 0.05 outliers:", n_outliers, "\n")
  cat(
    "Percent outliers:",
    round(percent_outliers, 3),
    "%\n"
  )
  cat("Genomic inflation factor:", gif, "\n")


  ##### complete SNP table #####

  if (length(result$pvalues) != nrow(bim)) {
    stop(
      paste(
        "ERROR: BIM has",
        nrow(bim),
        "SNPs but pcadapt returned",
        length(result$pvalues),
        "p-values."
      )
    )
  }

  result_table <- data.frame(
    CHROM = bim$CHROM,
    POS = bim$POS,
    SNP = bim$SNP,
    A1 = bim$A1,
    A2 = bim$A2,
    MAF = result$maf,
    P_VALUE = result$pvalues,
    FDR = fdr
  )

  result_table$OUTLIER <- (
    !is.na(result_table$FDR) &
      result_table$FDR < FDR_THRESHOLD
  )


  ##### save all SNPs #####

  write.csv(
    result_table,
    file.path(
      sensitivity_dir,
      paste0(
        "pcadapt_K",
        K,
        "_all_snps.csv"
      )
    ),
    row.names = FALSE
  )


  ##### save outliers #####

  outlier_table <- result_table[
    result_table$OUTLIER,
  ]

  write.csv(
    outlier_table,
    file.path(
      sensitivity_dir,
      paste0(
        "pcadapt_K",
        K,
        "_outliers_FDR05.csv"
      )
    ),
    row.names = FALSE
  )


  ##### QQ plot #####

  pdf(
    file.path(
      sensitivity_dir,
      paste0(
        "pcadapt_K",
        K,
        "_QQplot.pdf"
      )
    ),
    width = 6,
    height = 6
  )

  print(plot(
    result,
    option = "qqplot"
  ))

  dev.off()


  ##### Manhattan plot #####

  pdf(
    file.path(
      sensitivity_dir,
      paste0(
        "pcadapt_K",
        K,
        "_Manhattan.pdf"
      )
    ),
    width = 10,
    height = 6
  )

  print(plot(
    result,
    option = "manhattan"
  ))

  dev.off()


  ##### p-value histogram #####

  pdf(
    file.path(
      sensitivity_dir,
      paste0(
        "pcadapt_K",
        K,
        "_pvalue_histogram.pdf"
      )
    ),
    width = 7,
    height = 6
  )

  hist(
    result$pvalues,
    breaks = 50,
    main = paste0("pcadapt K = ", K),
    xlab = "P-value"
  )

  dev.off()
}


##### save sensitivity summary #####

write.csv(
  summary_table,
  file.path(
    sensitivity_dir,
    "pcadapt_K5_K8_sensitivity_summary.csv"
  ),
  row.names = FALSE
)

cat("\n")
cat("Sensitivity summary:\n")
print(summary_table)


##### SNPs significant for all K values #####

common_all_indices <- Reduce(
  intersect,
  outlier_indices
)

cat(
  "\nNumber of SNPs significant at K=5,6,7,8:",
  length(common_all_indices),
  "\n"
)

common_all <- bim[
  common_all_indices,
  c(
    "CHROM",
    "POS",
    "SNP",
    "A1",
    "A2"
  )
]

write.csv(
  common_all,
  file.path(
    sensitivity_dir,
    "pcadapt_outliers_common_K5_K6_K7_K8.csv"
  ),
  row.names = FALSE
)


##### pairwise overlap among K values #####

overlap_matrix <- matrix(
  NA,
  nrow = length(K_VALUES),
  ncol = length(K_VALUES)
)

rownames(overlap_matrix) <- paste0("K", K_VALUES)
colnames(overlap_matrix) <- paste0("K", K_VALUES)


for (i in seq_along(K_VALUES)) {

  for (j in seq_along(K_VALUES)) {

    set1 <- outlier_indices[[paste0("K", K_VALUES[i])]]

    set2 <- outlier_indices[[paste0("K", K_VALUES[j])]]

    overlap_matrix[i, j] <- length(
      intersect(
        set1,
        set2
      )
    )
  }
}


write.csv(
  overlap_matrix,
  file.path(
    sensitivity_dir,
    "pcadapt_pairwise_outlier_overlap_counts.csv"
  )
)

cat("\nPairwise overlap counts:\n")
print(overlap_matrix)


##### Jaccard similarity among K values #####

# 1.0 = identical outlier sets
# 0.0 = no overlap

jaccard_matrix <- matrix(
  NA,
  nrow = length(K_VALUES),
  ncol = length(K_VALUES)
)

rownames(jaccard_matrix) <- paste0("K", K_VALUES)
colnames(jaccard_matrix) <- paste0("K", K_VALUES)


for (i in seq_along(K_VALUES)) {

  for (j in seq_along(K_VALUES)) {

    set1 <- outlier_indices[[paste0("K", K_VALUES[i])]]

    set2 <- outlier_indices[[paste0("K", K_VALUES[j])]]

    intersection_n <- length(
      intersect(
        set1,
        set2
      )
    )

    union_n <- length(
      union(
        set1,
        set2
      )
    )

    jaccard_matrix[i, j] <- (
      intersection_n / union_n
    )
  }
}


write.csv(
  jaccard_matrix,
  file.path(
    sensitivity_dir,
    "pcadapt_pairwise_Jaccard_similarity.csv"
  )
)

cat("\nJaccard similarity:\n")
print(
  round(
    jaccard_matrix,
    3
  )
)


##### compare each K with K = 6 #####

K6 <- outlier_indices[["K6"]]

comparison_K6 <- data.frame(
  K = K_VALUES,
  Number_Outliers = NA,
  Shared_with_K6 = NA,
  Percent_K6_Recovered = NA
)


for (i in seq_along(K_VALUES)) {

  current_set <- outlier_indices[[paste0("K", K_VALUES[i])]]

  shared <- intersect(
    K6,
    current_set
  )

  comparison_K6$Number_Outliers[i] <- length(
    current_set
  )

  comparison_K6$Shared_with_K6[i] <- length(
    shared
  )

  comparison_K6$Percent_K6_Recovered[i] <- (
    100 * length(shared) / length(K6)
  )
}


write.csv(
  comparison_K6,
  file.path(
    sensitivity_dir,
    "pcadapt_K6_sensitivity_overlap.csv"
  ),
  row.names = FALSE
)

cat("\nComparison with K = 6:\n")
print(comparison_K6)
