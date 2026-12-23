library(dplyr)        # data manipulation and dataframe processing
library(ggplot2)      # plotting
library(patchwork)    # combine plots into one figure
library(multcompView) # generate significance letters (a, b, c, etc.) from pairwise tests
library(emmeans)      # estimated marginal means and coverage slopes
library(svglite)      # save svg figures

# set paths
input_dir  <- "r_data"
output_dir <- "r_results"

# creates r_results folder if it does not exist
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# minimum number of SNPs required per window for pi analysis
min_variants <- 10

# genetic clusters in desired plotting order
clusters <- c(
  "Merritt Island", "SL", "CBC", "SBC", "Archbold", "Ocala"
)

# file prefixes
file_names <- c(
  "Merritt Island" = "merritt",
  "SL"             = "sl",
  "CBC"            = "cbc",
  "SBC"            = "sbc",
  "Archbold"       = "archbold",
  "Ocala"          = "ocala"
)

# colors
cluster_colors <- c(
  "Merritt Island" = "#d62728",
  "SL"             = "royalblue1",
  "CBC"            = "navy",
  "SBC"            = "chartreuse3",
  "Archbold"       = "mediumorchid4",
  "Ocala"          = "darkorange"
)

# generate significance letters automatically
get_significance_letters <- function(pairwise_result, groups) {
  pmat <- pairwise_result$p.value
  
  # create full symmetric matrix
  full_mat <- matrix(
    1,
    nrow = length(groups),
    ncol = length(groups),
    dimnames = list(groups, groups)
  )
  
  for (i in rownames(pmat)) {
    for (j in colnames(pmat)) {
      
      if (!is.na(pmat[i, j])) {
        full_mat[i, j] <- pmat[i, j]
        full_mat[j, i] <- pmat[i, j]
      }
    }
  }
  
  diag(full_mat) <- 1
  
  letters <- multcompLetters(
    full_mat,
    threshold = 0.05
  )$Letters
  
  data.frame(
    cluster = names(letters),
    label = letters,
    stringsAsFactors = FALSE
  )
}

########## NUCLEOTIDE DIVERSITY (Pi) ##########

# read and combine pi files
# non-overlapping 50-kb windows estimated before LD pruning
pi_data <- bind_rows(
  lapply(clusters, function(cluster) {
    file <- file.path(input_dir, paste0(file_names[cluster], ".windowed.pi"))
    dat <- read.table(file, header = TRUE)
    dat$cluster <- cluster
    dat
  })
)

pi_data$cluster <- factor(pi_data$cluster, levels = clusters)

# filter windows
pi_filtered <- pi_data %>%
  filter(N_VARIANTS >= min_variants, is.finite(PI))

# summary statistics
pi_summary <- pi_filtered %>%
  group_by(cluster) %>%
  summarise(
    mean_PI   = mean(PI),
    median_PI = median(PI),
    sd_PI     = sd(PI),
    n_windows = n(),
    se_PI     = sd_PI / sqrt(n_windows),
    .groups = "drop"
  )

print(pi_summary)
# save summary
write.table(
  pi_summary,
  file.path(output_dir, "pi_summary.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# overall significance test
pi_kruskal <- kruskal.test(PI ~ cluster, data = pi_filtered)
print(pi_kruskal)
capture.output(pi_kruskal,
               file = file.path(output_dir, "pi_kruskal_wallis.txt"))

# pairwise comparisons if the overall test is significant
if (pi_kruskal$p.value < 0.05) {
  pi_pairwise <- pairwise.wilcox.test(
    pi_filtered$PI, pi_filtered$cluster,
    p.adjust.method = "bonferroni", exact = FALSE
  )
  print(pi_pairwise)
  write.table(
    pi_pairwise$p.value,
    file.path(output_dir, "pi_pairwise_wilcoxon.txt"),
    sep = "\t",
    row.names = TRUE,
    quote = FALSE,
    col.names = NA
  )
  # generate significance letters automatically
  pi_letters <- get_significance_letters(pi_pairwise, clusters)
} else {
  pi_pairwise <- NULL
  writeLines("Pairwise tests not performed: Kruskal-Wallis test was not significant.",
             file.path(output_dir, "pi_pairwise_wilcoxon.txt"))
  # no significance letters if pairwise tests were not performed
  pi_letters <- data.frame(cluster = character(), label = character())
}
print(pi_letters)
write.table(
  pi_letters,
  file.path(output_dir, "pi_significance_letters.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

########## HETEROZYGOSITY ##########

# read and combine heterozygosity files
# estimated after LD pruning
het_data <- bind_rows(
  lapply(clusters, function(cluster) {
    file <- file.path(input_dir, paste0(file_names[cluster], ".het"))
    dat <- read.table(file, header = TRUE,
                      colClasses = c(INDV = "character"))
    dat$cluster <- cluster
    dat %>% dplyr::select(INDV, cluster, O.HOM., E.HOM., N_SITES)
  })
)

het_data$cluster <- factor(het_data$cluster, levels = clusters)

# calculate observed and expected heterozygosity
het_data <- het_data %>%
  mutate(
    # Observed heterozygosity
    Ho = (N_SITES - O.HOM.) / N_SITES,
    # Expected heterozygosity
    He = (N_SITES - E.HOM.) / N_SITES
  )

# calculate sample size for each genetic cluster
sample_sizes <- het_data %>%
  group_by(cluster) %>%
  summarise(N = n(), .groups = "drop")

print(sample_sizes)

# correct expected heterozygosity for sampling bias
# He_unbiased = (2N / (2N - 1)) * He
het_data <- het_data %>%
  left_join(sample_sizes, by = "cluster") %>%
  mutate(He_unbiased = (2 * N) / (2 * N - 1) * He)

# summary statistics
het_summary <- het_data %>%
  group_by(cluster) %>%
  summarise(
    sample_size   = first(N),
    mean_Ho       = mean(Ho, na.rm = TRUE),
    sd_Ho         = sd(Ho, na.rm = TRUE),
    se_Ho         = sd_Ho / sqrt(sum(!is.na(Ho))),
    mean_He       = mean(He, na.rm = TRUE),
    sd_He         = sd(He, na.rm = TRUE),
    se_He         = sd_He / sqrt(sum(!is.na(He))),
    mean_He_unbiased = mean(He_unbiased, na.rm = TRUE),
    sd_He_unbiased   = sd(He_unbiased, na.rm = TRUE),
    se_He_unbiased   = sd_He_unbiased / sqrt(sum(!is.na(He_unbiased))),
    .groups = "drop"
  )

print(het_summary)
# save summary
write.table(
  het_summary,
  file.path(output_dir, "heterozygosity_summary.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)
# save individual-level heterozygosity
write.table(
  het_data,
  file.path(output_dir, "heterozygosity_individuals.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# significance test for observed heterozygosity
het_kruskal <- kruskal.test(Ho ~ cluster, data = het_data)
print(het_kruskal)
capture.output(het_kruskal,
               file = file.path(output_dir, "heterozygosity_kruskal_wallis.txt"))

# pairwise comparisons if the overall test is significant
if (het_kruskal$p.value < 0.05) {
  het_pairwise <- pairwise.wilcox.test(
    het_data$Ho, het_data$cluster,
    p.adjust.method = "bonferroni", exact = FALSE
  )
  print(het_pairwise)
  write.table(
    het_pairwise$p.value,
    file.path(output_dir, "heterozygosity_pairwise_wilcoxon.txt"),
    sep = "\t",
    row.names = TRUE,
    quote = FALSE,
    col.names = NA
  )
  # generate significance letters automatically
  het_letters <- get_significance_letters(het_pairwise, clusters)
} else {
  het_pairwise <- NULL
  writeLines("Pairwise tests not performed: Kruskal-Wallis test was not significant.",
             file.path(output_dir, "heterozygosity_pairwise_wilcoxon.txt"))
  het_letters <- data.frame(cluster = character(), label = character())
}
print(het_letters)
write.table(
  het_letters,
  file.path(output_dir, "heterozygosity_significance_letters.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

########## SEQUENCING COVERAGE ##########

# read individual-level sequencing coverage
coverage_data <- read.csv(
  file.path(input_dir, "coverage_per_individual.csv"),
  header = TRUE,
  stringsAsFactors = FALSE,
  colClasses = c(Sample_ID = "character")
)

# keep required columns
coverage_subset <- coverage_data %>%
  transmute(IID = Sample_ID, coverage = Final_Coverage_X)

# add coverage to heterozygosity data
het_coverage <- het_data %>%
  dplyr::select(IID = INDV, cluster, Ho, He, He_unbiased) %>%
  left_join(coverage_subset, by = "IID")

# summary statistics for sequencing coverage
coverage_summary <- het_coverage %>%
  group_by(cluster) %>%
  summarise(
    N = n(),
    mean_coverage = mean(coverage, na.rm = TRUE),
    sd_coverage = sd(coverage, na.rm = TRUE),
    median_coverage = median(coverage, na.rm = TRUE),
    min_coverage = min(coverage, na.rm = TRUE),
    max_coverage = max(coverage, na.rm = TRUE),
    .groups = "drop"
  )

print(coverage_summary)
write.table(
  coverage_summary,
  file.path(output_dir, "coverage_summary_heterozygosity.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)
write.table(
  het_coverage,
  file.path(output_dir, "heterozygosity_coverage.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# keep complete observations
ho_cov <- het_coverage %>%
  filter(is.finite(Ho), is.finite(coverage))

# calculate the mean coverage of individuals used for Ho analysis
mean_coverage_Ho <- mean(ho_cov$coverage)

# center coverage around the mean
ho_cov <- ho_cov %>%
  mutate(coverage_c = coverage - mean_coverage_Ho)

cat("Mean coverage for Ho analysis =", mean_coverage_Ho, "\n")
write.table(
  data.frame(N = nrow(ho_cov), mean_coverage_Ho = mean_coverage_Ho),
  file.path(output_dir, "Ho_coverage_reference.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

########## Ho COVERAGE IMPACT ##########

# overall Spearman correlation
spearman_Ho_overall <- cor.test(
  ho_cov$Ho, ho_cov$coverage,
  method = "spearman", exact = FALSE
)
print(spearman_Ho_overall)
capture.output(spearman_Ho_overall,
               file = file.path(output_dir, "Ho_coverage_spearman_overall.txt"))

# Spearman correlation within each cluster
spearman_Ho_cluster <- ho_cov %>%
  group_by(cluster) %>%
  filter(n() >= 3) %>%
  summarise(
    N = n(),
    
    rho = cor(
      Ho,
      coverage,
      method = "spearman"
    ),
    
    p_value = cor.test(
      Ho,
      coverage,
      method = "spearman",
      exact = FALSE
    )$p.value,
    
    .groups = "drop"
  )

print(spearman_Ho_cluster)
write.table(
  spearman_Ho_cluster,
  file.path(output_dir, "Ho_coverage_spearman_by_cluster.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# interaction model
model_Ho <- lm(Ho ~ coverage_c * cluster, data = ho_cov)

print(summary(model_Ho))
capture.output(summary(model_Ho),
               file = file.path(output_dir, "Ho_coverage_model_summary.txt"))

# test interaction
drop1_Ho <- drop1(model_Ho, test = "F")
print(drop1_Ho)
write.table(
  as.data.frame(drop1_Ho),
  file.path(output_dir, "Ho_coverage_interaction_test.txt"),
  sep = "\t",
  row.names = TRUE,
  quote = FALSE,
  col.names = NA
)

# coverage slopes by cluster
slopes_Ho <- emtrends(model_Ho, ~ cluster, var = "coverage_c")
print(slopes_Ho)
write.table(
  as.data.frame(slopes_Ho),
  file.path(output_dir, "Ho_coverage_slopes_by_cluster.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# compare coverage slopes
slope_pairs_Ho <- pairs(slopes_Ho, adjust = "tukey")
print(slope_pairs_Ho)
write.table(
  as.data.frame(slope_pairs_Ho),
  file.path(output_dir, "Ho_coverage_slope_pairwise.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

########## COVERAGE-ADJUSTED Ho ##########

# convert cluster-specific slopes to dataframe
slopes_Ho_df <- as.data.frame(slopes_Ho) %>%
  dplyr::select(cluster, coverage_c.trend) %>%
  rename(Ho_coverage_slope = coverage_c.trend)

# add slope to each individual and adjust Ho
ho_cov_adjusted <- ho_cov %>%
  left_join(slopes_Ho_df, by = "cluster") %>%
  mutate(Ho_adjusted = Ho - Ho_coverage_slope * coverage_c)

# save individual-level adjusted values
write.table(
  ho_cov_adjusted,
  file.path(output_dir, "Ho_individual_coverage_adjusted.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# summary statistics
Ho_adjusted_summary <- ho_cov_adjusted %>%
  group_by(cluster) %>%
  summarise(
    N = n(),
    mean_Ho_adjusted   = mean(Ho_adjusted, na.rm = TRUE),
    median_Ho_adjusted = median(Ho_adjusted, na.rm = TRUE),
    sd_Ho_adjusted     = sd(Ho_adjusted, na.rm = TRUE),
    se_Ho_adjusted     = sd_Ho_adjusted / sqrt(N),
    .groups = "drop"
  )

print(Ho_adjusted_summary)
write.table(
  Ho_adjusted_summary,
  file.path(output_dir, "Ho_coverage_adjusted_cluster_means_summary.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# estimated marginal means at mean coverage
emm_Ho <- emmeans(model_Ho, ~ cluster, at = list(coverage_c = 0))
print(emm_Ho)
write.table(
  as.data.frame(emm_Ho),
  file.path(output_dir, "Ho_coverage_adjusted_cluster_means.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# pairwise comparisons with Tukey correction
pairs_Ho <- pairs(emm_Ho, adjust = "tukey")
print(pairs_Ho)
write.table(
  as.data.frame(pairs_Ho),
  file.path(output_dir, "Ho_coverage_adjusted_pairwise_tukey.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# generate significance letters for adjusted Ho
ho_pairs_df <- as.data.frame(pairs_Ho)
ho_pvalues <- ho_pairs_df$p.value
names(ho_pvalues) <- gsub(" - ", "-", ho_pairs_df$contrast, fixed = TRUE)

ho_letters_vec <- multcompLetters(ho_pvalues, threshold = 0.05)$Letters
ho_letters_box <- data.frame(
  cluster = names(ho_letters_vec),
  label = unname(ho_letters_vec)
)

print(ho_letters_box)
write.table(
  ho_letters_box,
  file.path(output_dir, "Ho_coverage_adjusted_significance_letters.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

########## PREPARE SIGNIFICANCE LETTER POSITIONS ##########

# put letters slightly above the highest observed value

pi_range <- range(pi_filtered$PI, na.rm = TRUE)
pi_letter_y <- pi_range[2] + 0.05 * diff(pi_range)
pi_letters$y <- rep(pi_letter_y, nrow(pi_letters))

het_range <- range(het_data$Ho, na.rm = TRUE)
het_letter_y <- het_range[2] + 0.05 * diff(het_range)
het_letters$y <- rep(het_letter_y, nrow(het_letters))

ho_range_adjusted <- range(ho_cov_adjusted$Ho_adjusted, na.rm = TRUE)
ho_letters_box$y <- ho_range_adjusted[2] + 0.05 * diff(ho_range_adjusted)

# make sure order is consistent
pi_letters$cluster <- factor(pi_letters$cluster, levels = clusters)
het_letters$cluster <- factor(het_letters$cluster, levels = clusters)
ho_letters_box$cluster <- factor(ho_letters_box$cluster, levels = clusters)

########## PLOTS ##########

# common theme
base_theme <- theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    plot.title = element_text(size = 16, face = "bold", hjust = 0),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14),
    legend.position = "none"
  )

# plot a: nucleotide diversity (not adjusted for coverage)
pa_adjusted_box <- ggplot(pi_filtered, aes(x = cluster, y = PI, fill = cluster)) +
  geom_boxplot() +
  geom_text(data = pi_letters, aes(x = cluster, y = y, label = label),
            inherit.aes = FALSE, size = 5, fontface = "bold") +
  scale_fill_manual(values = cluster_colors) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
  labs(
    title = expression(bold("(a) Nucleotide Diversity (" * pi * ") Across Genetic Clusters")),
    y = expression("Nucleotide Diversity (" * italic(pi) * ")"),
    x = ""
  ) +
  base_theme +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

# plot b: observed heterozygosity
pb <- ggplot(het_data, aes(x = cluster, y = Ho, fill = cluster)) +
  geom_boxplot() +
  geom_text(data = het_letters, aes(x = cluster, y = y, label = label),
            inherit.aes = FALSE, size = 5, fontface = "bold") +
  scale_fill_manual(values = cluster_colors) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
  labs(
    title = expression(bold("(b) Observed Heterozygosity (") *
                         bolditalic(H)[o] * bold(") Across Genetic Clusters")),
    y = expression("Observed Heterozygosity (" * italic(H)[o] * ")"),
    x = "Genetic Cluster"
  ) +
  base_theme

# plot b: coverage-adjusted observed heterozygosity
pb_adjusted_box <- ggplot(
  ho_cov_adjusted, aes(x = cluster, y = Ho_adjusted, fill = cluster)
) +
  geom_boxplot() +
  geom_text(data = ho_letters_box, aes(x = cluster, y = y, label = label),
            inherit.aes = FALSE, size = 5, fontface = "bold") +
  scale_fill_manual(values = cluster_colors) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
  labs(
    title = expression(bold("(b) Coverage-Adjusted Observed Heterozygosity (") *
                         bolditalic(H)[o] * bold(")")),
    x = "Genetic Cluster",
    y = expression("Coverage-Adjusted " * italic(H)[o])
  ) +
  base_theme

# combine diversity plots
# keep pa_adjusted_box and pb_adjusted_box for the quartet plot
pab <- pa_adjusted_box / pb
pab_adjusted <- pa_adjusted_box / pb_adjusted_box

# save
ggsave(
  file.path(output_dir, "pi_heterozygosity.pdf"),
  pab,
  width = 12,
  height = 8,
  units = "in"
)

ggsave(
  file.path(output_dir, "pi_heterozygosity.png"),
  pab,
  width = 12,
  height = 8,
  units = "in",
  dpi = 600
)

ggsave(
  file.path(output_dir, "pi_heterozygosity.svg"),
  pab,
  width = 12,
  height = 8,
  units = "in",
  device = svglite::svglite
)
ggsave(
  file.path(output_dir, "pi_heterozygosity_coverage_adjusted.pdf"),
  pab_adjusted,
  width = 12,
  height = 8,
  units = "in"
)

ggsave(
  file.path(output_dir, "pi_heterozygosity_coverage_adjusted.png"),
  pab_adjusted,
  width = 12,
  height = 8,
  units = "in",
  dpi = 600
)

ggsave(
  file.path(output_dir, "pi_heterozygosity_coverage_adjusted.svg"),
  pab_adjusted,
  width = 12,
  height = 8,
  units = "in",
  device = svglite::svglite
)

########## COVERAGE PLOTS ##########

# common plot theme
coverage_theme <- theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  )

# plot Ho vs coverage
p_coverage_Ho <- ggplot(ho_cov, aes(x = coverage, y = Ho, color = cluster)) +
  geom_point(size = 2.5, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.8) +
  geom_smooth(
    data = ho_cov, mapping = aes(x = coverage, y = Ho, group = 1),
    inherit.aes = FALSE, method = "lm", se = TRUE,
    color = "black", linewidth = 1.2
  ) +
  scale_color_manual(values = cluster_colors) +
  labs(
    x = "Mean sequencing coverage (\u00d7)",
    y = expression("Observed Heterozygosity (" * italic(H)[o] * ")"),
    color = "Genetic Cluster"
  ) +
  coverage_theme

# faceted Ho vs coverage by cluster
p_coverage_Ho_facet <- ggplot(ho_cov, aes(x = coverage, y = Ho)) +
  geom_point(size = 2.5, alpha = 0.8) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.8) +
  facet_wrap(~ cluster, scales = "free_x") +
  labs(
    x = "Mean sequencing coverage (\u00d7)",
    y = expression("Observed Heterozygosity (" * italic(H)[o] * ")")
  ) +
  coverage_theme

# save
ggsave(
  file.path(output_dir, "Ho_vs_coverage.pdf"),
  p_coverage_Ho,
  width = 8,
  height = 6,
  units = "in"
)

ggsave(
  file.path(output_dir, "Ho_vs_coverage.png"),
  p_coverage_Ho,
  width = 8,
  height = 6,
  units = "in",
  dpi = 600
)

ggsave(
  file.path(output_dir, "Ho_vs_coverage.svg"),
  p_coverage_Ho,
  width = 8,
  height = 6,
  units = "in",
  device = svglite::svglite
)
ggsave(
  file.path(output_dir, "Ho_vs_coverage_by_cluster.pdf"),
  p_coverage_Ho_facet,
  width = 10,
  height = 7,
  units = "in"
)

ggsave(
  file.path(output_dir, "Ho_vs_coverage_by_cluster.png"),
  p_coverage_Ho_facet,
  width = 10,
  height = 7,
  units = "in",
  dpi = 600
)

ggsave(
  file.path(output_dir, "Ho_vs_coverage_by_cluster.svg"),
  p_coverage_Ho_facet,
  width = 10,
  height = 7,
  units = "in",
  device = svglite::svglite
)
