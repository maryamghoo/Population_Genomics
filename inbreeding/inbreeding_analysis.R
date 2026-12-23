library(dplyr)        # data manipulation and dataframe processing
library(ggplot2)      # plotting
library(patchwork)    # combine plots into one figure
library(multcompView) # generate significance letters from pairwise tests
library(emmeans)      # estimated marginal means and coverage slopes
library(svglite)      # save svg figures
library(ppcor)        # partial correlation

# set paths
input_dir  <- "r_data"
output_dir <- "r_results"

# creates r_results folder if it does not exist
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# callable genome size in Mb
callable_genome_mb <- 927.28

# genetic clusters in desired plotting order
clusters <- c(
  "Merritt Island",
  "SL",
  "CBC",
  "SBC",
  "Archbold",
  "Ocala"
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


########## Helper Function ##########

# generate significance letters automatically
get_significance_letters <- function(pairwise_result, groups) {
  pmat <- pairwise_result$p.value
  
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


########## FIS ##########

# read and combine vcftools --het files
f_data <- bind_rows(
  lapply(clusters, function(cluster) {
    file <- file.path(
      input_dir,
      paste0(file_names[cluster], "_f.het")
    )
    
    dat <- read.table(
      file,
      header = TRUE
    )
    
    dat$cluster <- cluster
    
    dat
  })
)

# rename individual ID column
f_data <- f_data %>%
  rename(IID = INDV)

# set cluster order
f_data$cluster <- factor(
  f_data$cluster,
  levels = clusters
)

# summary statistics
fis_summary <- f_data %>%
  group_by(cluster) %>%
  summarise(
    mean_F = mean(F, na.rm = TRUE),
    SE_F = sd(F, na.rm = TRUE) / sqrt(sum(!is.na(F))),
    median_F = median(F, na.rm = TRUE),
    min_F = min(F, na.rm = TRUE),
    max_F = max(F, na.rm = TRUE),
    sd_F = sd(F, na.rm = TRUE),
    n = sum(!is.na(F)),
    .groups = "drop"
  )

print(fis_summary)

write.table(
  fis_summary,
  file.path(output_dir, "fis_summary.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# overall significance test
fis_kruskal <- kruskal.test(
  F ~ cluster,
  data = f_data
)

print(fis_kruskal)

capture.output(
  fis_kruskal,
  file = file.path(output_dir, "fis_kruskal_wallis.txt")
)

# pairwise comparisons
fis_pairwise <- pairwise.wilcox.test(
  f_data$F,
  f_data$cluster,
  p.adjust.method = "bonferroni",
  exact = FALSE
)

print(fis_pairwise)

write.table(
  fis_pairwise$p.value,
  file.path(output_dir, "fis_pairwise_wilcoxon.txt"),
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

# generate significance letters
fis_letters <- get_significance_letters(
  fis_pairwise,
  clusters
)

print(fis_letters)

write.table(
  fis_letters,
  file.path(output_dir, "fis_significance_letters.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# test whether F differs from zero within each cluster
fis_zero_test <- f_data %>%
  group_by(cluster) %>%
  summarise(
    p_value = wilcox.test(F, mu = 0)$p.value,
    median_F = median(F, na.rm = TRUE),
    n = sum(!is.na(F)),
    .groups = "drop"
  ) %>%
  mutate(
    p_adj = p.adjust(
      p_value,
      method = "bonferroni"
    )
  )

print(fis_zero_test)

write.table(
  fis_zero_test,
  file.path(output_dir, "fis_zero_test.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)


########## FROH ##########

# read individual-level PLINK ROH summary
roh_indiv <- read.csv(
  file.path(
    input_dir,
    "roh.hom.indiv.csv"
  )
)

# set cluster order
roh_indiv$cluster <- factor(
  roh_indiv$cluster,
  levels = clusters
)

# convert total ROH length from kb to Mb
# and calculate FROH
roh_indiv <- roh_indiv %>%
  mutate(
    MB = KB / 1000,
    FROH = MB / callable_genome_mb
  )

# summary statistics
froh_summary <- roh_indiv %>%
  group_by(cluster) %>%
  summarise(
    mean_FROH = mean(FROH, na.rm = TRUE),
    median_FROH = median(FROH, na.rm = TRUE),
    min_FROH = min(FROH, na.rm = TRUE),
    max_FROH = max(FROH, na.rm = TRUE),
    sd_FROH = sd(FROH, na.rm = TRUE),
    n = sum(!is.na(FROH)),
    se_FROH = sd_FROH / sqrt(n),
    .groups = "drop"
  )

print(froh_summary)

write.table(
  froh_summary,
  file.path(output_dir, "froh_summary.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# overall significance test
froh_kruskal <- kruskal.test(
  FROH ~ cluster,
  data = roh_indiv
)

print(froh_kruskal)

capture.output(
  froh_kruskal,
  file = file.path(output_dir, "froh_kruskal_wallis.txt")
)

# pairwise comparisons
froh_pairwise <- pairwise.wilcox.test(
  roh_indiv$FROH,
  roh_indiv$cluster,
  p.adjust.method = "bonferroni",
  exact = FALSE
)

print(froh_pairwise)

write.table(
  froh_pairwise$p.value,
  file.path(output_dir, "froh_pairwise_wilcoxon.txt"),
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

# generate significance letters
froh_letters <- get_significance_letters(
  froh_pairwise,
  clusters
)

print(froh_letters)

write.table(
  froh_letters,
  file.path(output_dir, "froh_significance_letters.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)


########## Prepare significance letters position ##########

# FIS letters
fis_range <- range(
  f_data$F,
  na.rm = TRUE
)

fis_letter_y <- fis_range[2] +
  0.05 * diff(fis_range)

fis_letters$y <- fis_letter_y

fis_letters$cluster <- factor(
  fis_letters$cluster,
  levels = clusters
)

# FROH letters
froh_range <- range(
  roh_indiv$FROH,
  na.rm = TRUE
)

froh_letter_y <- froh_range[2] +
  0.05 * diff(froh_range)

froh_letters$y <- froh_letter_y

froh_letters$cluster <- factor(
  froh_letters$cluster,
  levels = clusters
)


########## FIS and FROH plot ##########

# common plot theme
base_theme <- theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 1
    ),
    
    plot.title = element_text(
      size = 16,
      face = "bold",
      hjust = 0
    ),
    
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 13),
    
    legend.position = "none"
  )


# plot a: FIS
p_fis <- ggplot(
  f_data,
  aes(
    x = cluster,
    y = F,
    fill = cluster
  )
) +
  
  geom_boxplot() +
  
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.6,
    color = "black"
  ) +
  
  geom_text(
    data = fis_letters,
    aes(
      x = cluster,
      y = y,
      label = label
    ),
    inherit.aes = FALSE,
    size = 5,
    fontface = "bold"
  ) +
  
  scale_fill_manual(
    values = cluster_colors
  ) +
  
  scale_y_continuous(
    expand = expansion(
      mult = c(0.02, 0.12)
    )
  ) +
  
  labs(
    title = expression(
      "(a) Inbreeding Coefficient (" *
        italic(F)[IS] *
        ") Across Genetic Clusters"
    ),
    x = "",
    y = expression(
      "Inbreeding Coefficient (" *
        italic(F)[IS] *
        ")"
    )
  ) +
  
  base_theme +
  
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  )


# plot b: FROH
p_froh <- ggplot(
  roh_indiv,
  aes(
    x = cluster,
    y = FROH,
    fill = cluster
  )
) +
  
  geom_boxplot(
    alpha = 0.7,
    outlier.shape = NA
  ) +
  
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.6,
    color = "black"
  ) +
  
  geom_jitter(
    width = 0.2,
    size = 1.5,
    alpha = 0.6
  ) +
  
  geom_text(
    data = froh_letters,
    aes(
      x = cluster,
      y = y,
      label = label
    ),
    inherit.aes = FALSE,
    size = 5,
    fontface = "bold"
  ) +
  
  scale_fill_manual(
    values = cluster_colors
  ) +
  
  scale_y_continuous(
    expand = expansion(
      mult = c(0.02, 0.12)
    )
  ) +
  
  labs(
    title = expression(
      "(b) Inbreeding Coefficient (" *
        italic(F)[ROH] *
        ") Across Genetic Clusters"
    ),
    x = "Genetic Cluster",
    y = expression(
      "Inbreeding Coefficient (" *
        italic(F)[ROH] *
        ")"
    )
  ) +
  
  base_theme


# combine plots
combined_plot <- p_fis / p_froh
combined_plot

# save plots
ggsave(
  file.path(
    output_dir,
    "fis_froh.pdf"
  ),
  combined_plot,
  width = 10,
  height = 8,
  units = "in"
)

ggsave(
  file.path(
    output_dir,
    "fis_froh.png"
  ),
  combined_plot,
  width = 10,
  height = 8,
  units = "in",
  dpi = 600
)

ggsave(
  file.path(
    output_dir,
    "fis_froh.svg"
  ),
  combined_plot,
  width = 10,
  height = 8,
  units = "in"
)


########## ROH summary statistics ##########

# read segment-level PLINK ROH data
roh_data <- read.csv(
  file.path(
    input_dir,
    "roh.hom.csv"
  )
)

# set cluster order
roh_data$cluster <- factor(
  roh_data$cluster,
  levels = clusters
)

# convert ROH length from kb to Mb
roh_data <- roh_data %>%
  mutate(
    MB = KB / 1000
  )

# summarize ROH segments by cluster
roh_summary <- roh_data %>%
  group_by(cluster) %>%
  summarise(
    total_roh_length_kb = sum(KB, na.rm = TRUE),
    total_roh_segments = n(),
    average_roh_length_kb = mean(KB, na.rm = TRUE),
    .groups = "drop"
  )

print(roh_summary)

write.table(
  roh_summary,
  file.path(output_dir, "roh_summary.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)


########## ROH length distribution ##########

# assign ROH segments to length categories
roh_length_data <- roh_data %>%
  filter(MB >= 1) %>%
  mutate(
    length_class = cut(
      MB,
      breaks = c(1:10, Inf),
      labels = c(
        "1–2 Mb",
        "2–3 Mb",
        "3–4 Mb",
        "4–5 Mb",
        "5–6 Mb",
        "6–7 Mb",
        "7–8 Mb",
        "8–9 Mb",
        "9–10 Mb",
        ">10 Mb"
      ),
      include.lowest = TRUE
    )
  )

# calculate proportion of ROH segments in each length category
roh_length_summary <- roh_length_data %>%
  count(
    cluster,
    length_class,
    .drop = FALSE
  ) %>%
  group_by(cluster) %>%
  mutate(
    proportion = n / sum(n)
  ) %>%
  ungroup()

print(roh_length_summary)

write.table(
  roh_length_summary,
  file.path(
    output_dir,
    "roh_length_distribution.txt"
  ),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# plot ROH length distribution
roh_length_distribution <- ggplot(
  roh_length_summary,
  aes(
    x = length_class,
    y = proportion,
    fill = cluster
  )
) +
  
  geom_col(
    position = "dodge",
    color = "black"
  ) +
  
  scale_fill_manual(
    values = cluster_colors
  ) +
  
  labs(
    x = "ROH Length",
    y = "Proportion of ROH Segments per Genetic Cluster",
    fill = "Genetic Cluster"
  ) +
  
  theme_light() +
  
  theme(
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 16),
    axis.title = element_text(size = 18),
    
    panel.grid = element_blank(),
    panel.background = element_blank(),
    
    axis.line = element_line(
      color = "black"
    ),
    
    legend.position = c(0.98, 0.98),
    legend.justification = c(1, 1),
    legend.background = element_rect(
      fill = "white",
      color = "black"
    ),
    
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 14)
  )

roh_length_distribution

# save ROH length distribution
ggsave(
  file.path(
    output_dir,
    "roh_length_distribution.png"
  ),
  roh_length_distribution,
  width = 10,
  height = 6,
  dpi = 600
)

ggsave(
  file.path(
    output_dir,
    "roh_length_distribution.pdf"
  ),
  roh_length_distribution,
  width = 10,
  height = 6
)


ggsave(
  file.path(
    output_dir,
    "roh_length_distribution.svg"
  ),
  roh_length_distribution,
  device = svglite,
  width = 10,
  height = 6
)


########## Distribution of ROH across chromosomes ##########

# read ROH data containing chromosome information
roh_chr <- read.csv(
  file.path(
    input_dir,
    "roh.hom_chr.csv"
  )
)

# chromosome order
chromosomes <- c(
  "1", "1A", "2", "3", "4", "4A",
  "5", "6", "7", "8", "9", "10",
  "11", "12", "13", "14", "15",
  "17", "18", "19", "20", "21",
  "22", "23", "24", "26", "27", "28", "30", "31"
)

# set factor order
roh_chr$cluster <- factor(
  roh_chr$cluster,
  levels = clusters
)

roh_chr$CHR_NUM <- factor(
  roh_chr$CHR_NUM,
  levels = chromosomes
)

# count ROH segments by chromosome and cluster
roh_chr_summary <- roh_chr %>%
  group_by(
    cluster,
    CHR_NUM
  ) %>%
  
  summarise(
    n_segments = n(),
    .groups = "drop"
  )

print(roh_chr_summary)
    
write.table(
  roh_chr_summary,
  file.path(
    output_dir,
    "roh_chromosome_distribution.txt"
  ),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# plot
p_roh_chr <- ggplot(
  roh_chr_summary,
  aes(
    x = CHR_NUM,
    y = n_segments,
    fill = cluster
  )
) +
  
  geom_col(
    position = "stack",
    color = "black",
    alpha = 0.7
  ) +
  
  scale_fill_manual(
    values = cluster_colors
  ) +
  
  labs(
    title = "Distribution of ROH Segments Across the Genome",
    x = "Chromosome Number",
    y = "Number of ROH Segments",
    fill = "Genetic Cluster"
  ) +
  
  theme_minimal() +
  
  theme(
    panel.grid = element_blank(),
    
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 1
    ),
    
    plot.title = element_text(
      hjust = 0.5,
      size = 16,
      face = "bold"
    ),
    
    axis.title = element_text(size = 14),
    
    axis.text.x = element_text(
      size = 12,
      angle = 45,
      hjust = 1
    ),
    
    axis.text.y = element_text(size = 12),
    
    legend.title = element_text(
      size = 14,
      face = "bold"
    ),
    
    legend.text = element_text(size = 12)
  )

p_roh_chr

# save
ggsave(
  file.path(
    output_dir,
    "roh_seg_distribution.png"
  ),
  p_roh_chr,
  width = 10,
  height = 6,
  dpi = 600
)

ggsave(
  file.path(
    output_dir,
    "roh_seg_distribution.pdf"
  ),
  p_roh_chr,
  width = 10,
  height = 6
)

########## Prepare combined inbreeding data ##########

# keep required columns
fis_subset <- f_data %>%
  dplyr::select(
    IID,
    F
  )

froh_subset <- roh_indiv %>%
  dplyr::select(
    IID,
    FROH,
    cluster,
    location
  )

# merge FIS and FROH
inbreeding_data <- full_join(
  fis_subset,
  froh_subset,
  by = "IID"
)

# save combined data
write.csv(
  inbreeding_data,
  file.path(
    output_dir,
    "inbreeding_data.csv"
  ),
  row.names = FALSE
)


########## FIS and FROH correlation ##########

# overall Spearman correlation
overall_corr <- cor.test(
  inbreeding_data$F,
  inbreeding_data$FROH,
  method = "spearman",
  exact = FALSE
)

print(overall_corr)

capture.output(
  overall_corr,
  file = file.path(
    output_dir,
    "fis_froh_correlation.txt"
  )
)

# Spearman correlation within each cluster
cluster_corr <- inbreeding_data %>%
  group_by(cluster) %>%
  summarise(
    rho = cor(
      F,
      FROH,
      method = "spearman",
      use = "complete.obs"
    ),
    
    p_value = cor.test(
      F,
      FROH,
      method = "spearman",
      exact = FALSE
    )$p.value,
    
    n = sum(
      complete.cases(
        F,
        FROH
      )
    ),
    
    .groups = "drop"
  )

print(cluster_corr)

write.table(
  cluster_corr,
  file.path(
    output_dir,
    "fis_froh_correlation_by_cluster.txt"
  ),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)


########## Correlation plot ##########

# prepare labels for cluster-specific correlations
cluster_stats <- cluster_corr %>%
  mutate(
    label = paste0(
      "ρ = ",
      round(rho, 2),
      ", p = ",
      format.pval(
        p_value,
        digits = 2,
        eps = 0.001
      )
    )
  )

# overall correlation label
overall_label <- paste0(
  "Overall: ρ = ",
  round(
    unname(overall_corr$estimate),
    2
  ),
  ", p = ",
  format.pval(
    overall_corr$p.value,
    digits = 2,
    eps = 0.001
  )
)

# order labels
cluster_stats$cluster <- factor(
  cluster_stats$cluster,
  levels = clusters
)

cluster_stats <- cluster_stats %>%
  arrange(cluster)

# correlation plot
p_corr <- ggplot(
  inbreeding_data,
  aes(
    x = F,
    y = FROH,
    color = cluster
  )
) +
  
  geom_point(
    alpha = 0.6,
    size = 2
  ) +
  
  # cluster-specific trend lines
  geom_smooth(
    method = "lm",
    se = FALSE,
    linewidth = 1.2
  ) +
  
  # overall trend line
  geom_smooth(
    aes(group = 1),
    method = "lm",
    color = "black",
    se = FALSE,
    linewidth = 1.2,
    linetype = "dashed"
  ) +
  
  scale_color_manual(
    values = cluster_colors
  ) +
  
  annotate(
    "text",
    x = -Inf,
    y = Inf,
    label = overall_label,
    hjust = -0.1,
    vjust = 2,
    size = 4.5,
    fontface = "bold",
    color = "black"
  ) +
  
  geom_text(
    data = cluster_stats,
    aes(
      x = -Inf,
      y = Inf,
      label = label,
      color = cluster
    ),
    inherit.aes = FALSE,
    hjust = -0.1,
    vjust = seq(
      4,
      by = 1.2,
      length.out = nrow(cluster_stats)
    ),
    size = 4,
    show.legend = FALSE
  ) +
  
  labs(
    x = expression(
      italic(F)[IS]
    ),
    y = expression(
      italic(F)[ROH]
    ),
    color = "Genetic Cluster"
  ) +
  
  theme_minimal(
    base_size = 14
  ) +
  
  theme(
    panel.grid = element_blank(),
    
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 1
    )
  )

p_corr

# save correlation plot
ggsave(
  file.path(
    output_dir,
    "fis_froh_correlation.pdf"
  ),
  p_corr,
  width = 8,
  height = 6,
  units = "in"
)

ggsave(
  file.path(
    output_dir,
    "fis_froh_correlation.png"
  ),
  p_corr,
  width = 8,
  height = 6,
  units = "in",
  dpi = 600
)


########## Sequencing coverage ##########

# read individual-level sequencing coverage
coverage_data <- read.csv(
  file.path(input_dir, "coverage_per_individual.csv"),
  header = TRUE,
  stringsAsFactors = FALSE
)

# keep required columns
coverage_subset <- coverage_data %>%
  dplyr::select(
    Sample_ID,
    Final_Coverage_X
  ) %>%
  rename(
    IID = Sample_ID,
    coverage = Final_Coverage_X
  )

# add coverage to inbreeding data
all_genetic_data <- inbreeding_data %>%
  left_join(
    coverage_subset,
    by = "IID"
  ) %>%
  dplyr::select(
    IID,
    cluster,
    location,
    coverage,
    F,
    FROH
  )

# set cluster order
all_genetic_data$cluster <- factor(
  all_genetic_data$cluster,
  levels = clusters
)

# summary statistics for sequencing coverage
coverage_summary <- all_genetic_data %>%
  group_by(cluster) %>%
  summarise(
    N = n(),
    mean_coverage = mean(coverage),
    sd_coverage = sd(coverage),
    median_coverage = median(coverage),
    min_coverage = min(coverage),
    max_coverage = max(coverage),
    .groups = "drop"
  )

print(coverage_summary)

write.table(
  coverage_summary,
  file.path(output_dir, "coverage_summary_inbreeding.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

write.table(
  all_genetic_data,
  file.path(output_dir, "inbreeding_coverage.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# common plot theme
coverage_theme <- theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 1
    )
  )


########## FIS coverage impact ##########

f_cov <- all_genetic_data %>%
  filter(
    !is.na(F),
    !is.na(coverage)
  ) %>%
  mutate(
    coverage_c = coverage - mean(coverage)
  )

mean_coverage_F <- mean(f_cov$coverage)

cat("Mean coverage for FIS analysis =", mean_coverage_F, "\n")

write.table(
  data.frame(N = nrow(f_cov), mean_coverage = mean_coverage_F),
  file.path(output_dir, "FIS_coverage_reference.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)


########## PLOT ##########

p_coverage_F <- ggplot(
  f_cov,
  aes(
    x = coverage,
    y = F,
    color = cluster
  )
) +

  geom_point(
    size = 2.5,
    alpha = 0.8
  ) +

  geom_smooth(
    method = "lm",
    se = FALSE,
    linewidth = 0.8
  ) +

  geom_smooth(
    data = f_cov,
    mapping = aes(
      x = coverage,
      y = F,
      group = 1
    ),
    inherit.aes = FALSE,
    method = "lm",
    se = TRUE,
    color = "black",
    linewidth = 1.2
  ) +

  scale_color_manual(
    values = cluster_colors
  ) +

  labs(
    x = "Mean sequencing coverage (×)",
    y = expression(
      "Inbreeding Coefficient (" * italic(F)[IS] * ")"
    ),
    color = "Genetic Cluster"
  ) +

  coverage_theme

print(p_coverage_F)

ggsave(
  file.path(output_dir, "FIS_vs_coverage.png"),
  p_coverage_F,
  width = 8,
  height = 6,
  dpi = 600
)

ggsave(
  file.path(
    output_dir,
    "FIS_vs_coverage.pdf"
  ),
  p_coverage_F,
  width = 8,
  height = 6,
  units = "in"
)

ggsave(
  file.path(
    output_dir,
    "FIS_vs_coverage.svg"
  ),
  p_coverage_F,
  width = 8,
  height = 6,
  units = "in",
  device = svglite
)

########## FACETED FIS VS COVERAGE ##########

p_coverage_F_facet <- ggplot(
  f_cov,
  aes(
    x = coverage,
    y = F
  )
) +

  geom_point(
    size = 2.5,
    alpha = 0.8
  ) +

  geom_smooth(
    method = "lm",
    se = TRUE,
    linewidth = 0.8
  ) +

  facet_wrap(
    ~ cluster,
    scales = "free_x"
  ) +

  labs(
    x = "Mean sequencing coverage (×)",
    y = expression(
      "Inbreeding Coefficient (" * italic(F)[IS] * ")"
    )
  ) +

  coverage_theme

print(p_coverage_F_facet)

ggsave(
  file.path(
    output_dir,
    "FIS_vs_coverage_by_cluster.png"
  ),
  p_coverage_F_facet,
  width = 10,
  height = 7,
  dpi = 600
)

ggsave(
  file.path(
    output_dir,
    "FIS_vs_coverage_by_cluster.pdf"
  ),
  p_coverage_F_facet,
  width = 10,
  height = 7,
  units = "in"
)

ggsave(
  file.path(
    output_dir,
    "FIS_vs_coverage_by_cluster.svg"
  ),
  p_coverage_F_facet,
  width = 10,
  height = 7,
  units = "in",
  device = svglite
)

########## OVERALL SPEARMAN ##########

spearman_F_overall <- cor.test(
  f_cov$F,
  f_cov$coverage,
  method = "spearman",
  exact = FALSE
)

print(spearman_F_overall)

capture.output(
  spearman_F_overall,
  file = file.path(output_dir, "FIS_coverage_spearman_overall.txt")
)


########## SPEARMAN BY CLUSTER ##########

spearman_F_cluster <- f_cov %>%
  group_by(cluster) %>%
  filter(n() >= 3) %>%
  summarise(
    N = n(),

    rho = cor(
      F,
      coverage,
      method = "spearman"
    ),

    p_value = cor.test(
      F,
      coverage,
      method = "spearman",
      exact = FALSE
    )$p.value,

    .groups = "drop"
  )

print(spearman_F_cluster)


write.table(
  spearman_F_cluster,
  file.path(output_dir, "FIS_coverage_spearman_by_cluster.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)


########## INTERACTION MODEL ##########

model_F <- lm(
  F ~ coverage_c * cluster,
  data = f_cov
)

summary(model_F)

capture.output(
  summary(model_F),
  file = file.path(output_dir, "FIS_coverage_model_summary.txt")
)


########## TEST INTERACTION ##########

drop1_F <- drop1(
  model_F,
  test = "F"
)

print(drop1_F)

write.table(
  as.data.frame(drop1_F),
  file.path(output_dir, "FIS_coverage_interaction_test.txt"),
  sep = "\t",
  row.names = TRUE,
  quote = FALSE,
  col.names = NA
)


########## COVERAGE SLOPES BY CLUSTER ##########

slopes_F <- emtrends(
  model_F,
  ~ cluster,
  var = "coverage_c"
)

print(slopes_F)


write.table(
  as.data.frame(slopes_F),
  file.path(output_dir, "FIS_coverage_slopes_by_cluster.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

########## COMPARE COVERAGE SLOPES ##########

slope_pairs_F <- pairs(
  slopes_F,
  adjust = "tukey"
)

print(slope_pairs_F)


write.table(
  as.data.frame(slope_pairs_F),
  file.path(output_dir, "FIS_coverage_slope_pairwise.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

########## INDIVIDUAL-LEVEL COVERAGE-ADJUSTED FIS ##########

slopes_F_df <- as.data.frame(slopes_F) %>%
  dplyr::select(
    cluster,
    coverage_c.trend
  ) %>%
  rename(
    F_coverage_slope = coverage_c.trend
  )

f_cov_adjusted <- f_cov %>%
  left_join(
    slopes_F_df,
    by = "cluster"
  ) %>%
  mutate(
    F_adjusted =
      F -
      F_coverage_slope * coverage_c
  )

# check individual adjusted values
f_cov_adjusted %>%
  dplyr::select(
    IID,
    cluster,
    coverage,
    coverage_c,
    F,
    F_coverage_slope,
    F_adjusted
  )

# save individual-level adjusted values
write.table(
  f_cov_adjusted,
  file.path(
    output_dir,
    "FIS_individual_coverage_adjusted.txt"
  ),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# adjusted summary by cluster
F_adjusted_summary <- f_cov_adjusted %>%
  group_by(cluster) %>%
  summarise(
    N = n(),
    mean_F_adjusted = mean(F_adjusted, na.rm = TRUE),
    median_F_adjusted = median(F_adjusted, na.rm = TRUE),
    sd_F_adjusted = sd(F_adjusted, na.rm = TRUE),
    se_F_adjusted = sd_F_adjusted / sqrt(N),
    .groups = "drop"
  )

print(F_adjusted_summary)

write.table(
  F_adjusted_summary,
  file.path(output_dir, "FIS_coverage_adjusted_cluster_means_summary.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)


########## COVERAGE-ADJUSTED FIS ##########

emm_F <- emmeans(
  model_F,
  ~ cluster,
  at = list(
    coverage_c = 0
  )
)

print(emm_F)


write.table(
  as.data.frame(emm_F),
  file.path(output_dir, "FIS_coverage_adjusted_cluster_means.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

########## PAIRWISE ADJUSTED FIS ##########

pairs_F <- pairs(
  emm_F,
  adjust = "tukey"
)

print(pairs_F)


write.table(
  as.data.frame(pairs_F),
  file.path(output_dir, "FIS_coverage_adjusted_pairwise_tukey.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# test whether coverage-adjusted FIS differs from zero
fis_adjusted_zero_test <- test(
  emm_F,
  null = 0,
  adjust = "bonferroni"
)
    
print(fis_adjusted_zero_test)

write.table(
  as.data.frame(fis_adjusted_zero_test),
  file.path(output_dir, "FIS_coverage_adjusted_zero_test.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)


########## FROH coverage impact ##########

froh_cov <- all_genetic_data %>%
  filter(
    !is.na(FROH),
    !is.na(coverage)
  ) %>%
  mutate(
    coverage_c = coverage - mean(coverage)
  )

mean_coverage_FROH <- mean(froh_cov$coverage)

cat("Mean coverage for FROH analysis =", mean_coverage_FROH, "\n")

write.table(
  data.frame(N = nrow(froh_cov), mean_coverage = mean_coverage_FROH),
  file.path(output_dir, "FROH_coverage_reference.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)


########## PLOT ##########

p_coverage_FROH <- ggplot(
  froh_cov,
  aes(
    x = coverage,
    y = FROH,
    color = cluster
  )
) +

  geom_point(
    size = 2.5,
    alpha = 0.8
  ) +

  geom_smooth(
    method = "lm",
    se = FALSE,
    linewidth = 0.8
  ) +

  geom_smooth(
    data = froh_cov,
    mapping = aes(
      x = coverage,
      y = FROH,
      group = 1
    ),
    inherit.aes = FALSE,
    method = "lm",
    se = TRUE,
    color = "black",
    linewidth = 1.2
  ) +

  scale_color_manual(
    values = cluster_colors
  ) +

  labs(
    x = "Mean sequencing coverage (×)",
    y = expression(
      "Inbreeding Coefficient (" * italic(F)[ROH] * ")"
    ),
    color = "Genetic Cluster"
  ) +

  coverage_theme

print(p_coverage_FROH)

ggsave(
  file.path(output_dir, "FROH_vs_coverage.png"),
  p_coverage_FROH,
  width = 8,
  height = 6,
  dpi = 600
)

ggsave(
  file.path(
    output_dir,
    "FROH_vs_coverage.pdf"
  ),
  p_coverage_FROH,
  width = 8,
  height = 6,
  units = "in"
)

ggsave(
  file.path(
    output_dir,
    "FROH_vs_coverage.svg"
  ),
  p_coverage_FROH,
  width = 8,
  height = 6,
  units = "in",
  device = svglite
)

########## FACETED FROH VS COVERAGE ##########

p_coverage_FROH_facet <- ggplot(
  froh_cov,
  aes(
    x = coverage,
    y = FROH
  )
) +

  geom_point(
    size = 2.5,
    alpha = 0.8
  ) +

  geom_smooth(
    method = "lm",
    se = TRUE,
    linewidth = 0.8
  ) +

  facet_wrap(
    ~ cluster,
    scales = "free_x"
  ) +

  labs(
    x = "Mean sequencing coverage (×)",
    y = expression(
      "Inbreeding Coefficient (" * italic(F)[ROH] * ")"
    )
  ) +

  coverage_theme

print(p_coverage_FROH_facet)

ggsave(
  file.path(
    output_dir,
    "FROH_vs_coverage_by_cluster.png"
  ),
  p_coverage_FROH_facet,
  width = 10,
  height = 7,
  dpi = 600
)

ggsave(
  file.path(
    output_dir,
    "FROH_vs_coverage_by_cluster.pdf"
  ),
  p_coverage_FROH_facet,
  width = 10,
  height = 7,
  units = "in"
)

ggsave(
  file.path(
    output_dir,
    "FROH_vs_coverage_by_cluster.svg"
  ),
  p_coverage_FROH_facet,
  width = 10,
  height = 7,
  units = "in",
  device = svglite
)

########## OVERALL SPEARMAN ##########

spearman_FROH_overall <- cor.test(
  froh_cov$FROH,
  froh_cov$coverage,
  method = "spearman",
  exact = FALSE
)

print(spearman_FROH_overall)

capture.output(
  spearman_FROH_overall,
  file = file.path(output_dir, "FROH_coverage_spearman_overall.txt")
)


########## SPEARMAN BY CLUSTER ##########

spearman_FROH_cluster <- froh_cov %>%
  group_by(cluster) %>%
  filter(n() >= 3) %>%
  summarise(
    N = n(),

    rho = cor(
      FROH,
      coverage,
      method = "spearman"
    ),

    p_value = cor.test(
      FROH,
      coverage,
      method = "spearman",
      exact = FALSE
    )$p.value,

    .groups = "drop"
  )

print(spearman_FROH_cluster)


write.table(
  spearman_FROH_cluster,
  file.path(output_dir, "FROH_coverage_spearman_by_cluster.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

########## INTERACTION MODEL ##########

model_FROH <- lm(
  FROH ~ coverage_c * cluster,
  data = froh_cov
)

summary(model_FROH)

capture.output(
  summary(model_FROH),
  file = file.path(output_dir, "FROH_coverage_model_summary.txt")
)


########## TEST INTERACTION ##########

drop1_FROH <- drop1(
  model_FROH,
  test = "F"
)

print(drop1_FROH)

write.table(
  as.data.frame(drop1_FROH),
  file.path(output_dir, "FROH_coverage_interaction_test.txt"),
  sep = "\t",
  row.names = TRUE,
  quote = FALSE,
  col.names = NA
)


########## COVERAGE SLOPES BY CLUSTER ##########

slopes_FROH <- emtrends(
  model_FROH,
  ~ cluster,
  var = "coverage_c"
)

print(slopes_FROH)


write.table(
  as.data.frame(slopes_FROH),
  file.path(output_dir, "FROH_coverage_slopes_by_cluster.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)


########## COMPARE COVERAGE SLOPES ##########

slope_pairs_FROH <- pairs(
  slopes_FROH,
  adjust = "tukey"
)

print(slope_pairs_FROH)


write.table(
  as.data.frame(slope_pairs_FROH),
  file.path(output_dir, "FROH_coverage_slope_pairwise.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

########## INDIVIDUAL-LEVEL COVERAGE-ADJUSTED FROH ##########

slopes_FROH_df <- as.data.frame(slopes_FROH) %>%
  dplyr::select(
    cluster,
    coverage_c.trend
  ) %>%
  rename(
    FROH_coverage_slope = coverage_c.trend
  )

froh_cov_adjusted <- froh_cov %>%
  left_join(
    slopes_FROH_df,
    by = "cluster"
  ) %>%
  mutate(
    FROH_adjusted =
      FROH -
      FROH_coverage_slope * coverage_c
  )

# check individual adjusted values
froh_cov_adjusted %>%
  dplyr::select(
    IID,
    cluster,
    coverage,
    coverage_c,
    FROH,
    FROH_coverage_slope,
    FROH_adjusted
  )

# save individual-level adjusted values
write.table(
  froh_cov_adjusted,
  file.path(
    output_dir,
    "FROH_individual_coverage_adjusted.txt"
  ),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# adjusted summary by cluster
FROH_adjusted_summary <- froh_cov_adjusted %>%
  group_by(cluster) %>%
  summarise(
    N = n(),
    mean_FROH_adjusted = mean(FROH_adjusted, na.rm = TRUE),
    median_FROH_adjusted = median(FROH_adjusted, na.rm = TRUE),
    sd_FROH_adjusted = sd(FROH_adjusted, na.rm = TRUE),
    se_FROH_adjusted = sd_FROH_adjusted / sqrt(N),
    .groups = "drop"
  )

print(FROH_adjusted_summary)

write.table(
  FROH_adjusted_summary,
  file.path(output_dir, "FROH_coverage_adjusted_cluster_means_summary.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)


########## COVERAGE-ADJUSTED FROH ##########

emm_FROH <- emmeans(
  model_FROH,
  ~ cluster,
  at = list(
    coverage_c = 0
  )
)

print(emm_FROH)


write.table(
  as.data.frame(emm_FROH),
  file.path(output_dir, "FROH_coverage_adjusted_cluster_means.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)


########## PAIRWISE ADJUSTED FROH ##########

pairs_FROH <- pairs(
  emm_FROH,
  adjust = "tukey"
)

print(pairs_FROH)


write.table(
  as.data.frame(pairs_FROH),
  file.path(output_dir, "FROH_coverage_adjusted_pairwise_tukey.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)


########## FIS vs FROH CONTROLLING FOR COVERAGE ##########


# add coverage to inbreeding data
inbreeding_cov <- inbreeding_data %>%
  left_join(
    coverage_data %>%
      transmute(
        IID = Sample_ID,
        coverage = Final_Coverage_X
      ),
    by = "IID"
  ) %>%
  filter(
    !is.na(F),
    !is.na(FROH),
    !is.na(coverage)
  )


########## OVERALL PARTIAL SPEARMAN ##########

partial_overall_corr <- pcor.test(
  x = inbreeding_cov$F,
  y = inbreeding_cov$FROH,
  z = inbreeding_cov$coverage,
  method = "spearman"
)

print(partial_overall_corr)


capture.output(
  partial_overall_corr,
  file = file.path(
    output_dir,
    "fis_froh_partial_correlation_coverage.txt"
  )
)


########## PARTIAL SPEARMAN BY CLUSTER ##########

partial_cluster_corr <- inbreeding_cov %>%
  group_by(cluster) %>%
  group_modify(~ {

    dat <- .x %>%
      filter(
        !is.na(F),
        !is.na(FROH),
        !is.na(coverage)
      )

    # partial correlation is unreliable with extremely small n
    if (nrow(dat) < 5) {

      return(
        data.frame(
          rho_partial = NA_real_,
          p_value = NA_real_,
          n = nrow(dat)
        )
      )
    }

    test <- pcor.test(
      x = dat$F,
      y = dat$FROH,
      z = dat$coverage,
      method = "spearman"
    )

    data.frame(
      rho_partial = unname(test$estimate),
      p_value = test$p.value,
      n = nrow(dat)
    )
  }) %>%
  ungroup()

print(partial_cluster_corr)


write.table(
  partial_cluster_corr,
  file.path(
    output_dir,
    "fis_froh_partial_correlation_by_cluster_coverage.txt"
  ),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)


########## OVERALL COVERAGE-ADJUSTED PLOT DATA ##########

# spearman works on ranks.
# therefore rank F, FROH, and coverage first.

partial_plot_overall <- inbreeding_cov %>%
  mutate(
    F_rank = rank(
      F,
      ties.method = "average"
    ),

    FROH_rank = rank(
      FROH,
      ties.method = "average"
    ),

    coverage_rank = rank(
      coverage,
      ties.method = "average"
    )
  )


# remove effect of coverage from ranked FIS
model_F_rank_coverage <- lm(
  F_rank ~ coverage_rank,
  data = partial_plot_overall
)

# remove effect of coverage from ranked FROH
model_FROH_rank_coverage <- lm(
  FROH_rank ~ coverage_rank,
  data = partial_plot_overall
)


partial_plot_overall <- partial_plot_overall %>%
  mutate(
    F_adjusted = resid(
      model_F_rank_coverage
    ),

    FROH_adjusted = resid(
      model_FROH_rank_coverage
    )
  )


########## OVERALL PARTIAL CORRELATION PLOT ##########

overall_partial_label <- paste0(
  "Partial ρ = ",
  round(
    unname(partial_overall_corr$estimate),
    2
  ),
  ", p = ",
  format.pval(
    partial_overall_corr$p.value,
    digits = 2,
    eps = 0.001
  )
)


p_partial_overall <- ggplot(
  partial_plot_overall,
  aes(
    x = F_adjusted,
    y = FROH_adjusted,
    color = cluster
  )
) +

  geom_point(
    alpha = 0.6,
    size = 2
  ) +

  # overall coverage-adjusted relationship
  geom_smooth(
    aes(group = 1),
    method = "lm",
    se = FALSE,
    color = "black",
    linewidth = 1.2,
    linetype = "dashed"
  ) +

  scale_color_manual(
    values = cluster_colors
  ) +

  annotate(
    "text",
    x = -Inf,
    y = Inf,
    label = overall_partial_label,
    hjust = -0.1,
    vjust = 2,
    size = 4.5,
    fontface = "bold",
    color = "black"
  ) +

  labs(
    x = expression(
      "Coverage-adjusted rank of " * italic(F)[IS]
    ),
    y = expression(
      "Coverage-adjusted rank of " * italic(F)[ROH]
    ),
    color = "Genetic Cluster"
  ) +

  theme_minimal(
    base_size = 14
  ) +

  theme(
    panel.grid = element_blank(),

    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 1
    )
  )

print(p_partial_overall)


ggsave(
  file.path(
    output_dir,
    "fis_froh_partial_correlation_coverage.pdf"
  ),
  p_partial_overall,
  width = 8,
  height = 6,
  units = "in"
)

ggsave(
  file.path(
    output_dir,
    "fis_froh_partial_correlation_coverage.png"
  ),
  p_partial_overall,
  width = 8,
  height = 6,
  units = "in",
  dpi = 600
)


########## WITHIN-CLUSTER ADJUSTED PLOT DATA ##########

partial_plot_cluster <- inbreeding_cov %>%
  group_by(cluster) %>%
  mutate(

    F_rank_cluster = rank(
      F,
      ties.method = "average"
    ),

    FROH_rank_cluster = rank(
      FROH,
      ties.method = "average"
    ),

    coverage_rank_cluster = rank(
      coverage,
      ties.method = "average"
    ),

    # remove coverage within each cluster
    F_adjusted_cluster = resid(
      lm(
        F_rank_cluster ~ coverage_rank_cluster
      )
    ),

    FROH_adjusted_cluster = resid(
      lm(
        FROH_rank_cluster ~ coverage_rank_cluster
      )
    )

  ) %>%
  ungroup()


########## LABELS FOR CLUSTER PLOTS ##########

partial_cluster_stats <- partial_cluster_corr %>%
  mutate(
    label = ifelse(
      is.na(rho_partial),

      paste0(
        "n = ",
        n,
        " (too small)"
      ),

      paste0(
        "Partial ρ = ",
        round(
          rho_partial,
          2
        ),
        ", p = ",
        format.pval(
          p_value,
          digits = 2,
          eps = 0.001
        )
      )
    )
  )


########## FACETED PARTIAL CORRELATION PLOT ##########

p_partial_cluster <- ggplot(
  partial_plot_cluster,
  aes(
    x = F_adjusted_cluster,
    y = FROH_adjusted_cluster
  )
) +

  geom_point(
    alpha = 0.7,
    size = 2
  ) +

  geom_smooth(
    method = "lm",
    se = FALSE,
    linewidth = 1
  ) +

  facet_wrap(
    ~ cluster,
    scales = "free"
  ) +

  geom_text(
    data = partial_cluster_stats,
    aes(
      x = -Inf,
      y = Inf,
      label = label
    ),
    inherit.aes = FALSE,
    hjust = -0.1,
    vjust = 1.5,
    size = 3.8
  ) +

  labs(
    x = expression(
      "Coverage-adjusted rank of " * italic(F)[IS]
    ),
    y = expression(
      "Coverage-adjusted rank of " * italic(F)[ROH]
    )
  ) +

  theme_minimal(
    base_size = 14
  ) +

  theme(
    panel.grid = element_blank(),

    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 1
    )
  )

print(p_partial_cluster)

ggsave(
  file.path(
    output_dir,
    "fis_froh_partial_correlation_by_cluster_coverage.pdf"
  ),
  p_partial_cluster,
  width = 10,
  height = 7,
  units = "in"
)

ggsave(
  file.path(
    output_dir,
    "fis_froh_partial_correlation_by_cluster_coverage.png"
  ),
  p_partial_cluster,
  width = 10,
  height = 7,
  units = "in",
  dpi = 600
)


########## Significance letters for coverage-adjusted plots ##########

# FIS letters

fis_pairs_df <- as.data.frame(pairs_F)

fis_pvalues <- fis_pairs_df$p.value

names(fis_pvalues) <- gsub(
  " - ",
  "-",
  fis_pairs_df$contrast
)

fis_letters_vec <- multcompView::multcompLetters(
  fis_pvalues,
  threshold = 0.05
)$Letters

fis_letters_box <- data.frame(
  cluster = names(fis_letters_vec),
  label = unname(fis_letters_vec)
)

write.table(
  fis_letters_box,
  file.path(output_dir, "FIS_coverage_adjusted_significance_letters.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

fis_letters_box$cluster <- factor(
  fis_letters_box$cluster,
  levels = clusters
)

fis_range_adjusted <- range(
  f_cov_adjusted$F_adjusted,
  na.rm = TRUE
)

fis_letters_box$y <-
  fis_range_adjusted[2] +
  0.05 * diff(fis_range_adjusted)


# FROH letters

froh_pairs_df <- as.data.frame(pairs_FROH)

froh_pvalues <- froh_pairs_df$p.value

names(froh_pvalues) <- gsub(
  " - ",
  "-",
  froh_pairs_df$contrast
)

froh_letters_vec <- multcompView::multcompLetters(
  froh_pvalues,
  threshold = 0.05
)$Letters

froh_letters_box <- data.frame(
  cluster = names(froh_letters_vec),
  label = unname(froh_letters_vec)
)

write.table(
  froh_letters_box,
  file.path(output_dir, "FROH_coverage_adjusted_significance_letters.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

froh_letters_box$cluster <- factor(
  froh_letters_box$cluster,
  levels = clusters
)

froh_range_adjusted <- range(
  froh_cov_adjusted$FROH_adjusted,
  na.rm = TRUE
)

froh_letters_box$y <-
  froh_range_adjusted[2] +
  0.05 * diff(froh_range_adjusted)


########## Coverage-adjusted inbreeding plots ##########

# common plot theme

adjusted_box_theme <- theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 1
    ),
    
    plot.title = element_text(
      size = 16,
      face = "bold",
      hjust = 0
    ),
    
    axis.title = element_text(
      size = 16
    ),
    
    axis.text = element_text(
      size = 14
    ),
    
    legend.position = "none"
  )


# plot c: coverage-adjusted FIS

pc_adjusted_box <- ggplot(
  f_cov_adjusted,
  aes(
    x = cluster,
    y = F_adjusted,
    fill = cluster
  )
) +
  
  geom_boxplot() +
  
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  
  geom_text(
    data = fis_letters_box,
    aes(
      x = cluster,
      y = y,
      label = label
    ),
    inherit.aes = FALSE,
    size = 5,
    fontface = "bold"
  ) +
  
  scale_fill_manual(
    values = cluster_colors
  ) +
  
  scale_y_continuous(
    expand = expansion(
      mult = c(0.02, 0.12)
    )
  ) +
  
  labs(
    title = expression(
      bold("(c) Coverage-Adjusted Inbreeding Coefficient (") *
        bolditalic(F)[IS] *
        bold(")")
    ),
    x = "",
    y = expression(
      "Coverage-Adjusted " * italic(F)[IS]
    )
  ) +
  adjusted_box_theme +
  
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  )


# plot d: coverage-adjusted FROH

pd_adjusted_box <- ggplot(
  froh_cov_adjusted,
  aes(
    x = cluster,
    y = FROH_adjusted,
    fill = cluster
  )
) +
  
  geom_boxplot(
    alpha = 0.7,
    outlier.shape = NA
  ) +
  
  geom_jitter(
    width = 0.2,
    size = 1.5,
    alpha = 0.6
  ) +
  
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  
  geom_text(
    data = froh_letters_box,
    aes(
      x = cluster,
      y = y,
      label = label
    ),
    inherit.aes = FALSE,
    size = 5,
    fontface = "bold"
  ) +
  
  scale_fill_manual(
    values = cluster_colors
  ) +
  
  scale_y_continuous(
    expand = expansion(
      mult = c(0.02, 0.12)
    )
  ) +
  
  labs(
    title = expression(
      bold("(d) Coverage-Adjusted Inbreeding Coefficient (") *
        bolditalic(F)[ROH] *
        bold(")")
    ),
    x = "Genetic Cluster",
    y = expression(
      "Coverage-Adjusted " * italic(F)[ROH]
    )
  ) +
  
  adjusted_box_theme

# combine inbreeding plots
# keep pc_adjusted_box and pd_adjusted_box for the quartet plot
pcd_adjusted <- pc_adjusted_box / pd_adjusted_box
pcd_adjusted

# save plots
ggsave(
  file.path(
    output_dir,
    "fis_froh_coverage_adjusted.pdf"
  ),
  pcd_adjusted,
  width = 12,
  height = 8,
  units = "in"
)

ggsave(
  file.path(
    output_dir,
    "fis_froh_coverage_adjusted.png"
  ),
  pcd_adjusted,
  width = 12,
  height = 8,
  units = "in",
  dpi = 600
)

ggsave(
  file.path(
    output_dir,
    "fis_froh_coverage_adjusted.svg"
  ),
  pcd_adjusted,
  width = 12,
  height = 8,
  units = "in",
  device = svglite
)


########## FIS and FROH correlation plots panel ##########

# Copy for combined figure
p1_combined <- p_corr + 
  theme(
    legend.position = "none"
  )

p2_combined <- p_partial_overall

p_combined <- p1_combined / p2_combined +
  plot_annotation(
    tag_levels = "a"
  ) &
  theme(
    plot.tag = element_text(
      face = "bold",
      size = 16
    )
  )

p_combined

ggsave(
  file.path(
    output_dir,
    "FIS_FROH_Correlation_Raw_and_Coverage_Adjusted.png"
  ),
  plot = p_combined,
  width = 8,
  height = 10,
  units = "in",
  dpi = 600
)

ggsave(
  file.path(
    output_dir,
    "FIS_FROH_Correlation_Raw_and_Coverage_Adjusted.pdf"
  ),
  plot = p_combined,
  width = 8,
  height = 10,
  units = "in"
)

ggsave(
  file.path(
    output_dir,
    "FIS_FROH_Correlation_Raw_and_Coverage_Adjusted.svg"
  ),
  plot = p_combined,
  width = 8,
  height = 10,
  units = "in"
)


########## Coverage plots by genetic cluster ##########

p_coverage_combined <-
  p_coverage_F_facet /
  p_coverage_FROH_facet +
  
  plot_layout(
    ncol = 1,
    axis_titles = "collect"
  ) +
  
  plot_annotation(
    tag_levels = "a"
  ) &
  
  theme(
    plot.tag = element_text(
      face = "bold",
      size = 16
    )
  )

p_coverage_combined

# save
ggsave(
  file.path(
    output_dir,
    "Sequencing_Coverage_vs_FIS_FROH_by_Cluster.pdf"
  ),
  p_coverage_combined,
  width = 10,
  height = 10,
  units = "in"
)

ggsave(
  file.path(
    output_dir,
    "Sequencing_Coverage_vs_FIS_FROH_by_Cluster.png"
  ),
  p_coverage_combined,
  width = 10,
  height = 10,
  units = "in",
  dpi = 600
)

ggsave(
  file.path(
    output_dir,
    "Sequencing_Coverage_vs_FIS_FROH_by_Cluster.svg"
  ),
  p_coverage_combined,
  width = 10,
  height = 10,
  units = "in",
  device = svglite
)
