library(vegan)       # redundancy analysis and variance partitioning
library(data.table)  # efficient reading of large genotype matrices

##### define directories #####

data_dir <- "bash_results"
output_dir <- "r_results"

dir.create(output_dir, showWarnings = FALSE)

# Read cleaned SNP matrix
geno <- fread(
  file.path(data_dir, "genotype_snps_variable.raw"),
  data.table = FALSE
)

geno <- as.matrix(geno)

# Read environmental data
env_rda <- read.csv(
  file.path(output_dir, "env_rda.csv"),
  check.names = FALSE
)

# IMPORTANT: assumes env_rda is already in EXACTLY
# the same individual order as the genotype matrix

cat("Individuals in genotype:", nrow(geno), "\n")
cat("Individuals in env:", nrow(env_rda), "\n")

stopifnot(nrow(geno) == nrow(env_rda))

##### Predictor groups #####

# Environment
ENV <- scale(env_rda[, c(
  "fire_frequency_last_27_years",
  "infection_incidence"
)])

# Population structure
STRUCT <- scale(env_rda[, c(
  "PC01", "PC02", "PC03", "PC04", "PC05"
)])

# Geography
GEO <- scale(env_rda[, c(
  "Latitude",
  "Longitude"
)])

##### Variance partitioning #####

vp <- varpart(
  geno,
  ENV,
  STRUCT,
  GEO
)

print(vp)
summary(vp)

saveRDS(vp, file.path(output_dir, "variance_partition.rds"))
