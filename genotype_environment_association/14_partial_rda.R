library(vegan)       # redundancy analysis and variance partitioning
library(data.table)  # efficient reading of large genotype matrices

##### define directories #####

data_dir <- "bash_results"
output_dir <- "r_results"

dir.create(output_dir, showWarnings = FALSE)

# Number of CPUs provided by SLURM
ncores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))

message("Using ", ncores, " CPUs")

##### 1. Read data #####

message("Reading genotype matrix...")

geno <- fread(
  file.path(data_dir, "genotype_snps_variable.raw"),
  data.table = FALSE
)

geno <- as.matrix(geno)

message("Genotype matrix: ",
        nrow(geno), " individuals x ",
        ncol(geno), " SNPs")

message("Reading environmental data...")

env <- read.csv(
  file.path(output_dir, "env_rda.csv"),
  check.names = FALSE
)

stopifnot(nrow(geno) == nrow(env))

##### 2. Scale predictors #####

env$infection_incidence <- as.numeric(env$infection_incidence)

continuous_vars <- c(
  "fire_frequency_last_27_years",
  "Latitude",
  "Longitude",
  "PC01", "PC02", "PC03", "PC04", "PC05"
)

env[, continuous_vars] <- scale(env[, continuous_vars])

##### 3. Partial RDA #####

message("Fitting partial RDA...")

rda_env <- rda(
  geno ~
    fire_frequency_last_27_years +
    infection_incidence +
    Condition(
      PC01 + PC02 + PC03 + PC04 + PC05 +
        Latitude + Longitude
    ),
  data = env,
  scale = FALSE
)

message("Partial RDA fitted.")

# Save NOW so model is not lost if permutation job fails
saveRDS(
  rda_env,
  file.path(output_dir, "partial_rda_environment.rds")
)

# Save printed model results
capture.output(
  print(rda_env),
  file = file.path(output_dir, "partial_rda_environment_summary.txt")
)

##### 4. Adjusted R2 #####

r2 <- RsquareAdj(rda_env)

message("R-squared:")
print(r2)

capture.output(
  r2,
  file = file.path(output_dir, "partial_rda_R2.txt")
)

##### 5. Overall permutation test #####

message("Starting 99 permutations...")

set.seed(12345)

perm_overall <- anova(
  rda_env,
  permutations = 99,
  model = "reduced",
  parallel = ncores
)

message("Permutation test finished.")

print(perm_overall)

capture.output(
  perm_overall,
  file = file.path(output_dir, "partial_rda_permutation_99.txt")
)

saveRDS(
  perm_overall,
  file.path(output_dir, "partial_rda_permutation_99.rds")
)

message("ALL ANALYSES DONE")
