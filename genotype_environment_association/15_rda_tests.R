library(vegan)       # redundancy analysis and variance partitioning

##### Paths #####

output_dir <- "r_results"

# Use only 1 process to reduce memory usage
perm_cores <- 1

message("Using ", perm_cores, " core for permutation tests")

# Also prevent hidden BLAS/OpenMP parallelism
Sys.setenv(
  OMP_NUM_THREADS = 1,
  OPENBLAS_NUM_THREADS = 1,
  MKL_NUM_THREADS = 1
)

##### Load already fitted RDA #####

message("Loading saved RDA model...")

rda_env <- readRDS(
  file.path(output_dir, "partial_rda_environment.rds")
)

message("RDA model loaded.")


##### 6. Test significance of RDA axes #####

message("Starting axis permutation test...")

set.seed(12345)

perm_axes <- anova(
  rda_env,
  by = "axis",
  permutations = 50,
  model = "reduced",
  parallel = perm_cores
)

print(perm_axes)

capture.output(
  perm_axes,
  file = file.path(output_dir, "partial_rda_axes_50.txt")
)

saveRDS(
  perm_axes,
  file.path(output_dir, "partial_rda_axes_50.rds")
)

message("Axis permutation test finished.")

# Remove result from memory before next test
rm(perm_axes)
gc()


##### 7. Test individual environmental variables #####

message("Starting environmental-variable permutation test...")

set.seed(12345)

perm_env <- anova(
  rda_env,
  by = "margin",
  permutations = 50,
  model = "reduced",
  parallel = perm_cores
)

print(perm_env)

capture.output(
  perm_env,
  file = file.path(
    output_dir,
    "partial_rda_environmental_variables_50.txt"
  )
)

saveRDS(
  perm_env,
  file.path(
    output_dir,
    "partial_rda_environmental_variables_50.rds"
  )
)

message("Environmental-variable permutation test finished.")

message("ALL ANALYSES DONE")
