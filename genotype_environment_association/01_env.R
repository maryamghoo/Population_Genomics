library(dplyr)  # data manipulation and dataframe processing
library(tidyr)  # data reshaping and handling missing values

##### define directories #####

data_dir <- "r_data"
output_dir <- "r_results"

dir.create(output_dir, showWarnings = FALSE)

# PCA eigenvectors from the existing PCA workflow
pca_file <- Sys.getenv("PCA_FILE")
if (!nzchar(pca_file)) stop("Set PCA_FILE to all_regions.eigenvectors.csv")

env <- read.csv(file.path(data_dir, "env.csv"),
                header = TRUE, stringsAsFactors = FALSE)

##### 1. Missing values in each column #####

missing_summary <- data.frame(
  variable = names(env),
  n_missing = sapply(env, function(x) sum(is.na(x))),
  percent_missing = round(sapply(env, function(x) mean(is.na(x)) * 100), 2)
)

missing_summary

# > missing_summary
# variable n_missing percent_missing
# Region                                             Region         0            0.00
# Location                                         Location         0            0.00
# cluster                                           cluster         0            0.00
# IID                                                   IID         0            0.00
# Longitude                                       Longitude         0            0.00
# Latitude                                         Latitude         0            0.00
# infection_incidence                   infection_incidence        10            7.63
# infection_intensity                   infection_intensity        10            7.63
# tavg                                                 tavg         0            0.00
# prec                                                 prec         0            0.00
# vapr                                                 vapr         0            0.00
# land_cover                                     land_cover         0            0.00
# fire_frequency_last_27_years fire_frequency_last_27_years         0            0.00

# --------------------------------------------------
# 2. Number of samples remaining after removing
#    ANY sample with a missing value
# --------------------------------------------------

cat("Total samples:", nrow(env), "\n")
cat("Complete samples:", sum(complete.cases(env)), "\n")
cat("Samples removed:", sum(!complete.cases(env)), "\n")

# Total samples: 131 
# Complete samples: 121
# Samples removed: 10 

##### 3. Check variation within each genetic cluster #####

# Environmental + geographic variables
vars <- c(
  "Longitude",
  "Latitude",
  "infection_incidence",
  "infection_intensity",
  "tavg",
  "prec",
  "vapr",
  "land_cover",
  "fire_frequency_last_27_years"
)

# For every cluster and every variable:
# n_unique = how many different values exist within that cluster
variation_by_cluster <- env %>%
  select(cluster, all_of(vars)) %>%
  pivot_longer(
    cols = -cluster,
    names_to = "variable",
    values_to = "value"
  ) %>%
  group_by(cluster, variable) %>%
  summarise(
    n = sum(!is.na(value)),
    n_missing = sum(is.na(value)),
    n_unique = n_distinct(value, na.rm = TRUE),
    min = ifelse(all(is.na(value)), NA, min(value, na.rm = TRUE)),
    max = ifelse(all(is.na(value)), NA, max(value, na.rm = TRUE)),
    sd = ifelse(n_distinct(value, na.rm = TRUE) > 1,
                sd(value, na.rm = TRUE),
                0),
    .groups = "drop"
  )

variation_by_cluster

within_cluster_variation <- variation_by_cluster %>%
  select(cluster, variable, sd)

print(within_cluster_variation,n = 54)

# cluster       variable                          sd
# 1 Archbold      Latitude                        0      
# 2 Archbold      Longitude                       0      
# 3 Archbold      fire_frequency_last_27_years    0      
# 4 Archbold      infection_incidence             0.458  
# 5 Archbold      infection_intensity          2490.     
# 6 Archbold      land_cover                      0      
# 7 Archbold      prec                            0      
# 8 Archbold      tavg                            0      
# 9 Archbold      vapr                            0      
# 10 CBC           Latitude                        0.0114 
# 11 CBC           Longitude                       0.00300
# 12 CBC           fire_frequency_last_27_years    0.839  
# 13 CBC           infection_incidence             0.418  
# 14 CBC           infection_intensity           169.     
# 15 CBC           land_cover                     29.9    
# 16 CBC           prec                            3.55   
# 17 CBC           tavg                            0.0244 
# 18 CBC           vapr                            0.00205
# 19 Merrit Island Latitude                        0.105  
# 20 Merrit Island Longitude                       0.0575 
# 21 Merrit Island fire_frequency_last_27_years    1.15   
# 22 Merrit Island infection_incidence             0.490  
# 23 Merrit Island infection_intensity           115.     
# 24 Merrit Island land_cover                     29.8    
# 25 Merrit Island prec                           18.1    
# 26 Merrit Island tavg                            0.0783 
# 27 Merrit Island vapr                            0.00748
# 28 Ocala         Latitude                        0.0369 
# 29 Ocala         Longitude                       0.0145 
# 30 Ocala         fire_frequency_last_27_years    0.315  
# 31 Ocala         infection_incidence             0.363  
# 32 Ocala         infection_intensity            76.3    
# 33 Ocala         land_cover                      8.44   
# 34 Ocala         prec                            1.87   
# 35 Ocala         tavg                            0.0515 
# 36 Ocala         vapr                            0.00421
# 37 SBC           Latitude                        0.0444 
# 38 SBC           Longitude                       0.0183 
# 39 SBC           fire_frequency_last_27_years    1.12   
# 40 SBC           infection_incidence             0.503  
# 41 SBC           infection_intensity           186.     
# 42 SBC           land_cover                     21.3    
# 43 SBC           prec                           11.9    
# 44 SBC           tavg                            0.0660 
# 45 SBC           vapr                            0.00420
# 46 SL            Latitude                        0.0263 
# 47 SL            Longitude                       0.00708
# 48 SL            fire_frequency_last_27_years    1.15   
# 49 SL            infection_incidence             0.5    
# 50 SL            infection_intensity            11.4    
# 51 SL            land_cover                     11.5    
# 52 SL            prec                            3.20   
# 53 SL            tavg                            0.0441 
# 54 SL            vapr                            0.00371

overall_variation <- env %>%
  select(all_of(vars)) %>%
  pivot_longer(
    everything(),
    names_to = "variable",
    values_to = "value"
  ) %>%
  group_by(variable) %>%
  summarise(
    n = sum(!is.na(value)),
    n_unique = n_distinct(value, na.rm = TRUE),
    min = min(value, na.rm = TRUE),
    max = max(value, na.rm = TRUE),
    sd = sd(value, na.rm = TRUE),
    variance = var(value, na.rm = TRUE),
    .groups = "drop"
  )

overall_variation

# variable                         n n_unique     min     max        sd      variance
# 1 Latitude                       131       55   27.1    29.3     0.591        0.349  
# 2 Longitude                      131       55  -81.8   -80.5     0.420        0.177  
# 3 fire_frequency_last_27_years   131        5    1       5       0.967        0.936  
# 4 infection_incidence            121        2    0       1       0.481        0.231  
# 5 infection_intensity            121       42    0    6878.      1022.     1044214.     
# 6 land_cover                     131        8   21      90       28.0        782.     
# 7 prec                           131       20 1192    1305       39.7       1575.     
# 8 tavg                           131       24   20.7    22.6     0.591        0.349  
# 9 vapr                           131       24    1.87    2.10    0.0717       0.00515

##### 4. Show variables with NO variation within a cluster #####

no_within_cluster_variation <- variation_by_cluster %>%
  filter(n_unique <= 1)

no_within_cluster_variation

# cluster  variable                         n n_missing n_unique     min     max    sd
# <chr>    <chr>                        <int>     <int>    <int>   <dbl>   <dbl> <dbl>
# 1 Archbold Latitude                        15         0        1   27.1    27.1      0
# 2 Archbold Longitude                       15         0        1  -81.4   -81.4      0
# 3 Archbold fire_frequency_last_27_years    15         0        1    2       2        0
# 4 Archbold land_cover                      15         0        1   81      81        0
# 5 Archbold prec                            15         0        1 1244    1244        0
# 6 Archbold tavg                            15         0        1   22.5    22.5      0
# 7 Archbold vapr                            15         0        1    2.03    2.03     0

variation_summary <- variation_by_cluster %>%
  group_by(variable) %>%
  summarise(
    n_clusters = n_distinct(cluster),
    clusters_with_variation = sum(n_unique > 1),
    clusters_without_variation = sum(n_unique <= 1),
    .groups = "drop"
  )

variation_summary

# variable                     n_clusters clusters_with_variation clusters_without_variation
# <chr>                             <int>                   <int>                      <int>
# 1 Latitude                              6                       5                          1
# 2 Longitude                             6                       5                          1
# 3 fire_frequency_last_27_years          6                       5                          1
# 4 infection_incidence                   6                       6                          0
# 5 infection_intensity                   6                       6                          0
# 6 land_cover                            6                       5                          1
# 7 prec                                  6                       5                          1
# 8 tavg                                  6                       5                          1
# 9 vapr                                  6                       5                          1

vars_test <- c(
  "tavg",
  "prec",
  "vapr",
  "fire_frequency_last_27_years"
)

cluster_effect <- lapply(vars_test, function(v) {
  
  fit <- lm(as.formula(paste(v, "~ cluster")), data = env)
  
  data.frame(
    variable = v,
    R2 = summary(fit)$r.squared,
    adjusted_R2 = summary(fit)$adj.r.squared
  )
})

cluster_effect <- do.call(rbind, cluster_effect)

cluster_effect

#                       variable        R2 adjusted_R2
# 1                         tavg 0.9906935  0.99032125
# 2                         prec 0.9141646  0.91073122
# 3                         vapr 0.9951141  0.99491870
# 4 fire_frequency_last_27_years 0.1222599  0.08715034

cor(
  env[, c("tavg", "prec", "vapr", "fire_frequency_last_27_years")],
  use = "complete.obs"
)

#                                   tavg         prec       vapr fire_frequency_last_27_years
# tavg                          1.0000000 -0.801101412  0.9242500                  0.211489677
# prec                         -0.8011014  1.000000000 -0.7054697                 -0.005761996
# vapr                          0.9242500 -0.705469655  1.0000000                  0.243213693
# fire_frequency_last_27_years  0.2114897 -0.005761996  0.2432137                  1.000000000

# Read PCA eigenvectors
pcs <- read.csv(pca_file,
                header = TRUE,
                stringsAsFactors = FALSE)

pcs5 <- pcs %>%
  select(Sample.ID, PC01, PC02, PC03, PC04, PC05)

env2 <- env %>%
  left_join(pcs5, by = c("IID" = "Sample.ID"))

env_rda <- env2 %>%
  select(
    IID,
    cluster,
    Longitude,
    Latitude,
    infection_incidence,
    fire_frequency_last_27_years,
    PC01,
    PC02,
    PC03,
    PC04,
    PC05
  ) %>%
  drop_na()

write.csv(env_rda, file.path(output_dir, "env_rda.csv"), row.names = FALSE)
