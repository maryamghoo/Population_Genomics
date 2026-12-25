#!/bin/bash -l
#SBATCH -J rda_tests
#SBATCH -o r_results/rda_tests.out
#SBATCH -e r_results/rda_tests.err
#SBATCH -p normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=256G
#SBATCH -t 10-00:00:00

module purge
module load anaconda3/2024.02-1

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate rda_env

Rscript 15_rda_tests.R
