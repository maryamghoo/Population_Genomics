#!/bin/bash -l
#SBATCH -J var_part
#SBATCH -o r_results/var_part.out
#SBATCH -e r_results/var_part.err
#SBATCH -p normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH -t 2-00:00:00

module purge
module load anaconda3/2024.02-1

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate rda_env

Rscript 13_var_part.R
