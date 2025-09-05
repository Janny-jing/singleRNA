#!/bin/bash
#SBATCH -c 1
#SBATCH -J R
#SBATCH --mem=480G
#SBATCH -p intel-fat
#SBATCH -q hmem

module load R/4.4.3 gcc/11.2.0
Rscript preprocess_data.R
