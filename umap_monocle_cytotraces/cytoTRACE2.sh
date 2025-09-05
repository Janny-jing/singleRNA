#!/bin/bash
#SBATCH -c 4
#SBATCH -J cyto
#SBATCH --mem=64G
#SBATCH -p intel-sc3,amd-ep2
#SBATCH -q normal

module load R/4.4.3
Rscript cytoTRACE2.R 
