#!/bin/bash
#SBATCH -c 1
#SBATCH -J scenic
#SBATCH --mem=64G
#SBATCH -p intel-sc3,amd-ep2
#SBATCH -q normal

module load R/4.4.3 gcc/11.2.0
Rscript AUCell_binery.R 
