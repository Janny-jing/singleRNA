#!/bin/bash
#SBATCH -c 16
#SBATCH -J jupyter
#SBATCH --mem=128G
#SBATCH -p intel-sc3,amd-ep2
#SBATCH -q normal

source /home/liuxiaodongLab/jiangjing/miniconda3/etc/profile.d/conda.sh
conda activate scvelo
jupyter notebook --port=10005 --no-browser
