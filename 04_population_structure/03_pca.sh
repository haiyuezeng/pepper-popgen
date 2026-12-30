#!/bin/bash -l
#SBATCH --job-name=pca
#SBATCH --cpus-per-task=1
# PCA on 4D-site SNPs (first 10 PCs).
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate popgen

OUT=${WORK_DIR}/04_population_structure/pca; mkdir -p "${OUT}"; cd "${OUT}"
plink2 --vcf "${FOURD_VCF}" --pca 10 --out PCA_out --allow-extra-chr --set-missing-var-ids @:#
