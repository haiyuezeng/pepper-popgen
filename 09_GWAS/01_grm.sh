#!/bin/bash -l
#SBATCH --job-name=grm
#SBATCH --cpus-per-task=128
# Genetic relationship matrix from the 12 per-chromosome PLINK files (02_variant_calling/06_gwas_snp_set.sh),
# then a sparse GRM (off-diagonals < 0.05 set to 0) for fastGWA.
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate popgen

OUT=${WORK_DIR}/09_GWAS; mkdir -p "${OUT}"; cd "${OUT}"
PER_CHR_DIR=$(dirname "${GWAS_CHR_VCF_PATTERN}")
for c in ${CHR_NUMS}; do echo "${PER_CHR_DIR}/${c}_snp"; done > geno_chrs.txt
gcta64 --mbfile geno_chrs.txt --make-grm --thread-num "${SLURM_CPUS_PER_TASK:-128}" --out geno_grm
gcta64 --grm geno_grm --make-bK-sparse 0.05 --out sp_grm
