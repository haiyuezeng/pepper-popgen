#!/bin/bash -l
#SBATCH --job-name=hapmap
#SBATCH --cpus-per-task=1
# Convert the GWAS SNP set to HapMap format (input for GAPIT).
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate popgen
cd "${WORK_DIR}/09_GWAS"
python "${REPO_DIR}/09_GWAS/scripts/convert_vcf_to_hapmap.py" "${GWAS_VCF}" gwas-hapmap.txt
