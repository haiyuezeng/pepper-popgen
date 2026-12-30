#!/bin/bash -l
#SBATCH --job-name=pi
#SBATCH --cpus-per-task=1
# Windowed nucleotide diversity (200 kb window, 20 kb step) per group.
# Usage: sbatch 05_genetic_diversity/02_pi_windows.sh <POP>   e.g. AG1
# PI_VCF defaults to the GWAS SNP set; set PI_VCF=${FILT_VCF} to use the full filtered set.
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate popgen

POP=${1:?population}
PI_VCF=${PI_VCF:-${GWAS_VCF}}
OUT=${WORK_DIR}/05_genetic_diversity/pi; mkdir -p "${OUT}"; cd "${OUT}"
vcftools --gzvcf "${PI_VCF}" --window-pi 200000 --window-pi-step 20000 \
    --keep "${POP_DIR}/all_members/${POP}.txt" --out "${POP}_pi"
