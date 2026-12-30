#!/bin/bash -l
#SBATCH --job-name=tajimaD
#SBATCH --cpus-per-task=1
# Tajima's D in 20 kb non-overlapping bins per group.
# Usage: sbatch 05_genetic_diversity/03_tajimaD.sh <POP>
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate popgen

POP=${1:?population}
OUT=${WORK_DIR}/05_genetic_diversity/tajimaD; mkdir -p "${OUT}"; cd "${OUT}"
vcftools --gzvcf "${FILT_VCF}" --TajimaD 20000 --keep "${POP_DIR}/all_members/${POP}.txt" --out "${POP}.TajimaD"
