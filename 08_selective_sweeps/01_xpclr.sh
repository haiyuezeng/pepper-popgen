#!/bin/bash -l
#SBATCH --job-name=xpclr
#SBATCH --cpus-per-task=1
#SBATCH --array=1-12
# XP-CLR (xpclr 1.1.2) per chromosome: 20 kb windows, 2 kb step, LD cutoff 0.95, phased mode.
# Samples: config/populations/selection_q0.9 ; input: per-chromosome GWAS SNP set.
# Usage: sbatch 08_selective_sweeps/01_xpclr.sh <popA> <popB>     (pairs used in the paper: pairs.tsv)
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate xpclr

A=${1:?popA}; B=${2:?popB}
region=$(printf "%02d" "${SLURM_ARRAY_TASK_ID:?array 1-12}"); region_code="DH${region}"
OUT=${WORK_DIR}/08_selective_sweeps/xpclr_out; mkdir -p "${OUT}"
xpclr --out "${OUT}/xpclr-01-${A}-${B}-${region_code}.txt" \
      -I "${GWAS_CHR_VCF_PATTERN/\{CHR\}/${region}}" \
      -Sa "${POP_DIR}/selection_q0.9/${A}.txt" \
      -Sb "${POP_DIR}/selection_q0.9/${B}.txt" \
      -C "${region_code}" --ld 0.95 --phased --size 20000 --step 2000
