#!/bin/bash -l
#SBATCH --job-name=rbh
#SBATCH --cpus-per-task=8
# Reciprocal best BLASTP hits between CM334 and DH T2T proteomes (identity >= 90%),
# used to transfer CM334 functional descriptions to candidate genes in selected regions.
# Usage: sbatch 08_selective_sweeps/04_cm334_rbh.sh <CM334.fasta> <DH.fasta>
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate popgen

OUT=${WORK_DIR}/08_selective_sweeps/annotation; mkdir -p "${OUT}"; cd "${OUT}"
bash "${REPO_DIR}/08_selective_sweeps/scripts/find_rbh_auto.sh" "${1:?CM334.fasta}" "${2:?DH.fasta}" 90
