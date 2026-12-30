#!/bin/bash -l
#SBATCH --job-name=gtx_index
#SBATCH --cpus-per-task=4
# Build GTX index for the DH T2T reference genome.
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"

"${GTX}" index "${REF}"
