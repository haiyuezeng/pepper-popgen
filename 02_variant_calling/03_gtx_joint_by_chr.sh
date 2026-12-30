#!/bin/bash -l
#SBATCH --job-name=gtx_joint
#SBATCH --cpus-per-task=75
#SBATCH --array=1-12
# Joint genotyping of all 2,071 GVCFs, one chromosome per array task.
#
# Usage: sbatch 02_variant_calling/03_gtx_joint_by_chr.sh <gvcf.list> <out_dir>
#   <gvcf.list>  one GVCF path per line (2,071 lines)
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"

GVCF_LIST=${1:?gvcf.list}
OUT_DIR=${2:?out_dir}
THREADS=${SLURM_CPUS_PER_TASK:-75}
CHR_NUM=$(printf "%02d" "${SLURM_ARRAY_TASK_ID:?run as a Slurm array (1-12)}")
mkdir -p "${OUT_DIR}"

VARGS=()
while read -r g; do [ -n "$g" ] && VARGS+=(-v "$g"); done < "${GVCF_LIST}"

"${GTX}" joint -r "${REF}" -t "${THREADS}" -L "DH${CHR_NUM}" \
    "${VARGS[@]}" \
    -o "${OUT_DIR}/2071_joint_${CHR_NUM}.vcf.gz"
