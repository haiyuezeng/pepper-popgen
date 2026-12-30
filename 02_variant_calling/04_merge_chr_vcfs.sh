#!/bin/bash -l
#SBATCH --job-name=vcf_merge
#SBATCH --cpus-per-task=24
# Merge the 12 per-chromosome joint VCFs into one genome-wide VCF.
# Usage: sbatch 02_variant_calling/04_merge_chr_vcfs.sh <joint_dir>
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate popgen

JOINT_DIR=${1:?joint_dir}
INPUTS=()
for c in ${CHR_NUMS}; do INPUTS+=(-I "${JOINT_DIR}/2071_joint_${c}.vcf.gz"); done
gatk MergeVcfs "${INPUTS[@]}" -O "${JOINT_DIR}/2071_joint.vcf.gz"
