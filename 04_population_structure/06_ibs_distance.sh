#!/bin/bash -l
#SBATCH --job-name=ibs
#SBATCH --cpus-per-task=8
# Pairwise IBS/distance matrices used as input for ReMIXTURE.
#   (a) all accessions: VCF2PCACluster kinship (IBS) matrix
#   (b) C. annuum regional subsets: PLINK 1-IBS distance matrix
# Usage:
#   sbatch 04_population_structure/06_ibs_distance.sh all
#   sbatch 04_population_structure/06_ibs_distance.sh subset <sample_list.txt> <name>
# NOTE: the ReMIXTURE R analysis itself was run outside this repository (not archived).
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate popgen

OUT=${WORK_DIR}/04_population_structure/ibs; mkdir -p "${OUT}"; cd "${OUT}"
case "${1:?all|subset}" in
  all)
    "${VCF2PCACLUSTER}" -InVCF "${FILT_VCF}" -OutPut ibs_out -KinshipMethod 1
    ;;
  subset)
    KEEP=${2:?sample_list}; NAME=${3:?name}
    vcftools --gzvcf "${GWAS_VCF}" --recode --recode-INFO-all --stdout --keep "${KEEP}" | gzip -c > "${NAME}-snp.vcf.gz"
    plink --vcf "${NAME}-snp.vcf.gz" --recode --out "${NAME}-snp" --allow-extra-chr
    plink --allow-extra-chr --file "${NAME}-snp" --distance-matrix --out "${NAME}"
    ;;
esac
