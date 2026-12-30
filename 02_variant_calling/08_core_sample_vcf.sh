#!/bin/bash -l
#SBATCH --job-name=core_vcf
#SBATCH --cpus-per-task=1
# Complete-data SNP sets of the q>=0.9 core samples ("sample09" sets) used by TreeMix, Dsuite and easySFS.
#   treemix : core samples only                   -> snp.{s,a}.sample09.recode.vcf
#   dsuite  : core samples + outgroup accession 2302 -> snp.{s,a}.sample09.recode.vcf (Dsuite folder)
# Filters: no missing genotypes (--max-missing 1), minor allele count >= 1.
# Usage: sbatch 02_variant_calling/08_core_sample_vcf.sh <s|a> <treemix|dsuite>
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate popgen

LVL=${1:?s|a}; WHICH=${2:?treemix|dsuite}
if [ "${WHICH}" = treemix ]; then KEEP=${POP_DIR}/treemix/${LVL}-treemix-samples.txt
else KEEP=${POP_DIR}/dsuite/${LVL}-dsuit-samples.txt; fi
OUT=${VCF_DIR}/core_${WHICH}; mkdir -p "${OUT}"; cd "${OUT}"
vcftools --gzvcf "${FILT_VCF}" --keep "${KEEP}" --max-missing 1 --mac 1 --recode --out snp.${LVL}.sample09
