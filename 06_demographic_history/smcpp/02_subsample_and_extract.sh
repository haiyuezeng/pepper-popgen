#!/bin/bash -l
#SBATCH --job-name=smc_vcf
#SBATCH --cpus-per-task=1
#SBATCH --array=1-20
# 20 replicate subsamples of 8 individuals per group (q>=0.9 core samples), then per-replicate VCF
# (max-missing 0.8, MAF 0.01). The realised subsamples used in the paper are in iterations/{a,s}/.
#   python sample_extract.py -input a-smc-samples.tsv -out sample-a-smc -num_iterations 20 -num_samples 8
# Usage: sbatch 06_demographic_history/smcpp/02_subsample_and_extract.sh <a|s>
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate popgen

LVL=${1:?a|s}; i=${SLURM_ARRAY_TASK_ID:?array 1-20}
OUT=${WORK_DIR}/06_demographic_history/smcpp/${LVL}; mkdir -p "${OUT}"; cd "${OUT}"
ITER=${REPO_DIR}/06_demographic_history/smcpp/iterations/${LVL}/sample-${LVL}-smc_iteration_${i}.txt
cut -f1 "${ITER}" > sample${i}_id.txt
vcftools --gzvcf "${FILT_VCF}" --recode --recode-INFO-all --stdout --max-missing 0.8 --maf 0.01 \
    --keep sample${i}_id.txt > ${LVL}${i}.smc.vcf
