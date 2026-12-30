#!/bin/bash -l
#SBATCH --job-name=admixture
#SBATCH --cpus-per-task=1
# ADMIXTURE K = 1..15 with cross-validation on 4D-site biallelic SNPs.
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate popgen

OUT=${WORK_DIR}/04_population_structure/admixture; mkdir -p "${OUT}"; cd "${OUT}"
plink2 --vcf "${FOURD_VCF}" --make-bed --out all --allow-extra-chr --keep-allele-order \
       --set-missing-var-ids @:# --max-alleles 2
for i in {1..15}; do admixture --cv all.bed $i | tee out${i}; done
grep -h CV out* > cv_error.txt
