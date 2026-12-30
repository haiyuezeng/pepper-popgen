#!/bin/bash -l
#SBATCH --job-name=fastgwa
#SBATCH --cpus-per-task=128
# fastGWA mixed-model association (GCTA 1.94) with the sparse GRM.
#   quantitative traits ("constant", 170 traits): --fastGWA-mlm
#   binary/categorical traits ("quality", 254 traits): --fastGWA-mlm-binary
# Phenotype files (FID IID trait1 trait2 ...) are provided with the paper's supplementary data.
# Usage: sbatch 02_fastgwa.sh <constant|quality> <phenotype_file> [first_trait=1] [last_trait=170|254]
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate popgen

TYPE=${1:?constant|quality}; PHE=${2:?phenotype file}
if [ "${TYPE}" = constant ]; then MODEL=--fastGWA-mlm; LAST_DEF=170; else MODEL=--fastGWA-mlm-binary; LAST_DEF=254; fi
FIRST=${3:-1}; LAST=${4:-${LAST_DEF}}
cd "${WORK_DIR}/09_GWAS"; mkdir -p "${TYPE}"
for num in $(seq "${FIRST}" "${LAST}"); do
    gcta64 --mbfile geno_chrs.txt --grm-sparse sp_grm ${MODEL} --pheno "${PHE}" --mpheno $num \
        --thread-num "${SLURM_CPUS_PER_TASK:-128}" --out ./${TYPE}/${TYPE}_GWAS_$num
done
