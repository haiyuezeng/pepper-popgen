#!/bin/bash -l
#SBATCH --job-name=smcpp
#SBATCH --cpus-per-task=96
#SBATCH --array=1-20
# SMC++ per replicate: vcf2smc (masked) for every group -> estimate (mu = 6.96e-9, piecewise, 15 knots) -> plot.
# Usage: sbatch 06_demographic_history/smcpp/03_run_smcpp.sh <a|s>
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate smcpp

LVL=${1:?a|s}; i=${SLURM_ARRAY_TASK_ID:?array 1-20}
BASE=${WORK_DIR}/06_demographic_history/smcpp
RUN=${BASE}/${LVL}/${LVL}-out${i}; mkdir -p "${RUN}"
printf "%s\n" ${CHROMS} > "${RUN}/chr.list"
bash "${REPO_DIR}/06_demographic_history/smcpp/runsmcpp.bash" \
    -i "${BASE}/${LVL}/${LVL}${i}.smc.vcf" \
    -gf "${REPO_DIR}/06_demographic_history/smcpp/iterations/${LVL}/sample-${LVL}-smc_iteration_${i}.txt" \
    -o "${RUN}" -n "${SLURM_CPUS_PER_TASK:-96}" -u "${MU}" -m "${BASE}/mask/ref.mask.bed.gz"
