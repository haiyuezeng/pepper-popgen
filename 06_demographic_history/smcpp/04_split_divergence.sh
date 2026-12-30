#!/bin/bash -l
#SBATCH --job-name=smc_split
#SBATCH --cpus-per-task=8
# SMC++ split-time model for a pair of groups within one replicate run.
# Usage: bash 06_demographic_history/smcpp/04_split_divergence.sh <run_dir> <POP1> <POP2>   e.g. a-out1 AG1 AN3
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate smcpp

RUN=${1:?run_dir}; P1=${2:?pop1}; P2=${3:?pop2}
cd "${RUN}"
mkdir -p "${P1}-${P2}"; cd "${P1}-${P2}"
ls ../${P1}/*.smc.gz | while read line; do ln -sf ${line} ${P1}$(basename ${line}); done
ls ../${P2}/*.smc.gz | while read line; do ln -sf ${line} ${P2}$(basename ${line}); done
cd ../
smc++ split -o split/ ${P1}/model.final.json ${P2}/model.final.json ${P1}-${P2}/*.smc.gz
smc++ plot ${P1}-${P2}.pdf split/model.final.json
