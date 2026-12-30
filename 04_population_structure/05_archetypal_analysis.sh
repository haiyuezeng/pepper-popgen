#!/bin/bash -l
#SBATCH --job-name=archetypal
#SBATCH --cpus-per-task=1
# Archetypal analysis (Gimbernat-Mayol et al. 2022) for K = 2..12.
# Input all.LDfilter.bed: LD-pruned SNP set in PLINK format.
# NOTE: the LD-pruning command that produced all.LDfilter.* was not archived.
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate archetypal

OUT=${WORK_DIR}/04_population_structure/archetypal; mkdir -p "${OUT}"; cd "${OUT}"
for ((i=2;i<13;i++)); do
    mkdir -p ./k${i}
    archetypal-analysis -i ./all.LDfilter.bed -o ./k${i}/arche_out -k ${i} --tolerance 0.0001 --max_iter 400
done
