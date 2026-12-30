#!/bin/bash -l
#SBATCH --job-name=fst
#SBATCH --cpus-per-task=1
#SBATCH --array=1-15
# Genome-wide windowed Weir & Cockerham Fst (200 kb window, 20 kb step) on the GWAS SNP set.
#   species level  (s): all pairs of PU BA FR CH AG AN       -> 15 pairs, all members
#   subgroup level (a): all pairs of AG1 AG1-O AG2 AG2-O AN1-5 -> 36 pairs, q>=0.9 core samples
# Usage: sbatch 05_genetic_diversity/01_fst_windows.sh s          (array 1-15)
#        sbatch --array=1-36 05_genetic_diversity/01_fst_windows.sh a
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate popgen

LEVEL=${1:?s|a}
if [ "${LEVEL}" = s ]; then POPS=(PU BA FR CH AG AN); SET=all_members
else POPS=(AG1 AG1-O AG2 AG2-O AN1 AN2 AN3 AN4 AN5); SET=core_q0.9; fi

PAIRS=()
for ((i=0;i<${#POPS[@]};i++)); do for ((j=i+1;j<${#POPS[@]};j++)); do PAIRS+=("${POPS[i]} ${POPS[j]}"); done; done
read -r P1 P2 <<< "${PAIRS[$((SLURM_ARRAY_TASK_ID-1))]}"

OUT=${WORK_DIR}/05_genetic_diversity/fst_${LEVEL}; mkdir -p "${OUT}"; cd "${OUT}"
vcftools --gzvcf "${GWAS_VCF}" --fst-window-size 200000 --fst-window-step 20000 \
    --weir-fst-pop "${POP_DIR}/${SET}/${P1}.txt" --weir-fst-pop "${POP_DIR}/${SET}/${P2}.txt" \
    --out "Fst-pop${P1}-pop${P2}"
