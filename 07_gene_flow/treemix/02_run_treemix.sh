#!/bin/bash -l
#SBATCH --job-name=treemix
#SBATCH --cpus-per-task=1
# TreeMix m = 0..8 migration edges, 10 replicates each (random seed), -k 500, 1000 bootstraps.
# Root: PU (species level) / AG1 (subgroup level).
# Usage: sbatch 07_gene_flow/treemix/02_run_treemix.sh <s|a>
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate popgen

LVL=${1:?s|a}
if [ "${LVL}" = s ]; then ROOT=PU; else ROOT=AG1; fi
OUT=${WORK_DIR}/07_gene_flow/treemix/${LVL}; cd "${OUT}"; mkdir -p treemix-${LVL}-out
for ((i=0;i<9;i++)); do
    for j in {1..10}; do
        s=$RANDOM
        echo -e "m${i}\trep${j}\tseed${s}" >> treemix-${LVL}-out/seeds.tsv
        treemix -i snp.${LVL}.sample09.pruned.subset.treemix.gz -o ./treemix-${LVL}-out/${LVL}.group.pruned.subset.stem.m${i}.${j} \
            -global -m ${i} -k 500 -seed ${s} -bootstrap 1000 -root ${ROOT}
    done
done
