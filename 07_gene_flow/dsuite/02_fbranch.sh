#!/bin/bash -l
#SBATCH --job-name=fbranch
#SBATCH --cpus-per-task=1
# f-branch statistic and plot (Dsuite Fbranch + dtools.py).
# NOTE: the original Fbranch command line was not logged; this reproduces the standard Dsuite usage
# that generates the archived {s,a}_fbranch.txt / .svg outputs.
# Usage: bash 07_gene_flow/dsuite/02_fbranch.sh <s|a>
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"

LVL=${1:?s|a}
cd "${WORK_DIR}/07_gene_flow/dsuite/${LVL}"
"${DSUITE}" Fbranch ${LVL}_tree.nwk ${LVL}-dsuit-pop_${LVL}_tree_tree.txt > ${LVL}_fbranch.txt
python3 "${DTOOLS}" -n ${LVL}_fbranch --outgroup Outgroup ${LVL}_fbranch.txt ${LVL}_tree.nwk
