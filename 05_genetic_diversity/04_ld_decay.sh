#!/bin/bash -l
#SBATCH --job-name=ld_decay
#SBATCH --cpus-per-task=1
# LD decay per group with PopLDdecay (max distance 500 kb).
# Usage: sbatch 05_genetic_diversity/04_ld_decay.sh <POP>
#        bash   05_genetic_diversity/04_ld_decay.sh plot     # multi-population figure
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"

OUT=${WORK_DIR}/05_genetic_diversity/ld_decay; mkdir -p "${OUT}"; cd "${OUT}"
if [ "${1:?POP|plot}" = plot ]; then
    # pop.list: <stat.gz path><TAB><label>, one line per group
    ls pop_*_LD.stat.gz | sed -E 's/^pop_(.*)_LD\.stat\.gz$/&\t\1/' > pop.list
    perl "${POPLDDECAY_DIR}/bin/Plot_MultiPop.pl" -inList pop.list -output Fig
    exit 0
fi
POP=$1
"${POPLDDECAY_DIR}/bin/PopLDdecay" -InVCF "${FILT_VCF}" -SubPop "${POP_DIR}/all_members/${POP}.txt" \
    -MaxDist 500 -OutStat "pop_${POP}_LD.stat"
