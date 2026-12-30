#!/bin/bash -l
#SBATCH --job-name=sel_top
#SBATCH --cpus-per-task=1
# Merge per-chromosome XP-CLR output, then extract the top 5% windows for XP-CLR, Fst and pi ratio.
# (scripts/zscore.py is an optional helper: z-transforms column 4 of a space-separated
#  4-column table such as  chrom_start chrom start xpclr_norm .)
# Usage: bash 08_selective_sweeps/03_top_windows.sh <popA> <popB>
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate popgen
# `sort | head` pipelines below end with SIGPIPE in sort; do not treat that as failure
set +o pipefail

A=${1:?popA}; B=${2:?popB}
OUT=${WORK_DIR}/08_selective_sweeps

# ---- XP-CLR: merge chromosomes (header from DH01).
# NOTE: the original merge was done interactively; this is the equivalent concatenation.
cd "${OUT}/xpclr_out"
{ head -n 1 xpclr-01-${A}-${B}-DH01.txt
  for c in ${CHROMS}; do tail -n +2 xpclr-01-${A}-${B}-${c}.txt; done; } > xpclr-${A}-${B}.txt
# top 5% by XP-CLR score (column 12, "xpclr")
(echo -e "snp_id\tchrom\tstart\tstop\txpclr" && awk 'NR > 1 && $12 != ""' xpclr-${A}-${B}.txt | sort -k12,12nr | \
  awk 'BEGIN{OFS="\t"} { lines[NR]=$0 } END{ count=int(NR*0.05); if(count==0 && NR>0) count=1;
       for(i=1; i<=count; i++) { split(lines[i], a); print a[2]"_"a[3], a[2], a[3], a[4], a[12] } }') > ${A}-${B}-top5-xpclr.tsv

# ---- Fst: top 5% windows by WEIGHTED_FST (column 5)
cd "${OUT}/fst"
F=Fst-pop${A}-pop${B}.windowed.weir.fst
(head -n 1 $F && tail -n +2 $F | sort -k5,5gr) | \
  head -n $(echo "1 + ($(wc -l < $F) - 1) * 0.05" | bc -l | awk '{printf "%d", $1+0.5}') | \
  awk '{print $1,$2,$3,$5}' | awk -v OFS='\t' '{print $1"_"$2,$1,$2,$3,$4}' > ${A}-${B}-fst-0.05.tsv

# ---- pi ratio (popA/popB): top 5% windows (n = round(0.05 * windows)).
# NOTE: the original extraction command was not archived; this reproduces the archived window set.
cd "${OUT}/pi"
PR=${A}-${B}.piratio
NTOP=$(awk 'END{printf "%d", NR*0.05+0.5}' ${PR})
(echo -e "chr\tstart\tend\tpi_ratio"; sort -k6,6gr ${PR} | head -n ${NTOP} | awk -v OFS='\t' '{print $1,$2,$3,$6}') \
    > ${A}-${B}_pi_ratio_top_5_percent.tsv
