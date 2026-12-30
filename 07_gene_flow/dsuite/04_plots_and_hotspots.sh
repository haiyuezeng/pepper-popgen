#!/bin/bash -l
#SBATCH --job-name=dsuite_plot
#SBATCH --cpus-per-task=1
# Downstream of Dsuite:
#   (1) D / Z / f4-ratio bubble chart of the top trios           (scripts/bubble_d_f4.R)
#   (2) genome-wide f_dM Manhattan plots + top-quantile hotspot windows, labelled with
#       domestication/fruit-trait regulatory genes (regulatory_genes.tsv) (scripts/fdM_manhattan.R)
#   (3) genes overlapping hotspot windows                         (scripts/hotspot_intersect.sh)
# Usage: bash 07_gene_flow/dsuite/04_plots_and_hotspots.sh <s|a> [topN=20] [hot_quantile=0.99]
#   hot_quantile 0.99 -> top 1% windows ("downstream"), 0.95 -> top 5% ("downstream_top5")
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate r_plot

LVL=${1:?s|a}; TOPN=${2:-20}; Q=${3:-0.99}
D=${WORK_DIR}/07_gene_flow/dsuite/${LVL}
S=${REPO_DIR}/07_gene_flow/dsuite/scripts
OUTD=${D}/downstream_q${Q}; mkdir -p "${OUTD}"
cd "${REPO_DIR}/07_gene_flow/dsuite"
Rscript "${S}/bubble_d_f4.R" ${LVL} "${D}/${LVL}-dsuit-pop_${LVL}_tree_BBAA.txt" "${OUTD}" ${TOPN}
bash "${S}/hotspot_intersect.sh" "${GENE_LOC}" "${OUTD}" ${LVL} || true   # builds genes.bed on first call
Rscript "${S}/fdM_manhattan.R" ${LVL} "${D}/localFstats" "${REF_FAI}" "${OUTD}" ${TOPN} ${Q} \
    "${REPO_DIR}/07_gene_flow/dsuite/regulatory_genes.tsv" "${OUTD}/genes.bed"
bash "${S}/hotspot_intersect.sh" "${GENE_LOC}" "${OUTD}" ${LVL}
