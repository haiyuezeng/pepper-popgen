#!/bin/bash -l
#SBATCH --job-name=dtrios
#SBATCH --cpus-per-task=1
# Dsuite Dtrios (D / f4-ratio for all trios) guided by the TreeMix m0 topology, outgroup = accession 2302.
# Tree files: config/populations/dsuite/{s,a}_tree.nwk  (TreeMix m0 tree with an Outgroup tip added)
# Prerequisite: 02_variant_calling/08_core_sample_vcf.sh <lvl> dsuite
# Usage: sbatch 07_gene_flow/dsuite/01_dtrios.sh <s|a>
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"

LVL=${1:?s|a}
OUT=${WORK_DIR}/07_gene_flow/dsuite/${LVL}; mkdir -p "${OUT}"; cd "${OUT}"
cp "${POP_DIR}/dsuite/${LVL}-dsuit-pop.tsv" "${POP_DIR}/dsuite/${LVL}_tree.nwk" .
ln -sf "${VCF_DIR}/core_dsuite/snp.${LVL}.sample09.recode.vcf" .
"${DSUITE}" Dtrios -n ${LVL}_tree -t ${LVL}_tree.nwk snp.${LVL}.sample09.recode.vcf ${LVL}-dsuit-pop.tsv
