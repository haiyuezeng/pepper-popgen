#!/bin/bash -l
#SBATCH --job-name=locus_tree
#SBATCH --cpus-per-task=1
# Local phylogeny of a fruit-trait QTL region across all 2,071 accessions:
#   tabix region -> vcf2phylip (FASTA, sites with >= 60 genotyped samples) -> FastTree (nt).
# Usage: sbatch 10_candidate_loci/01_locus_tree.sh <locus>      (loci and coordinates: loci.tsv)
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate popgen

LOCUS=${1:?locus, e.g. fl3.1}
REGION=$(awk -v l=${LOCUS} '$1==l {print $2}' "${REPO_DIR}/10_candidate_loci/loci.tsv")
[ -n "${REGION}" ] || { echo "unknown locus ${LOCUS}" >&2; exit 1; }
OUT=${WORK_DIR}/10_candidate_loci/${LOCUS}; mkdir -p "${OUT}"; cd "${OUT}"

# header + records of the region (original: zgrep '^#' header + tabix region, concatenated)
tabix -h "${FILT_VCF}" "${REGION}" > ${LOCUS}.vcf
python "${VCF2PHYLIP}" -i ${LOCUS}.vcf -f -m 60
fasttree -nt ${LOCUS}.min60.fasta > ${LOCUS}.min60.treefile
