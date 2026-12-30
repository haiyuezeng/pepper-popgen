#!/bin/bash -l
#SBATCH --job-name=4D_fasttree
#SBATCH --cpus-per-task=1
# Genome-wide NJ/ML tree of all 2,071 accessions from 4D-site SNPs.
# vcf2phylip v2.9 (E. M. Ortiz): -f writes FASTA, -m 60 keeps sites with >=60 samples genotyped.
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate popgen

OUT=${WORK_DIR}/04_population_structure/phylogeny; mkdir -p "${OUT}"; cd "${OUT}"
zcat -f "${FOURD_VCF}" > 2071.4D.vcf
python "${VCF2PHYLIP}" -i 2071.4D.vcf -f -m 60
fasttree -nt 2071.4D.min60.fasta > 2071.4D.treefile
