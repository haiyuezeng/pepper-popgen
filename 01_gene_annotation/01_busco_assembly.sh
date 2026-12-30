#!/bin/bash -l
#SBATCH --job-name=busco_asm
#SBATCH --cpus-per-task=1
# Assembly completeness with BUSCO 6 (solanales_odb12, genome mode).
# Usage: sbatch 01_gene_annotation/01_busco_assembly.sh <id>
source "${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}/01_gene_annotation/lib.sh"
conda activate busco6

ID=${1:?sample id}; STEM=$(sample_field "$ID" genome); STEM=${STEM%.fna}
mkdir -p "${ANN_OUT}/0-busco-assembly"
busco -i "${GENOME_DIR}/${STEM}.fna" -c 1 -o "${ANN_OUT}/0-busco-assembly/${STEM}.busco" \
      -m genome -l "${BUSCO_LINEAGE}" --offline -f
