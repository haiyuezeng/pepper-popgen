#!/bin/bash -l
#SBATCH --job-name=lift_gmap
#SBATCH --cpus-per-task=20
# Homology evidence from the closest published genome of the same taxon (config/ref_info.tsv):
#   Liftoff (reference GFF3 -> target)  and  GMAP (reference CDS -> target, gff3_gene).
# Usage: sbatch 01_gene_annotation/06_homology_liftoff_gmap.sh <id>
source "${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}/01_gene_annotation/lib.sh"

ID=${1:?sample id}; POPN=$(sample_field "$ID" population)
STEM=$(sample_field "$ID" genome); STEM=${STEM%.fna}
TARGET_GENOME=${GENOME_DIR}/${STEM}.fna.masked
REF_GENOME=${REF_DB_DIR}/$(ref_field "$POPN" ref_genome)
REF_GFF=${REF_DB_DIR}/$(ref_field "$POPN" ref_gff3)
REF_CDS=${REF_DB_DIR}/$(ref_field "$POPN" ref_cds)
OUT=${ANN_OUT}/5-lift/${STEM}

conda activate liftoff
mkdir -p "${OUT}/liftoff"; cd "${OUT}/liftoff"
liftoff -g "${REF_GFF}" -o ${STEM}_liftoff.gff3 -u ${STEM}_unmapped.txt -dir intermediate -p 20 \
        "${TARGET_GENOME}" "${REF_GENOME}"

conda activate popgen      # provides gmap/gmap_build (2024.11.20)
mkdir -p "${OUT}/gmap/db"; cd "${OUT}/gmap"
gmap_build -t 8 -D db -d ${STEM}_db "${TARGET_GENOME}"
gmap -D db -d ${STEM}_db -t 20 -f gff3_gene "${REF_CDS}" > ${STEM}_gmap.gff3
