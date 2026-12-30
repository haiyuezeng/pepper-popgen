#!/bin/bash -l
#SBATCH --job-name=braker3
#SBATCH --cpus-per-task=20
# Ab initio + evidence-based prediction with BRAKER3 (RNA-seq BAM + protein set of the closest
# published Capsicum genome), on the soft-masked genome. Run in node-local storage, then copied back.
# Usage: sbatch 01_gene_annotation/05_braker3.sh <id>
source "${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}/01_gene_annotation/lib.sh"
conda activate braker3

ID=${1:?sample id}
GENOME=${GENOME_DIR}/$(sample_field "$ID" genome).masked
PROT=${REF_DB_DIR}/$(sample_field "$ID" braker3_prot)
BAM=${ANN_OUT}/2-rna-seq/results/${ID}/merged/${ID}_total.bam
OUT=${ANN_OUT}/4-braker3/${ID}; mkdir -p "${OUT}"
LOCAL_WORKDIR=${TMPDIR:-/dev/shm}/braker3_${SLURM_JOB_ID:-$$}_${ID}; mkdir -p "${LOCAL_WORKDIR}"

braker.pl --gff3 --genome="${GENOME}" --species=${ID} --prot_seq="${PROT}" --bam="${BAM}" \
    --softmasking --threads=${SLURM_CPUS_PER_TASK:-20} --workingdir="${LOCAL_WORKDIR}" > "${OUT}/braker3.log" 2>&1
cp -r "${LOCAL_WORKDIR}"/* "${OUT}/"
rm -rf "${LOCAL_WORKDIR}"
