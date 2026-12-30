#!/bin/bash -l
#SBATCH --job-name=gtx_wgs
#SBATCH --cpus-per-task=52
# Per-sample alignment + GVCF calling with GTX (BWA-MEM/GATK HaplotypeCaller-equivalent).
# Reads were delivered as clean (adapter/quality-trimmed) paired-end FASTQ.
#
# Usage: sbatch 02_variant_calling/02_gtx_wgs_gvcf.sh <fastq_dir> <gvcf_out_dir> [tag]
#   <fastq_dir>  directory with {sample}_1.clean.fq.gz / {sample}_2.clean.fq.gz
#   [tag]        batch tag inserted in the output name ({sample}.{tag}.g.vcf.gz); default "g"
# The original run processed 25 sequencing batches (a ... y) with one job per batch.
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"

FQ_DIR=${1:?fastq_dir}
OUT_DIR=${2:?gvcf_out_dir}
TAG=${3:-g}
THREADS=${SLURM_CPUS_PER_TASK:-52}
mkdir -p "${OUT_DIR}"

for r1 in "${FQ_DIR}"/*_1.clean.fq.gz; do
    sample_ID=$(basename "${r1}" | sed 's/_1\.clean\.fq\.gz//g')
    output_file="${OUT_DIR}/${sample_ID}.${TAG}.g.vcf.gz"
    if [ -f "${output_file}" ]; then
        echo "Sample ${sample_ID} output already exists. Skipping."
        continue
    fi
    echo "Processing sample: ${sample_ID}"
    "${GTX}" wgs \
        -R "@RG\tID:${sample_ID}\tSM:${sample_ID}\tPL:illumina" \
        "${REF}" \
        "${FQ_DIR}/${sample_ID}_1.clean.fq.gz" \
        "${FQ_DIR}/${sample_ID}_2.clean.fq.gz" \
        -g \
        -o "${output_file}" \
        -t "${THREADS}"
done
