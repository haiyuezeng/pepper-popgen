#!/bin/bash -l
#SBATCH --job-name=rnaseq
#SBATCH --cpus-per-task=8
# Transcript evidence: HISAT2 alignment of each tissue/stage library to its own genome,
# merge per genome, StringTie assembly, and transcript FASTA (TransDecoder util).
# Sample sheet (TSV): array_id  sample_id  genome_fasta  stage|R1[,R1..]|R2[,R2..]  [stage|...]
#   see config/rnaseq_samples.example.tsv
# Usage: sbatch --array=1-N 01_gene_annotation/03_rnaseq_hisat2_stringtie.sh <samples.tsv>
source "${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}/01_gene_annotation/lib.sh"
conda activate rnaseq

CONFIG=${1:?samples.tsv}
LINE=$(awk -F'\t' -v id="${SLURM_ARRAY_TASK_ID:?run as array}" '$1==id {print}' "${CONFIG}")
[ -n "${LINE}" ] || { echo "No sample for task ${SLURM_ARRAY_TASK_ID}" >&2; exit 1; }
SAMPLE_ID=$(echo "${LINE}" | cut -f2)
GENOME=$(echo "${LINE}" | cut -f3)
STAGE_ENTRIES=()
NF=$(echo "${LINE}" | awk -F'\t' '{print NF}')
for i in $(seq 4 "${NF}"); do
    FIELD=$(echo "${LINE}" | cut -f"${i}"); [ -n "${FIELD}" ] && STAGE_ENTRIES+=("${FIELD}")
done

WD=${ANN_OUT}/2-rna-seq; mkdir -p "${WD}/logs"
INDEX_DIR=${WD}/results/${SAMPLE_ID}/index; mkdir -p "${INDEX_DIR}"
[ -s "${INDEX_DIR}/${SAMPLE_ID}.8.ht2" ] || hisat2-build -p 8 "${GENOME}" "${INDEX_DIR}/${SAMPLE_ID}"

BAM_DIR=${WD}/results/${SAMPLE_ID}/bams; mkdir -p "${BAM_DIR}"
for ENTRY in "${STAGE_ENTRIES[@]}"; do
    STAGE=$(echo "${ENTRY}" | cut -d'|' -f1)
    R1_LIST=$(echo "${ENTRY}" | cut -d'|' -f2)
    R2_LIST=$(echo "${ENTRY}" | cut -d'|' -f3)
    hisat2 -p 8 -x "${INDEX_DIR}/${SAMPLE_ID}" -1 "${R1_LIST}" -2 "${R2_LIST}" --dta \
        --rg-id "${SAMPLE_ID}_${STAGE}" --rg "SM:${SAMPLE_ID}" --rg "LB:${SAMPLE_ID}_${STAGE}" --rg "PL:ILLUMINA" \
        2> "${WD}/logs/${SAMPLE_ID}_${STAGE}_align.log" | samtools sort -@ 4 -o "${BAM_DIR}/${STAGE}.bam" -
    samtools index "${BAM_DIR}/${STAGE}.bam"
done

MERGE_DIR=${WD}/results/${SAMPLE_ID}/merged; mkdir -p "${MERGE_DIR}"
ALL=(); for ENTRY in "${STAGE_ENTRIES[@]}"; do ALL+=("${BAM_DIR}/$(echo "${ENTRY}" | cut -d'|' -f1).bam"); done
TOTAL_BAM=${MERGE_DIR}/${SAMPLE_ID}_total.bam
if [ ${#ALL[@]} -eq 1 ]; then cp "${ALL[0]}" "${TOTAL_BAM}"; cp "${ALL[0]}.bai" "${TOTAL_BAM}.bai"
else samtools merge -@ 4 "${TOTAL_BAM}" "${ALL[@]}"; samtools index "${TOTAL_BAM}"; fi
stringtie -p 8 -o "${MERGE_DIR}/${SAMPLE_ID}_stringtie.gtf" "${TOTAL_BAM}"
perl "${GTF2FASTA}" "${MERGE_DIR}/${SAMPLE_ID}_stringtie.gtf" "${GENOME}" > "${MERGE_DIR}/${SAMPLE_ID}_transcripts.fasta"
