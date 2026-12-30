#!/bin/bash -l
#SBATCH --job-name=evm
#SBATCH --cpus-per-task=30
# Consensus gene models and finalisation:
#   1 EVidenceModeler (BRAKER3 + PASA/TransDecoder + Liftoff/GMAP; weights in config/weights_standard.txt)
#   2 PASA annotation comparison/update (adds UTRs and alternative isoforms)
#   3 gffread protein/CDS -> pasa_sync_filter.py (remove incomplete / internal-stop models)
#   4 AGAT sort -> format_gff_ids.py (<prefix>_<chr>g<00010> IDs) -> final protein/CDS
#   5 longest isoform per gene + BUSCO (protein mode)
# Usage: sbatch 01_gene_annotation/07_evm_pasa_update.sh <id>
source "${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}/01_gene_annotation/lib.sh"

SAMPLE=${1:?sample id}; PREFIX=${SAMPLE}
SAMPLE_ID=$(sample_field "$SAMPLE" genome); SAMPLE_ID=${SAMPLE_ID%.fna}
GENOME_UNMASKED=${GENOME_DIR}/${SAMPLE_ID}.fna
GENOME_MASKED=${GENOME_UNMASKED}.masked
TRANSCRIPTS=${ANN_OUT}/2-rna-seq/results/${SAMPLE}/merged/${SAMPLE}_transcripts.fasta
TRANSDECODER=${ANN_OUT}/3-pasa/${SAMPLE}/${SAMPLE}_transdecoder_genome.gff3
PROTEIN_GMAP=${ANN_OUT}/5-lift/${SAMPLE_ID}/gmap/${SAMPLE_ID}_gmap.gff3
PROTEIN_LIFTOFF=${ANN_OUT}/5-lift/${SAMPLE_ID}/liftoff/${SAMPLE_ID}_liftoff.gff3
BRAKER=${ANN_OUT}/4-braker3/${SAMPLE}/braker.gff3
PY=${ANN}/scripts

WORKDIR=${ANN_OUT}/6-evm/${SAMPLE}; mkdir -p "${WORKDIR}"; cd "${WORKDIR}"
CONFIG=${SAMPLE_ID}_annotCompare.config
sed "s#__PASA_DB__#${ANN_OUT}/3-pasa/${SAMPLE}/${SAMPLE}_pasa_database.sqlite#" "${ANN}/config/annotCompare.config" > "${CONFIG}"

# ---- Step 1: EVM
ln -sf "${TRANSCRIPTS}" ${SAMPLE_ID}_transcripts.fasta
ln -sf "${TRANSDECODER}" ${SAMPLE_ID}_transdecoder_genome.gff3
cat "${PROTEIN_GMAP}" "${PROTEIN_LIFTOFF}" > ${SAMPLE_ID}_all_protein_alignments.gff3
awk 'BEGIN{FS=OFS="\t"} !/^#/ {$2="BRAKER"} {print}' "${BRAKER}" > ${SAMPLE_ID}_braker.evm.gff3
conda activate evm_env
EVidenceModeler --genome "${GENOME_MASKED}" \
    --gene_predictions ${SAMPLE_ID}_braker.evm.gff3 \
    --transcript_alignments ${SAMPLE_ID}_transdecoder_genome.gff3 \
    --protein_alignments ${SAMPLE_ID}_all_protein_alignments.gff3 \
    --weights "${ANN}/config/weights_standard.txt" \
    --sample_id ${SAMPLE_ID}-EVM --segmentSize 500000 --overlapSize 10000 --CPU 30
conda deactivate

# ---- Step 2: PASA update (load EVM models, compare with transcript assemblies)
conda activate pasa
"${PASA_HOME}/scripts/Load_Current_Gene_Annotations.dbi" -c "${CONFIG}" -g "${GENOME_UNMASKED}" -P ${SAMPLE_ID}-EVM.EVM.gff3
"${PASA_HOME}/Launch_PASA_pipeline.pl" -c "${CONFIG}" -A -g "${GENOME_UNMASKED}" -t ${SAMPLE_ID}_transcripts.fasta --CPU 30
conda deactivate
PASA_GFF=$(ls -t *PASA_updates*.gff3 2>/dev/null | head -1)
[ -n "${PASA_GFF}" ] || { echo "no PASA_updates gff3" >&2; exit 1; }

# ---- Step 3: extract and filter
"${GFFREAD}" "${PASA_GFF}" -g "${GENOME_UNMASKED}" -y ${PREFIX}_raw_pasa.pep.fa -x ${PREFIX}_raw_pasa.cds.fa
python "${PY}/pasa_sync_filter.py" --gff "${PASA_GFF}" --pep ${PREFIX}_raw_pasa.pep.fa \
       --cds ${PREFIX}_raw_pasa.cds.fa --prefix ${PREFIX}_filted_pasa

# ---- Step 4: sort, rename, final sequences
conda activate agat
agat_convert_sp_gxf2gxf.pl -g ${PREFIX}_filted_pasa.gff3 -o ${PREFIX}_sorted_filtered.gff3
conda deactivate
python "${PY}/format_gff_ids.py" ${PREFIX}_sorted_filtered.gff3 ${PREFIX}_final_annotation.gff3 ${PREFIX}
"${GFFREAD}" ${PREFIX}_final_annotation.gff3 -g "${GENOME_UNMASKED}" -y ${PREFIX}_final.pep.fa -x ${PREFIX}_final.cds.fa

# ---- Step 5: representative isoform + BUSCO
python "${PY}/get_longest_pep.py" ${PREFIX}_final.pep.fa ${PREFIX}_final_longest.pep.fa
conda activate busco6
busco -i ${PREFIX}_final.pep.fa -c 1 -o ${PREFIX}.protein.solanales_busco.out -m prot -l "${BUSCO_LINEAGE}" --offline -f
