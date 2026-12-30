#!/bin/bash -l
#SBATCH --job-name=pasa
#SBATCH --cpus-per-task=10
# PASA transcript alignment/assembly (minimap2) and TransDecoder ORF prediction
# (min 100 aa, retaining ORFs with Swiss-Prot BLASTP hits, single best ORF).
# Usage: sbatch 01_gene_annotation/04_pasa_transdecoder.sh <id>
source "${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}/01_gene_annotation/lib.sh"
conda activate pasa

ID=${1:?sample id}
GENOME=${GENOME_DIR}/$(sample_field "$ID" genome)
TRANSCRIPT=${ANN_OUT}/2-rna-seq/results/${ID}/merged/${ID}_transcripts.fasta
RESULT_DIR=${ANN_OUT}/3-pasa/${ID}; mkdir -p "${RESULT_DIR}"; cd "${RESULT_DIR}"
sed "s#__PASA_DB__#${RESULT_DIR}/${ID}_pasa_database.sqlite#" "${ANN}/config/alignAssembly.config" > alignAssembly.config

"${PASA_HOME}/Launch_PASA_pipeline.pl" -c alignAssembly.config -C -R -g "${GENOME}" --ALIGNERS minimap2 -t "${TRANSCRIPT}" --CPU 10
TransDecoder.LongOrfs -t ${ID}_pasa_database.sqlite.assemblies.fasta -m 100
blastp -query ${ID}_pasa_database.sqlite.assemblies.fasta.transdecoder_dir/longest_orfs.pep \
    -db "${UNIPROT_SPROT}" -max_target_seqs 1 -outfmt 6 -evalue 1e-5 -num_threads 10 > blastp.outfmt6
TransDecoder.Predict -t ${ID}_pasa_database.sqlite.assemblies.fasta --retain_blastp_hits blastp.outfmt6 --single_best_only
cdna_alignment_orf_to_genome_orf.pl ${ID}_pasa_database.sqlite.assemblies.fasta.transdecoder.gff3 \
    ${ID}_pasa_database.sqlite.pasa_assemblies.gff3 ${ID}_pasa_database.sqlite.assemblies.fasta > transdecoder_genome.gff3
cp transdecoder_genome.gff3 ${ID}_transdecoder_genome.gff3
