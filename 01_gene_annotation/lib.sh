# Shared helpers for the gene-annotation scripts (sourced, not executed).
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
ANN=${REPO_DIR}/01_gene_annotation
ANN_OUT=${ANN_OUT:-${WORK_DIR}/01_gene_annotation}
GENOME_DIR=${GENOME_DIR:-/path/to/assembled_genomes}   # <id>_<population>.fna (+ .fna.masked from step 02)
REF_DB_DIR=${REF_DB_DIR:-/path/to/pub_genome}          # published Capsicum genomes (paths in config/ref_info.tsv)
BUSCO_LINEAGE=${BUSCO_LINEAGE:-/path/to/solanales_odb12}
UNIPROT_SPROT=${UNIPROT_SPROT:-/path/to/uniprot_sprot.fasta}  # BLAST protein database

# sample_field <id> <column-name>  (config/sample_info.tsv)
sample_field() {
  awk -F'\t' -v id="$1" -v col="$2" 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} $1==id {print $h[col]}' \
      "${ANN}/config/sample_info.tsv"
}
# ref_field <population> <column-name>  (config/ref_info.tsv)
ref_field() {
  awk -F'\t' -v p="$1" -v col="$2" 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} $1==p {print $h[col]}' \
      "${ANN}/config/ref_info.tsv"
}
