#!/bin/bash -l
#SBATCH --job-name=annovar
#SBATCH --cpus-per-task=1
# Functional annotation of SNPs and InDels with ANNOVAR against the DH T2T gene models.
# Requires an ANNOVAR gene database in ${ANNO_DB}: genome_refGene.txt + genome_refGeneMrna.fa
# (built from the DH T2T GFF; build commands not archived - see README).
#
# Usage: sbatch 03_variant_annotation/01_annovar.sh <snp.vcf.gz> <indel.vcf.gz> <annovar_db_dir> <out_dir>
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"

SNP_VCF=${1:-${FILT_VCF}}
INDEL_VCF=${2:?indel.vcf.gz}
ANNO_DB=${3:?annovar_db_dir}
OUT=${4:-${WORK_DIR}/03_variant_annotation}
mkdir -p "${OUT}"; cd "${OUT}"

# 1) convert VCF to ANNOVAR input
"${ANNOVAR_DIR}/convert2annovar.pl" -format vcf4 -allsample -withfreq "${SNP_VCF}"   > all-2071-snp.vcf.annovar.input
"${ANNOVAR_DIR}/convert2annovar.pl" -format vcf4 -allsample -withfreq "${INDEL_VCF}" > all-2071-indel.vcf.annovar.input

# 2) gene-based annotation (upstream/downstream = 1 kb)
"${ANNOVAR_DIR}/annotate_variation.pl" -geneanno --neargene 1000 -build genome -dbtype refGene \
    -out all.snp.anno   -exonsort all-2071-snp.vcf.annovar.input   "${ANNO_DB}"
"${ANNOVAR_DIR}/annotate_variation.pl" -geneanno --neargene 1000 -build genome -dbtype refGene \
    -out all.indel.anno -exonsort all-2071-indel.vcf.annovar.input "${ANNO_DB}"

# 3) per-variant table (used for candidate-gene SNP look-ups)
"${ANNOVAR_DIR}/table_annovar.pl" "${SNP_VCF}" "${ANNO_DB}" -buildver genome \
    --outfile ./all-2071-snp.table.annovar -remove -protocol refGene -operation g -nastring . -vcfinput
